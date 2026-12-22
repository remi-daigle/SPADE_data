# SPADE validation 03: polygon differences and spatial aggregation
# Run: source("validate_spade_spatial.R")
# Install: install.packages(c("sf", "dplyr", "tibble"))
# Original ENASGIPS data stay local. Only aggregate statistics are exported.
# Validation 01 (weighting) and 02 (component scores) are separate scripts.

library(sf)
library(dplyr)
library(tibble)

gdb <- "~/ENASGIPS/ENASGIPS_30/ENASGIPSWOE.gdb/"
root_code <- "PA1222" # Saved reference state identified from temperature
legacy_scale <- 0.001
tolerance <- 1e-6

spatial <- st_read(gdb, "CombinedSoilClimate", quiet = TRUE) |> st_drop_geometry()
ecoregions <- st_read(gdb, "StudyAreaEcoregions", quiet = TRUE) |> st_drop_geometry()
mat <- st_read(gdb, "TheMatrix", quiet = TRUE)
root <- ecoregions |> filter(eco_code == root_code)

# Component -> polygon field -> root mean -> root SD -> stored difference field.
spec <- tibble(
  component = c("TEMP", "PREC", "OC", "PH", "TX"),
  value = c("MeanAnnTemp", "MeanAnnPrec", "T_OC", "T_PH_H2O", "TextureRank"),
  mean = c("MEAN_MeanAnnTemp", "MEAN_MeanAnnPrec", "MEAN_T_OC",
           "MEAN_T_PH_H2O", "MEAN_TextureRank"),
  sd = c("STD_MeanAnnTemp", "STD_MeanAnnPrec", "STD_T_OC",
         "STD_T_PH_H2O", "STD_TextureRank")
)

# Historical discrepancy: TX differences were apparently computed with an SD
# near 1.894048, not the PA1222 summary SD of 1.023269. This empirical value
# is for checking the saved state only, NOT a SPADE production parameter.
texture_sd_inferred <- 1.894048

predict_difference <- function(value, area, mean, sd, scale = 0.001) {
  if (!is.finite(sd) || sd <= 0) stop("Reference SD must be positive")
  scale * area * abs(value - mean) / sd
}

error_stats <- function(observed, predicted, stage, component) {
  ok <- is.finite(observed) & is.finite(predicted)
  e <- predicted[ok] - observed[ok]
  tibble(stage = stage, component = component,
         n_total = length(observed), n_valid = sum(ok),
         n_missing = sum(!ok),
         max_error = if (length(e)) max(abs(e)) else NA_real_,
         rmse = if (length(e)) sqrt(mean(e^2)) else NA_real_)
}

# A. Reconstruct the polygon-level stored differences for the saved PA1222 root.
polygon_results <- bind_rows(lapply(seq_len(nrow(spec)), function(i) {
  s <- spec[i, ]
  denominator <- if (s$component == "TX") texture_sd_inferred else root[[s$sd]]
  predicted <- predict_difference(spatial[[s$value]], spatial$Shape_Area,
                                  root[[s$mean]], denominator, legacy_scale)
  observed <- spatial[[paste0(s$component, "_DIFFSTDAREA")]]
  error_stats(observed, predicted, "polygon_reconstruction", s$component)
}))

# Additional diagnostic: quantify TX disagreement using the stored root SD.
texture_stored_sd <- predict_difference(
  spatial$TextureRank, spatial$Shape_Area,
  root$MEAN_TextureRank, root$STD_TextureRank, legacy_scale)
texture_diagnostic <- error_stats(
  spatial$TX_DIFFSTDAREA, texture_stored_sd,
  "texture_stored_sd_diagnostic", "TX")

# B. Sum the SAVED polygon differences by comparison ecoregion.
# This validates spatial aggregation, not independent regeneration for all roots.
sum_fields <- c("Shape_Area", paste0(spec$component, "_DIFFSTDAREA"))
spatial_summary <- spatial |>
  group_by(Eco_Code) |>
  summarise(across(all_of(sum_fields), ~ sum(.x, na.rm = TRUE)), .groups = "drop")
names(spatial_summary)[match(sum_fields, names(spatial_summary))] <- c("SUM_SHAPE_AREA", paste0("SUM_", sum_fields[-1]))

reference_matrix <- mat |> filter(ROOTeCO == root_code)


joined <- inner_join(reference_matrix, spatial_summary, by = "Eco_Code",
                     suffix = c("_reference", "_reconstructed"))


aggregation_fields <- c("SUM_SHAPE_AREA", paste0("SUM_", sum_fields[-1]))
aggregation_results <- bind_rows(lapply(aggregation_fields, function(field) {
  error_stats(joined[[paste0(field, "_reference")]],
              joined[[paste0(field, "_reconstructed")]],
              "spatial_aggregation", field)
}))

summary <- bind_rows(polygon_results, texture_diagnostic, aggregation_results) |>
  mutate(pass = n_valid > 0 & !is.na(max_error) & max_error <= tolerance)

cat("SPADE Validation 03: PA1222 saved reference state\n")
cat("Tolerance:", tolerance, "\n")
cat("Note: TX polygon test uses empirically inferred SD =", texture_sd_inferred, "\n")
cat("Note: TX stored-SD diagnostic is expected to FAIL and is not a required pass.\n\n")
print(summary, n = Inf)
required_pass <- summary$pass[summary$stage != "texture_stored_sd_diagnostic"]
cat("Overall qualified result:", if (all(required_pass)) "PASS" else "FAIL", "\n")

# Interpretation:
# - Four variables match the documented standardized-difference formula using
#   PA1222 summary statistics; TX matches with an unexplained inferred SD.
# - Aggregation matches summation of the SAVED polygon intermediate values.
# - Not an independent validation of all 117 root-specific spatial calculations.
# - The legacy 0.001 scale cancels when forming final similarity scores.
# - Do not redistribute source geodatabase or row-level reference scores.
