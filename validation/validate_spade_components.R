# SPADE validation 02: individual environmental similarity scores
# Run: source("validate_spade_components.R")
# Install once: install.packages(c("sf", "dplyr", "tidyr"))
# Reads local ENASGIPS data; exports aggregate validation statistics only.

library(sf)
library(dplyr)
library(tidyr)

gdb <- "~/ENASGIPS/ENASGIPS_30/ENASGIPSWOE.gdb/"
tolerance <- 1e-6
output_csv <- "spade_component_validation_summary.csv"

# Component ordering matches ENASGIPS CalcDict.
components <- c("TEMP", "PREC", "OC", "PH", "TX")

# Reconstructed ENASGIPS transformation:
# S = min(1, 0.001 / (SUM_DIFFSTDAREA / SUM_SHAPE_AREA))
component_similarity <- function(difference, area, threshold = 0.001) {
  if (length(difference) != length(area)) stop("Different input lengths")
  if (any(!is.na(area) & (!is.finite(area) | area <= 0))) {
    stop("Area must be positive and finite")
  }
  if (any(!is.na(difference) & (!is.finite(difference) | difference < 0))) {
    stop("Difference must be nonnegative and finite")
  }
  d <- difference / area
  pmin(1, threshold / d) # D = 0 gives similarity 1
}

if (!dir.exists(path.expand(gdb))) stop("Geodatabase not found: ", path.expand(gdb))
mat <- sf::st_read(gdb, layer = "TheMatrix", quiet = TRUE)

# Explicit correspondence between intermediate and reference fields.
fields <- c("SUM_SHAPE_AREA",
            paste0("SUM_", components, "_DIFFSTDAREA"),
            paste0(components, "_SCORE"))
missing_fields <- setdiff(fields, names(mat))
if (length(missing_fields)) stop("Missing fields: ", paste(missing_fields, collapse = ", "))

validation <- bind_rows(lapply(components, function(k) {
  observed <- mat[[paste0(k, "_SCORE")]]
  predicted <- component_similarity(
    mat[[paste0("SUM_", k, "_DIFFSTDAREA")]],
    mat$SUM_SHAPE_AREA
  )
  tibble(component = k, observed = observed, predicted = predicted,
         error = predicted - observed)
}))

summary <- validation |>
  group_by(component) |>
  summarise(
    n_total = n(),
    n_valid = sum(is.finite(error)),
    n_missing = sum(!is.finite(error)),
    max_error = if (all(!is.finite(error))) NA_real_ else max(abs(error[is.finite(error)])),
    mean_error = if (all(!is.finite(error))) NA_real_ else mean(abs(error[is.finite(error)])),
    rmse = if (all(!is.finite(error))) NA_real_ else sqrt(mean(error[is.finite(error)]^2)),
    .groups = "drop"
  ) |>
  mutate(pass = n_valid > 0 & !is.na(max_error) & max_error <= tolerance)

cat("SPADE / ENASGIPS component similarity validation\n")
cat("Formula: pmin(1, 0.001 * area / difference)\n")
cat("Tolerance:", tolerance, "\n")
cat("Valid comparisons:", sum(summary$n_valid), "/", sum(summary$n_total), "\n")
cat("Overall:", if (all(summary$pass)) "PASS" else "FAIL", "\n\n")
print(summary, n = Inf)

