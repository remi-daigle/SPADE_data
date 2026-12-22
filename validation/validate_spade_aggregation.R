# SPADE validation 01: reproduce ENASGIPS weighted aggregation
# Run: source('validate_spade_aggregation.R')
# Install once: install.packages(c('sf', 'dplyr', 'tidyr', 'stringr'))
# Reads reference data locally; writes only aggregate validation statistics.

library(sf)
library(dplyr)
library(tidyr)
library(stringr)

gdb <- "~/ENASGIPS/ENASGIPS_30/ENASGIPSWOE.gdb/"
tolerance <- 1e-6

# Read nonspatial matrix and only necessary fields from the wide spatial layer.
mat <- sf::st_read(gdb, layer = "TheMatrix", quiet = TRUE)
sim <- sf::st_read(gdb, layer = "EcoregionSIM", quiet = TRUE) |>
  sf::st_drop_geometry()

# Exactly formatted reference columns: SIM + root code + '_' + ten digits.
pattern <- "^SIM([A-Z]{2}[0-9]{4})_([0-9]{10})$"
sim_cols <- grep(pattern, names(sim), value = TRUE)

reference <- sim |>
  select(Eco_Code, all_of(sim_cols)) |>
  pivot_longer(cols = all_of(sim_cols), names_to = "field",
               values_to = "reference_score") |>
  mutate(ROOTeCO = str_match(field, pattern)[, 2],
         weighting = str_match(field, pattern)[, 3]) |>
  select(ROOTeCO, Eco_Code, weighting, reference_score)

# ENASGIPS CalcDict ordering: TEMP, PREC, OC, PH, TX.
# '99' denotes a single-variable 100% configuration.
# '33' is literal 33%, so three active variables total 99%.
decode_weights <- function(code) {
  if (length(code) != 1L || is.na(code) || !grepl("^[0-9]{10}$", code)) {
    stop("Invalid weight code: ", code)
  }
  w <- as.numeric(substring(code, seq(1L, 9L, 2L), seq(2L, 10L, 2L)))
  names(w) <- c("TEMP", "PREC", "OC", "PH", "TX")
  w[w == 99] <- 100
  if (sum(w) <= 0 || sum(w) > 100) stop("Invalid weight total: ", code)
  w / 100 # IMPORTANT: do not renormalize to sum to one
}

calculate_similarity <- function(data, weights) {
  cols <- paste0(names(weights), "_SCORE")
  as.vector(as.matrix(data[, cols, drop = FALSE]) %*% weights)
}

weight_codes <- sort(unique(reference$weighting))
predictions <- bind_rows(lapply(weight_codes, function(code) {
  tibble(
    ROOTeCO = mat$ROOTeCO,
    Eco_Code = mat$Eco_Code,
    weighting = code,
    spade_score = calculate_similarity(mat, decode_weights(code))
  )
}))

validation <- reference |>
  inner_join(predictions, by = c("ROOTeCO", "Eco_Code", "weighting")) |>
  mutate(error = spade_score - reference_score)

summary <- validation |>
  group_by(weighting) |>
  summarise(
    n_total = n(),
    n_valid = sum(!is.na(error)),
    n_missing = sum(is.na(error)),
    max_error = max(abs(error), na.rm = TRUE),
    mean_error = mean(abs(error), na.rm = TRUE),
    rmse = sqrt(mean(error^2, na.rm = TRUE)),
    .groups = "drop"
  ) |>
  mutate(
    pass = n_valid > 0 & max_error <= tolerance
  ) |>
  arrange(desc(max_error), weighting)

cat("SPADE / ENASGIPS aggregation validation\n")
cat("Weight configurations:", nrow(summary), "\n")
cat("Pairwise comparisons:", nrow(validation), "\n")
cat("Maximum absolute error:", format(max(summary$max_error), scientific = TRUE), "\n")
cat("Tolerance:", tolerance, "\n")
cat("Overall:", if (all(summary$pass)) "PASS" else "FAIL", "\n\n")
print(summary, n = Inf)
