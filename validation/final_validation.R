library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)
library(targets)

# --------------------------------------------------
# 1. Read ENASGIPS historical similarity
# --------------------------------------------------

gdb <- "~/ENASGIPS/ENASGIPS_30/ENASGIPSWOE.gdb/"

legacy <- st_read(
  gdb,
  layer = "EcoregionSIM",
  quiet = TRUE
) |>
  st_drop_geometry()

# Equal weights: 20% for each of five components
weight_code <- "2020202020"

pattern <- paste0(
  "^SIM([A-Z]{2}[0-9]{4})_",
  weight_code,
  "$"
)

sim_cols <- grep(
  pattern,
  names(legacy),
  value = TRUE
)

cat("Equal-weight reference columns:", length(sim_cols), "\n")

# Convert historical scores to long format
enasgips <- legacy |>
  select(
    comparison_eco = Eco_Code,
    all_of(sim_cols)
  ) |>
  pivot_longer(
    cols = all_of(sim_cols),
    names_to = "field",
    values_to = "enasgips_similarity"
  ) |>
  mutate(
    reference_eco = sub(
      pattern,
      "\\1",
      field
    )
  ) |>
  select(
    reference_eco,
    comparison_eco,
    enasgips_similarity
  )

# --------------------------------------------------
# 2. Read SPADE similarities
# --------------------------------------------------

spade <- targets::tar_read(
  similarity_matrix
) |>
  select(
    reference_eco,
    comparison_eco,
    spade_similarity = similarity
  )

# --------------------------------------------------
# 3. Join shared ecoregion comparisons
# --------------------------------------------------

comparison <- inner_join(
  enasgips,
  spade,
  by = c(
    "reference_eco",
    "comparison_eco"
  )
) |>
  filter(
    reference_eco != comparison_eco,
    is.finite(enasgips_similarity),
    is.finite(spade_similarity)
  )

cat("Shared comparisons:", nrow(comparison), "\n")

# --------------------------------------------------
# 4. Calculate comparison statistics
# --------------------------------------------------

comparison_stats <- comparison |>
  summarise(
    n = n(),
    correlation = cor(
      enasgips_similarity,
      spade_similarity
    ),
    mean_difference = mean(
      spade_similarity - enasgips_similarity
    ),
    rmse = sqrt(
      mean(
        (spade_similarity - enasgips_similarity)^2
      )
    )
  )

print(comparison_stats)

# --------------------------------------------------
# 5. Plot
# --------------------------------------------------

p <- ggplot(
  comparison,
  aes(
    x = enasgips_similarity,
    y = spade_similarity
  )
) +
  geom_point(
    alpha = 0.15,
    size = 0.7,
    colour = "#2166AC"
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "red"
  ) +
  coord_equal(
    xlim = c(0, 1),
    ylim = c(0, 1)
  ) +
  labs(
    title = "ENASGIPS vs SPADE environmental similarity",
    subtitle = "Equal weights (20% per component), shared ecoregion pairs",
    x = "ENASGIPS similarity",
    y = "SPADE similarity"
  ) +
  theme_minimal()

print(p)
