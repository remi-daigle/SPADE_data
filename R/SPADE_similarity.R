library(arrow)
library(dplyr)
library(tibble)

spade_similarity_variables <- c(
  TEMP = "temperature_c",
  PREC = "precipitation_mm_year",
  OC = "organic_carbon",
  PH = "ph",
  TX = "texture_rank"
)

spade_similarity_reference <- function(
  reference_code,
  stats,
  tile_dir = "data/processed/full/tiles",
  output_dir = "data/processed/similarity/components",
  sd_tolerance = 0,
  value_tolerance = 1e-8
) {
  reference <- stats |>
    filter(eco_code == reference_code)

  if (nrow(reference) != 1L) {
    stop("Reference ecoregion not found: ", reference_code)
  }

  dataset <- arrow::open_dataset(
    tile_dir,
    format = "parquet"
  )

  results <- vector(
    "list",
    length(spade_similarity_variables)
  )

  for (k in seq_along(spade_similarity_variables)) {
    component <- names(spade_similarity_variables)[k]
    variable <- unname(spade_similarity_variables[k])

    mu <- reference[[paste0(variable, "_mean")]]
    sigma <- reference[[paste0(variable, "_sd")]]

    # Zero-variance reference handling
    if (sigma <= sd_tolerance) {
      differences <- dataset |>
        mutate(
          weighted_difference = area_m2 * abs(.data[[variable]] - mu)
        ) |>
        group_by(eco_code) |>
        summarise(
          area = sum(area_m2),
          difference = sum(weighted_difference)
        ) |>
        collect()

      scores <- differences |>
        mutate(
          score = if_else(
            difference / area <= value_tolerance,
            1,
            0
          )
        )
    } else {
      differences <- dataset |>
        mutate(
          weighted_difference = area_m2 * abs(.data[[variable]] - mu)
        ) |>
        group_by(eco_code) |>
        summarise(
          area = sum(area_m2),
          difference = sum(weighted_difference)
        ) |>
        collect()

      scores <- differences |>
        mutate(
          standardized_difference = difference / area / sigma,
          score = if_else(
            standardized_difference == 0,
            1,
            pmin(1, 1 / standardized_difference)
          )
        )
    }

    results[[k]] <- scores |>
      transmute(
        reference_eco = reference_code,
        comparison_eco = eco_code,
        component = component,
        similarity = score
      )
  }

  output <- bind_rows(results)

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  file <- file.path(
    output_dir,
    paste0(reference_code, ".parquet")
  )

  # Write to a unique temporary file first.
  tmp <- tempfile(
    pattern = paste0(reference_code, "_"),
    tmpdir = output_dir,
    fileext = ".parquet"
  )

  on.exit(
    if (file.exists(tmp)) unlink(tmp),
    add = TRUE
  )

  arrow::write_parquet(
    output,
    tmp,
    compression = "zstd"
  )

  # Verify temporary output.
  if (!file.exists(tmp) || file.size(tmp) == 0) {
    stop("Parquet writing failed for ", reference_code)
  }

  # Replace existing output.
  if (file.exists(file)) {
    unlink(file)
  }

  if (!file.rename(tmp, file)) {
    stop(
      "Could not finalize similarity file for ",
      reference_code
    )
  }

  normalizePath(file)
}
