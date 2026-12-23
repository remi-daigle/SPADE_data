spade_export_products <- function(
  ecoregions,
  stats,
  component_files,
  similarity_matrix,
  ecoregion_countries,
  output_dir = "data/products"
) {
  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  # 1. Ecoregion geometries
  eco_file <- file.path(
    output_dir,
    "spade_ecoregions.gpkg"
  )

  sf::st_write(
    ecoregions,
    eco_file,
    delete_dsn = TRUE,
    quiet = TRUE
  )

  # 2. Environmental summaries
  env_file <- file.path(
    output_dir,
    "spade_environment.parquet"
  )

  arrow::write_parquet(
    stats,
    env_file,
    compression = "zstd"
  )

  # 3. Individual similarity components
  components <- dplyr::bind_rows(
    lapply(
      component_files,
      arrow::read_parquet
    )
  )

  component_file <- file.path(
    output_dir,
    "spade_similarity_components.parquet"
  )

  arrow::write_parquet(
    components,
    component_file,
    compression = "zstd"
  )

  # 4. Default equal-weight similarity
  similarity_file <- file.path(
    output_dir,
    "spade_similarity_equal.parquet"
  )

  arrow::write_parquet(
    similarity_matrix,
    similarity_file,
    compression = "zstd"
  )

  country_file <- file.path(
    output_dir,
    "spade_ecoregion_countries.parquet"
  )

  arrow::write_parquet(
    ecoregion_countries,
    country_file,
    compression = "zstd"
  )

  c(
    eco_file,
    env_file,
    component_file,
    similarity_file,
    country_file
  )
}
