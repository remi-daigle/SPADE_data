# library(geotargets)
# library(tarchetypes)
# # Load other packages as needed. tar_option_set( packages = c("sf", "arcpullr", "terra", "geotargets", "dplyr") ) Replace the target list below with your own:
# list(
#   tar_target(name = ecoregions, command = {
#     # https://www.arcgis.com/home/item.html?id=1c898239f8234ace82bf41302811916f#overview
#     arcpullr::get_spatial_layer(
#       "https://services8.arcgis.com/7L75T5PDROpCazRR/arcgis/rest/services/WWF_ecoregions/FeatureServer/0"
#     )
#   }),
#   tar_terra_rast(name = HWSD, command = {
#     # Citation: # For the HWSD v2.2 dataset # FAO & IIASA. Harmonized World Soil Database version 2.2. [Accessed on DD Month YYYY]. https://data.apps.fao.org/catalog/iso/ff5c613c-75bb-46a9-a162-bc728059b465. Licence: CC BY 4.0 # For the HWSD v2.2 technical report # Nachtergaele, F., van Velthuizen, H., Verelst, L., Wiberg, D. & Fischer, G. (forthcoming). Harmonized World Soil Database version 2.2. Rome, FAO & Laxenburg, IIASA
#     # https://www.fao.org/gaez/news-detail/harmonized-world-soil-database-version-2.2-supports-agroecological-assessments/en
#     # the url is the "Download the data from Google Cloud Storage" link at the bottom of # https://data.apps.fao.org/gaez/?lang=en&share=f-cb901c52-a4fc-4427-817c-1639148e8a9f
#     terra::rast(
#       "https://storage.googleapis.com/fao-gismgr-gaez-v5-data/DATA/GAEZ-V5/MAP/GAEZ-V5.HWSDV22.tif"
#     )
#   })
# )

# SPADE modern source acquisition (v0.1)
# Run targets::tar_make() from project root.
# First install: install.packages(c('targets','curl','terra','sf','ecmwfr'))
# ERA5 requests require a CDS account, accepted licence and ecmwfr key.
# Data files are not intended for Git commits.

library(targets)
library(crew)

tar_option_set(
  controller = crew_controller_local(workers = 2),
  packages = c(
    'curl',
    'terra',
    'sf',
    'ecmwfr',
    'arcpullr',
    'arrow',
    'rnaturalearth',
    'dplyr'
  )
)
source("R/SPADE_analysis_stage1.R")
source("R/SPADE_integrate_nova_scotia.R")
source("R/SPADE_similarity_pilot.R")
source("R/SPADE_tiled_pipeline.R")
source("R/SPADE_similarity.R")
source("R/SPADE_products.R")
source("R/SPADE_countries.R")


# Initial development period. Change this explicitly for a different baseline.
climate_years <- 1991:2020
# N/W/S/E; includes Europe and North America, excluding much of the globe.
climate_regions <- function() {
  list(
    north_america = c(85, -180, 15, -45),
    europe = c(85, -45, 30, 70),
    aleutians = c(65, 170, 45, 180)
  )
}

sources <- list(
  hwsd_raster = 'https://data.apps.fao.org/catalog/dataset/fedae0d8-677c-47a7-9049-6cba560e6c0a/resource/3d3ad0cb-c840-4eea-8ae1-fada78c5eebb/download/hwsd2.2_raster.zip',
  hwsd_database = 'https://data.apps.fao.org/catalog/dataset/fedae0d8-677c-47a7-9049-6cba560e6c0a/resource/2a815078-f166-4fd6-af0c-733235c15daf/download/hwsd2.2_db.zip'
)

spade_download <- function(url, destination) {
  dir.create(dirname(destination), recursive = TRUE, showWarnings = FALSE)
  if (!file.exists(destination) || file.size(destination) == 0) {
    partial <- paste0(destination, '.part')
    on.exit(if (file.exists(partial)) unlink(partial), add = TRUE)
    curl::curl_download(url, partial, mode = 'wb')
    if (!file.exists(partial) || file.size(partial) == 0) {
      stop('Empty download: ', url)
    }
    if (!file.rename(partial, destination)) {
      stop('Could not save: ', destination)
    }
  }
  normalizePath(destination)
}

spade_extract <- function(archive, folder) {
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  members <- utils::unzip(archive, list = TRUE)$Name
  if (!length(members)) {
    stop('Empty ZIP: ', archive)
  }
  if (any(grepl('(^/|(^|/)\\.\\.(/|$)|^[A-Za-z]:)', members))) {
    stop('Unsafe ZIP paths')
  }
  utils::unzip(archive, exdir = folder)
  files <- file.path(folder, members)
  files <- files[file.exists(files) & !dir.exists(files)]
  if (!length(files)) {
    stop('No files extracted from ', archive)
  }
  normalizePath(files)
}

# CDS monthly averaged reanalysis. Check the API request displayed in the CDS
# dataset Download tab if the catalogue schema changes.
spade_era5_request <- function(year, bbox) {
  list(
    dataset_short_name = "reanalysis-era5-single-levels-monthly-means",

    product_type = "monthly_averaged_reanalysis",

    variable = c(
      "2m_temperature",
      "total_precipitation"
    ),

    year = as.character(year),

    month = sprintf("%02d", 1:12),

    time = "00:00",

    area = paste(bbox, collapse = "/"),

    data_format = "netcdf",

    download_format = "unarchived",

    target = sprintf(
      "era5_monthly_%d.nc",
      year
    )
  )
}

spade_era5_regional_request <- function(job) {
  request <- spade_era5_request(
    year = job$year,
    bbox = job$bbox
  )

  request$target <- sprintf(
    "era5_%s_%d.nc",
    job$region,
    job$year
  )

  request
}

spade_era5_download <- function(request) {
  dir.create(
    "data/raw/era5",
    recursive = TRUE,
    showWarnings = FALSE
  )

  path <- ecmwfr::wf_request(
    request,
    path = "data/raw/era5",
    transfer = TRUE
  )

  if (length(path) != 1 || !file.exists(path)) {
    stop("CDS returned no file: ", request$target)
  }

  normalizePath(path)
}


spade_era5_jobs <- function(years, regions) {
  jobs <- list()

  for (region in names(regions)) {
    for (year in years) {
      jobs[[length(jobs) + 1L]] <- list(
        region = region,
        year = as.integer(year),
        bbox = regions[[region]]
      )
    }
  }

  jobs
}

spade_era5_regional_request <- function(job) {
  request <- spade_era5_request(
    year = job$year,
    bbox = job$bbox
  )

  request$target <- sprintf(
    "era5_%s_%d.nc",
    job$region,
    job$year
  )

  request
}

spade_era5_regional_annual <- function(file, job) {
  extracted <- spade_extract_era5(file)

  spade_era5_annual(
    files = extracted,
    year = job$year,
    region = job$region
  )
}

spade_era5_region_climatology <- function(
  annual_files,
  region
) {
  pattern <- sprintf(
    "^era5_%s_[0-9]{4}\\.tif$",
    region
  )

  selected <- annual_files[
    grepl(pattern, basename(annual_files))
  ]

  if (length(selected) != 30L) {
    stop(
      "Expected 30 annual files for ",
      region,
      "; found ",
      length(selected)
    )
  }

  spade_era5_climatology(
    files = selected,
    output = file.path(
      "data/processed/era5/climatology",
      sprintf(
        "era5_%s_1991_2020.tif",
        region
      )
    )
  )
}

# Optional historical WWF geography, or a new openly licensed ecoregion layer.
# Provide a local GeoPackage rather than depending on an unstable feature service.
spade_ecoregions <- function(path) {
  if (!file.exists(path)) {
    stop('Set SPADE_ECOREGIONS_GPKG to an existing ecoregions GeoPackage')
  }
  x <- sf::st_read(path, quiet = TRUE)
  if (!nrow(x)) {
    stop('Empty ecoregion layer')
  }
  if (!any(c('eco_code', 'ECO_CODE', 'ECO_ID') %in% names(x))) {
    stop('Ecoregion identifier missing; define a stable ID crosswalk')
  }
  x
}

spade_prepare_ecoregions <- function(ecoregions, continents) {
  eco <- ecoregions |>
    sf::st_transform(4326) |>
    sf::st_make_valid()

  eco$eco_code <- as.character(eco$eco_code)

  eco <- eco |>
    dplyr::filter(
      grepl("^(NA|PA)[0-9]{4}$", eco_code)
    )

  study_area <- sf::st_union(continents)

  eco <- suppressWarnings(
    sf::st_intersection(eco, study_area)
  )

  eco |>
    dplyr::group_by(eco_code) |>
    dplyr::summarise(
      do_union = TRUE,
      .groups = "drop"
    )
}


spade_combine_similarity <- function(
  component_files,
  weights = c(
    TEMP = 0.2,
    PREC = 0.2,
    OC = 0.2,
    PH = 0.2,
    TX = 0.2
  )
) {
  scores <- dplyr::bind_rows(
    lapply(
      component_files,
      arrow::read_parquet
    )
  )

  scores |>
    mutate(
      weighted_score = similarity * weights[component]
    ) |>
    group_by(
      reference_eco,
      comparison_eco
    ) |>
    summarise(
      similarity = sum(weighted_score),
      .groups = "drop"
    )
}

spade_package_release <- function(
  files,
  version = "v0.1.0",
  output_dir = "data/releases"
) {
  if (!length(files) || any(!file.exists(files))) {
    stop(
      "Missing release files: ",
      paste(files[!file.exists(files)], collapse = ", ")
    )
  }

  # Resolve paths before changing the ZIP root.
  files <- normalizePath(
    files,
    winslash = "/",
    mustWork = TRUE
  )

  # All release products should be in one directory.
  roots <- unique(dirname(files))

  if (length(roots) != 1L) {
    stop("Release products must share one directory")
  }

  dir.create(
    output_dir,
    recursive = TRUE,
    showWarnings = FALSE
  )

  archive <- normalizePath(
    output_dir,
    winslash = "/",
    mustWork = TRUE
  )

  archive <- file.path(
    archive,
    sprintf("SPADE_data_%s.zip", version)
  )

  # zipr() resolves these filenames relative to root.
  zip::zipr(
    zipfile = archive,
    files = basename(files),
    root = roots,
    include_directories = FALSE
  )

  if (!file.exists(archive) || file.size(archive) == 0) {
    stop("Release archive was not created")
  }

  normalizePath(
    archive,
    winslash = "/",
    mustWork = TRUE
  )
}

c(
  list(
    tar_target(
      continents,
      arcpullr::get_spatial_layer(
        "https://services.arcgis.com/l0adjqp8XUQCr3Vv/ArcGIS/rest/services/World_Continents_GeoReference_Lines/FeatureServer/1",
        where = "CONTINENT IN ('Europe', 'North America')"
      ) |>
        sf::st_transform(4326) |>
        sf::st_make_valid()
    ),
    tar_target(name = ecoregions, command = {
      # https://www.arcgis.com/home/item.html?id=1c898239f8234ace82bf41302811916f#overview
      arcpullr::get_spatial_layer(
        "https://services8.arcgis.com/7L75T5PDROpCazRR/arcgis/rest/services/WWF_ecoregions/FeatureServer/0"
      )
    }),
    tar_target(
      full_ecoregions,
      spade_prepare_ecoregions(
        ecoregions,
        continents
      )
    ),
    tar_target(source_registry, sources),
    tar_target(
      hwsd_raster_zip,
      spade_download(
        source_registry$hwsd_raster,
        'data/raw/hwsd2.2_raster.zip'
      ),
      format = 'file'
    ),
    tar_target(
      hwsd_db_zip,
      spade_download(source_registry$hwsd_database, 'data/raw/hwsd2.2_db.zip'),
      format = 'file'
    ),
    tar_target(
      hwsd_raster_files,
      spade_extract(hwsd_raster_zip, 'data/raw/hwsd2.2/raster'),
      format = 'file'
    ),
    tar_target(
      hwsd_db_files,
      spade_extract(hwsd_db_zip, 'data/raw/hwsd2.2/database'),
      format = 'file'
    ),
    tar_target(
      hwsd_inventory,
      list(
        raster_files = basename(hwsd_raster_files),
        database_files = basename(hwsd_db_files)
      )
    ),
    tar_target(era5_year, climate_years, iteration = 'vector'),
    tar_target(
      era5_request,
      spade_era5_request(era5_year, climate_bbox),
      pattern = map(era5_year)
    ),
    tar_target(
      era5_file,
      spade_era5_download(era5_request),
      pattern = map(era5_request),
      format = 'file'
    ),
    tar_target(
      era5_extracted,
      spade_extract_era5(era5_file),
      pattern = map(era5_file),
      format = "file"
    ),
    tar_target(
      era5_annual_file,
      spade_era5_annual(
        files = era5_extracted,
        year = era5_year
      ),
      pattern = map(era5_extracted, era5_year),
      format = "file"
    ),

    tar_target(
      era5_climatology_file,
      spade_era5_climatology(era5_annual_file),
      format = "file"
    ),

    # Regional ERA5 acquisition and climatology
    tar_target(
      era5_regional_jobs,
      spade_era5_jobs(
        years = climate_years,
        regions = climate_regions()
      ),
      iteration = "list"
    ),

    tar_target(
      era5_regional_request,
      spade_era5_regional_request(
        era5_regional_jobs
      ),
      pattern = map(era5_regional_jobs),
      iteration = "list"
    ),

    tar_target(
      era5_regional_file,
      spade_era5_download(
        era5_regional_request
      ),
      pattern = map(era5_regional_request),
      format = "file"
    ),

    tar_target(
      era5_regional_annual_file,
      spade_era5_regional_annual(
        file = era5_regional_file,
        job = era5_regional_jobs
      ),
      pattern = map(
        era5_regional_file,
        era5_regional_jobs
      ),
      format = "file"
    ),

    tar_target(
      era5_region,
      names(climate_regions()),
      iteration = "vector"
    ),

    tar_target(
      era5_regional_climatology_file,
      spade_era5_region_climatology(
        annual_files = era5_regional_annual_file,
        region = era5_region
      ),
      pattern = map(era5_region),
      format = "file"
    ),

    tar_target(
      soil_properties_file,
      "data/intermediate/soil_properties.rds",
      format = "file"
    ),

    tar_target(
      soil_properties,
      readRDS(soil_properties_file)
    ),
    spade_analysis_targets(),
    spade_ns_targets(),
    spade_similarity_targets(),
    spade_tile_targets(),
    tar_target(
      similarity_reference,
      tile_stats$eco_code,
      iteration = "vector"
    ),

    tar_target(
      similarity_component_file,
      spade_similarity_reference(
        reference_code = similarity_reference,
        stats = tile_stats
      ),
      pattern = map(similarity_reference),
      format = "file"
    )
  ),

  tar_target(
    similarity_matrix,
    spade_combine_similarity(
      similarity_component_file
    )
  ),

  tar_target(
    spade_products,
    spade_export_products(
      ecoregions = full_ecoregions,
      stats = tile_stats,
      component_files = similarity_component_file,
      similarity_matrix = similarity_matrix,
      ecoregion_countries = ecoregion_countries
    ),
    format = "file"
  ),

  tar_target(
    spade_release_zip,
    spade_package_release(
      files = spade_products,
      version = "v0.2.0"
    ),
    format = "file"
  ),

  tar_target(
    ecoregion_countries,
    spade_ecoregion_countries(
      full_ecoregions
    )
  )
)
