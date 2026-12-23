library(sf)
library(dplyr)
library(rnaturalearth)
library(rnaturalearthhires)

spade_ecoregion_countries <- function(ecoregions) {
  # Preserve the caller's S2 setting.
  old_s2 <- sf::sf_use_s2()

  on.exit(
    invisible(
      sf::sf_use_s2(old_s2)
    ),
    add = TRUE
  )

  sf::sf_use_s2(TRUE)

  # SPADE's geographically clipped ecoregions
  eco <- ecoregions |>
    sf::st_transform(4326) |>
    sf::st_make_valid() |>
    dplyr::select(eco_code)

  # Natural Earth country boundaries
  countries <- rnaturalearth::ne_countries(
    scale = 50,
    returnclass = "sf"
  ) |>
    sf::st_transform(4326) |>
    sf::st_make_valid() |>
    dplyr::transmute(
      country_iso3 = adm0_a3,
      country_name = admin
    )

  # Calculate ecoregion areas geodesically.
  eco_area <- eco |>
    dplyr::mutate(
      eco_area_km2 = as.numeric(
        sf::st_area(eco)
      ) /
        1e6
    ) |>
    sf::st_drop_geometry() |>
    dplyr::select(
      eco_code,
      eco_area_km2
    )

  # Intersect in geographic coordinates using S2.
  intersections <- suppressWarnings(
    sf::st_intersection(
      eco,
      countries
    )
  )

  # Calculate geodesic intersection areas.
  result <- intersections |>
    dplyr::mutate(
      overlap_km2 = as.numeric(
        sf::st_area(intersections)
      ) /
        1e6
    ) |>
    sf::st_drop_geometry() |>
    dplyr::group_by(
      eco_code,
      country_iso3,
      country_name
    ) |>
    dplyr::summarise(
      overlap_km2 = sum(overlap_km2),
      .groups = "drop"
    ) |>
    dplyr::left_join(
      eco_area,
      by = "eco_code"
    ) |>
    dplyr::mutate(
      overlap_pct = 100 * overlap_km2 / eco_area_km2
    ) |>
    dplyr::select(
      eco_code,
      country_iso3,
      country_name,
      overlap_km2,
      overlap_pct
    ) |>
    dplyr::arrange(
      eco_code,
      dplyr::desc(overlap_km2)
    )

  result
}
