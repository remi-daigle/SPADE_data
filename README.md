# SPADE

**An open workflow for environmental similarity analysis of terrestrial ecoregions**

SPADE is an independent, reproducible R-based project for comparing soil and climate conditions among terrestrial ecoregions. It is being developed with pesticide environmental assessment in mind, while keeping the underlying data and calculations accessible without proprietary GIS software.

SPADE uses independently acquired environmental data and a reconstructed similarity approach informed by ENASGIPS. **SPADE is not an official ENASGIPS implementation or a reproduction of its historical datasets.**

> **Project status:** Working research pipeline and first-generation analytical outputs. 

## What SPADE does

1. Defines a geographic study area for Europe and North America using continent boundaries rather than treating all territory of transcontinental countries as European.
2. Clips WWF terrestrial ecoregions to that study area and partitions processing into geographic tiles, including areas near the antimeridian.
3. Combines HWSD v2.2 soil attributes with ERA5 climate climatologies for **1991–2020**.
4. Calculates eligible-area-weighted environmental means and standard deviations for five variables.
5. Calculates **directed**, reference-specific similarity components and configurable weighted combinations.
6. Exports compact data products for analysis, mapping, and prospective downstream interfaces.

## Environmental variables

| Component | SPADE field | Interpretation |
| --- | --- | --- |
| Temperature (TEMP) | `temperature_c` | Mean annual air temperature, °C |
| Precipitation (PREC) | `precipitation_mm_year` | Annual precipitation, mm/year |
| Organic carbon (OC) | `organic_carbon` | HWSD-derived soil organic carbon; confirm source-unit convention in the processing lookup |
| Soil pH (PH) | `ph` | HWSD-derived soil pH |
| Texture (TX) | `texture_rank` | Numeric soil-texture rank used in the similarity calculation |

Area weights are derived from raster-cell area, soil eligibility, and estimated fractional polygon overlap. The extraction currently uses `terra::extract(..., weights = TRUE)`; its overlap fractions are approximate. The tile-boundary area-conservation check remains a useful additional validation.


## Data products

The final `spade_products` export step creates:

| File | Format | Contents |
| --- | --- | --- |
| `spade_ecoregions.gpkg` | GeoPackage | Study-area ecoregion geometries and identifiers |
| `spade_environment.parquet` | Parquet | One row per ecoregion: eligible area and environmental means, SDs, valid areas |
| `spade_similarity_components.parquet` | Parquet | `reference_eco`, `comparison_eco`, `component`, `similarity` |
| `spade_similarity_equal.parquet` | Parquet | Directed pairwise similarity with equal 20% component weights |


## Similarity methodology

For reference ecoregion *r*, comparison ecoregion *j*, environmental variable *k*, and comparison observations *i*, SPADE computes an area-weighted mean absolute standardized difference:

$$
D_{rjk} =
\frac{
  \sum_{i \in j} A_i \left|x_{ik} - \mu_{rk}\right|
}{
  \sigma_{rk} \sum_{i \in j} A_i
}
$$

Here `A` is eligible area, `x` is the comparison observation, and `mu` and `sigma` are the **reference** ecoregion's area-weighted mean and standard deviation. For positive reference SD, component similarity is:

$$
S_{rjk} =
\min\left(
  1,\frac{1}{D_{rjk}}
\right)
$$

with `S = 1` when `D = 0`. The default overall score is the arithmetic mean of the five components:

$$
S_{rj} =
\frac{1}{5}
\left(
S_{\mathrm{TEMP}} +
S_{\mathrm{PREC}} +
S_{\mathrm{OC}} +
S_{\mathrm{PH}} +
S_{\mathrm{TX}}
\right)
$$

Because reference statistics change when the direction is reversed, **similarity is generally asymmetric**.

### Zero-variance convention

The available ENASGIPS methodological description does not establish a rule for reference SD = 0. SPADE therefore documents its own convention: for a constant reference distribution, comparison values numerically identical to the reference receive component similarity 1; otherwise they receive 0. The implementation separates exact zero-SD detection from a small value-comparison tolerance (currently `1e-8`). This is **SPADE-specific**, not a verified ENASGIPS behaviour. Truly constant soil variables are assigned SD exactly zero by tracking observation minima and maxima during aggregation.


## Reproducing the analysis

The pipeline uses R with `{targets}`, `{sf}`, `{terra}`, `{arrow}`, and supporting packages. The exact package environment should be restored from the project's `renv.lock` when available.

```r
renv::restore()
targets::tar_manifest()
targets::tar_make()
```

A full build may download substantial external datasets and perform long-running raster operations. Ensure source credentials and paths are configured for the local environment before running the full pipeline. 

To inspect existing analytical results once raw data acquisition and processing steps have been completed:

```r
stats <- targets::tar_read(tile_stats)
similarity <- targets::tar_read(similarity_matrix)
head(stats)
head(similarity)
```

To generate final `spade_products`:

```r
targets::tar_make(names = spade_products)
```

## Provenance, licensing, and independence

- **WWF terrestrial ecoregions:** Geographic units. WWF. [Accessed on 2026-12-22]. WWF ecoregions. Retrieved December 14, 2026, from https://www.arcgis.com/sharing/rest/content/items/1c898239f8234ace82bf41302811916f


- **HWSD v2.2:** Source for soil data. FAO & IIASA. Harmonized World Soil Database version 2.2. [Accessed on 2026-12-22]. https://data.apps.fao.org/catalog/iso/ff5c613c-75bb-46a9-a162-bc728059b465. Licence: CC BY 4.0 # For the HWSD v2.2 technical report # Nachtergaele, F., van Velthuizen, H., Verelst, L., Wiberg, D. & Fischer, G. (forthcoming). Harmonized World Soil Database version 2.2. Rome, FAO & Laxenburg, IIASA

- **ERA5:** monthly climate source used to derive 1991–2020 annual and climatological values. Copernicus Climate Change Service (2023): ERA5 monthly averaged data on single levels from 1940 to present. Copernicus Climate Change Service (C3S) Climate Data Store (CDS). DOI: 10.24381/cds.f17050d7 [Accessed on 2026-12-22]
and:
Hersbach, H., Bell, B., Berrisford, P., Biavati, G., Horányi, A., Muñoz Sabater, J., Nicolas, J., Peubey, C., Radu, R., Rozum, I., Schepers, D., Simmons, A., Soci, C., Dee, D., Thépaut, J-N. (2023): ERA5 monthly averaged data on single levels from 1940 to present. Copernicus Climate Change Service (C3S) Climate Data Store (CDS), DOI: 10.24381/cds.f17050d7 [Accessed on 2026-12-22]

## Contributing and project status

SPADE is an evolving independent research project. Report reproducible issues with the relevant target name, input configuration, and diagnostic output, without uploading restricted historical source data. Scientific changes to the similarity equations or geographic selection should be documented and versioned separately from interface changes.
