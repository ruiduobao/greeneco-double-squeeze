# Data inputs and where they must be placed

The package ships no raw data. This note lists every external input, the
format the code expects, the logical path key under which it must be provided
and the state of its provenance.

Configuration: copy `config/paths.example.json` to `config/paths.json`, edit it
and export `GREENECO_PATHS=<that file>`. The published copies of the original
sources read their paths through that file; the `greeneco` package reads them
through `greeneco.paths.PathConfig`.

## 1. Global analysis layers (one common grid)

Every layer must be on the same grid: 362880 x 141120 cells, EPSG:4326, cell
size 1/1008 degree, centre registered (the first cell centre at lon -180,
lat 80). The `s1_global_pass.py` stage asserts that the layers share the
transform of the country raster to within 1e-10 degree.

| key | layer | dtype | role |
|---|---|---|---|
| `layer_b_data` | `country_mask_uint16.tif` | uint16 | country code, 0 = none |
| `layer_b_data` | `Carbon_Index_float32_LZW.tif` | float32 | carbon index in [0, 1] |
| `layer_b_data` | `Biodiv_Index_float32_LZW.tif` | float32 | biodiversity index in [0, 1] |
| `layer_c_data` | `PVOUT_algined.tif` | float | kWh/kWp/day |
| `layer_c_data` | `cf_iec2_cog_100m_algined.tif` | float | wind capacity factor in [0, 1] |
| `layer_c_data` | `NASADEM_slope.tif` | float | slope in degrees |
| `layer_c_data` | `FCS30_2020_buildable_pct_100m_strict.tif` | uint8 | strict buildable percent, 255 = invalid |
| `layer_c_data` | `FCS30_2020_buildable_pct_100m_expanded.tif` | uint8 | expanded buildable percent |
| `layer_b_data` | `mask_S1_core_PA.tif`, `mask_S2_all_PA_raw.tif`, `mask_S3_strict_PA_buffered.tif` | uint8 | legacy protected-area masks |
| `repair_workspace` | `01_inputs/tiles/I01_slope_repaired_nordic.tif` | float | repaired Nordic slope (same grid, integer offset) |
| `workspace` | `05_summaries/global_quantiles.csv` | csv | the frozen quantile table |

The global quantiles table has the columns `index, quantile, value, n_valid`
and holds the eight values listed in `docs/METHODS.md`.

**Not recoverable from public data.** The builder that turns SoilGrids and ESA
CCI Biomass into the carbon index was not recovered. The carbon index is a
prepared input; the frozen artefact is the raster above and the quantile
table. The same holds for the biodiversity index, whose AOH-based builder
(`step0_biodiversity_index.py`) exists but needs the four AOH layers.

## 2. Protected-area vector inputs

| key | input | role |
|---|---|---|
| `wdpa_dir` | `shard_0`, `shard_1`, `shard_2` with `WDPA_Feb2026_Public_shp-polygons.shp` | the three WDPA shards; the fields `SITE_PID, IUCN_CAT, STATUS, DESIG_ENG, REALM, ISO3` are read |
| `china_pa_zones` | `全国自然保护地功能区_20201224.shp` with the field `ZRGNFQ` | the Chinese functional zones |

The rasteriser burns a pixel when its centre lies inside a polygon
(`gdal_rasterize` default), repairs invalid geometries with
`shapely.make_valid`, and writes four bands: core, all, buffered all and a
legacy reproduction layer.

## 3. Facility inputs

| key | input | role |
|---|---|---|
| `facility_footprints` | `STEP2_exposure_matrix_polygons.gpkg` with `facility_id, facility_type, area_m2` | the footprint polygons; a point facility contributes its centroid pixel |
| `facility_centroids` | `STEP2_exposure_matrix_centroids.gpkg` with `facility_id` | the centroid of each footprint |
| `workspace` | `outputs/s1_footprint_status.parquet` with `facility_id, iso3` | the country attribution |
| `workspace` | `outputs/country_bbox.csv` with `code, iso3, r0, r1, c0, c1` | the bounding box of each country in the product |

A footprint pixel is taken by the pixel-centre rule; if the polygon covers no
centre, the all-touched rule is used, and otherwise the centroid pixel. The
exclusion set of the existing facilities is every pixel touched by any
footprint (all-touched rule).

## 4. Outputs of the pipeline

| stage | output | role |
|---|---|---|
| `s1_build_pa_new.py` | `stage1_data/global/pa_new/pa_new.tif` | the protected-area byte layer |
| `s1_global_pass.py` | `stage1_data/global/product/{country,flags,eco,cq,bq,pvq,cfq,bs}.tif` | the quantised global product |
| `s1_sources_global.py` | `outputs/global_sources/{facilities.parquet,footprint_pixels.npz,excl_keys.npy,cohort_summary.csv,sources_report.json}` | the facility table and the exclusion set |
| `s1_match_global.py` | `outputs/global_match/<ISO>/{summary.csv,facilities_*.parquet,assign_*.parquet}` | the per-country relocation results |
| `s1_table1_new.py` | `outputs/table1_new/{table1_country.parquet,table1_global.csv}` | technical potential and ecological exposure |
| `s1_nulls.py` | `outputs/global_nulls/` | the N1 and N2 null results |
| `s1_selectivity_*.py` | `outputs/selectivity_validation/` | the non-circular selectivity tests |

The product byte layouts are documented in `docs/METHODS.md` and in the module
docstrings of the published sources.

## 5. What is shipped here

`data/reference/` holds four small frozen tables: the quantile table, the
country codebook, the published per-country and global Table 1, the published
per-country relocation results and the published elasticity table. They are
research outputs, not raw data; see `data/reference/README.md`.

## 6. Machine discipline

The original project runs the heavy stages on a solid-state disk and reads the
network and archive volumes sequentially, once. Do not read them repeatedly.
The memory footprint of the global pass is bounded by the window size, and the
relocation stage is the expensive one: it solves one min-cost max-flow per
country, variant and radius.
