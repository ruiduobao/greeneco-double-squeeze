# Reference data shipped with this package

| file | size | content | status |
|---|---|---|---|
| `inputs/global_quantiles.csv` | 8 rows | the frozen global quantiles of the carbon and biodiversity indices, with the number of valid pixels | derived from the prepared index rasters; redistribution terms not established |
| `inputs/iso_codes.csv` | country code to ISO3 codebook | the country codebook of the global product | derived table; redistribution terms not established |
| `results/table1_country.parquet` | 10858 rows | the archived per-country Table 1 (2 mask versions x 7 scenarios x 4 technologies x countries) | research output |
| `results/table1_global.csv` | 56 rows | the archived global Table 1 | research output |
| `results/country_results.csv` | 4656 rows | the archived per-country relocation results (SFC, IA, CL) for six variants and six radii | research output |
| `results/relocation_elasticity.csv` | 3,972 rows | the archived demand-weighted pooled relocation rates | research output |

No raw raster, no vector geometry, no facility-level record and no credential
is included.

## Provenance

The tables are byte-identical copies of the frozen project outputs; the
verification record in `docs/VERIFICATION.md` lists their hashes and the
checks that were run against them.

## Rights

These are research outputs of the project. Their redistribution license has
not been independently established and must be confirmed before the package is
published. The upstream terms of the raw layers (Protected Planet / WDPA,
national protected-area layers, SoilGrids, ESA CCI Biomass, Global Solar
Atlas, Global Wind Atlas, NASADEM, AOH) govern the derived values.

## Small tables that are not shipped

The carbon index builder is not part of the public record. The prepared index
raster is therefore an external input; only its global quantile table is
included, because the quantile table is what defines the red lines.
