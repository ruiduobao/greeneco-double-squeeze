# Verification record

The original local audit includes checks on the prepared input layers. Independent aggregate checks are available with the distributed tables and scripts.

## 1. Core conventions

The internal formula audit passed 27 checks.

| check | result |
|---|---|
| PV_K equals 365 x 5 / 1000 and the capacity-density restatement | pass |
| WIND_K equals 8760 x 1.5 / 1000 and the capacity-density restatement | pass |
| the implied mean resource from the published table exceeds the thresholds | pass |
| the two frozen area implementations agree | pass, relative difference 0 |
| the cell area equals the exact geodesic area of the cell (pyproj) | pass, max rel. error 1.0e-10 |
| cell area is maximal near the equator, with an equivalent square side of 110.07 m | pass |
| a spherical R = 6371.0088 km formula would differ by up to 0.85 % | documented |
| the grid total area is within 0.1 % of a spherical reference | pass, 6.0e-4 |
| the grid is centre registered, 1/1008 degree, 80N to 60S | pass |
| the product manifest transform matches the analytic grid | pass, offset 2e-10 deg (2e-5 m) |
| the bucket function equals the threshold count, exact boundaries | pass |
| bucket >= 3 is equivalent to "above P80", bucket >= 1 to "above P67" | pass |
| the S3 red line is a superset of the S2 red line | pass |
| that nesting requires core PA to be inside the buffered all-PA layer | pass |
| the protected-area pixel counts are nested (core < all < allbuf) | pass |
| the PA endpoint table agrees with Supplementary Table 1 | pass, 7 of 7 |

## 2. Test suite

```bash
cd GitHub/analysis
python -m pytest tests -q
```

**79 passed, 0 failed** (no network, no raster, a few seconds).

The suite covers the WGS84 area against `pyproj`, the energy constants and
their dimensional statement, the ecological buckets and the protection rules,
the certified flow against a brute-force enumeration, the compressed capacity
model against an independent Dinic implementation, the public aggregate
recomputation, the path configuration, and the path-substitution tool.

## 3. Reproducible summary from published data

```bash
python -I scripts/recompute_global_summary.py --out out/global_summary.json
```

* the global Table 1 is rebuilt from the published per-country table with a
  maximum relative difference of 2.2e-16 on all six aggregated columns
  (56 rows);
* S1 = 379.358192 PWh/yr, S2 = 304.217577 PWh/yr (-19.81 %), S3 = 242.128909
  PWh/yr (-36.17 %);
* the identity `1 - SFC = (1 - IA) + CL` holds on all 4656 published rows with
  a maximum residual of 2.2e-16;
* the demand-weighted pooled rates recomputed from the per-country table
  reproduce the published elasticity rows.

## 4. Minimal flow model

```bash
python -I scripts/example_minimal_flow.py
```

On a five unit instance the certified min-cost max-flow returns 4 units, equal
to the brute-force maximum; the independent availability is 5 units, so the
entire 20 % loss is spatial crowding with no physical shortage; the
decomposition residual is 0. The compressed capacity model reproduces the same
rates and agrees with the independent Dinic implementation.

## 5. Source provenance

`scripts/PUBLISHED_SOURCES.json` pairs 32 archived Python files with their adapted copies. The record lists SHA256 digests of both, including scripts for the country pilot checks. All copies were compiled. Source paths in the original files are replaced with logical keys. Recreating the adapted copies requires the local archive and private prefix mapping.

## 6. Scope

These checks cover scientific conventions, aggregate tables and examples on small graphs. Global raster processing was not repeated. The carbon-index builder is unavailable. The prepared layer is an external input. A German sample was checked against the equation reported in the Supplementary Methods. This check cannot establish how the scaling constants were selected or how values above the two scales were handled.
