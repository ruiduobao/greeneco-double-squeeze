# National wind and solar potential and local alternative sites

The analysis tests how closely the national decline in technical generation potential tracks the loss of jointly matchable demand near existing facilities under the same change in protection. It uses the same S2 facilities for both candidate rules. A separate S3 cohort measures a different quantity.

The reusable Python modules, tests and reference tables support checks without spatial inputs. The two script archives document the original analyses. Rebuilding their spatial products requires the input versions and preparation steps described in `docs/DATA_INPUTS.md` and `docs/METHODS.md`.

## Contents

```text
config/          model parameters and example paths
src/greeneco/    grid, energy, ecology, matching, capacity and summary functions
scripts/         three runnable examples plus the archived spatial analyses
tools/           helpers for preparing source copies and a file inventory
tests/           model and consistency tests
data/reference/  aggregate reference tables and their provenance
docs/            methods, external inputs and verification
```

## Install

Python 3.12 is the reference interpreter.

```bash
conda env create -f environment.yml
conda activate greeneco-repro
pip install -e .
```

or, with an existing environment:

```bash
pip install -r requirements.txt
pip install -e .
```

## Run the checks

Everything below runs on a laptop in seconds and needs no external data.

```bash
python -m pytest tests -q                 # 79 tests, no network, no raster
python -I scripts/example_minimal_flow.py  # the flow model on a tiny graph
python -I scripts/recompute_global_summary.py --out out/summary.json
python -I scripts/check_environment.py
```

The aggregate script rebuilds national and global results from the included reference tables. It checks the three global potentials and the identity IA = SFC + CL on 4,656 country, radius and rule records. The small example checks the joint assignment against exhaustive search. The parent README gives the command for reproducing the aggregate tables and figures supported by the distributed data.

## Spatial calculations

`GREENECO_PATHS` names a JSON file containing local input paths. Start from `config/paths.example.json`. Its placeholder paths are relative to the configuration file. Use an isolated workspace for any spatial stage, as archive scripts can create and replace intermediate products. The files in `scripts/stage1_frozen` and `scripts/restructure_experiments` document the production algorithms. Their deployment depends on local data layout and geospatial libraries. The aggregate check does not execute them. Only the maximum match count is certified over the complete feasible graph. Distance is optimised over the retained edges.

The packaged source copies omit original local path prefixes. The internal utility `tools/build_publishable_sources.py` requires the original source tree and a private JSON mapping of absolute path prefixes to logical input keys. Neither is needed for the tests or statistical reproduction. The source inventory contains hashes rather than the private paths.

The analysis uses a prepared carbon-index raster and the Chinese protected-area zoning layer dated 24 December 2020. The carbon scales were estimated and checked on separate rows in a German sample. Exact reconstruction from raw inputs requires the original index calibration and the processing history of the zoning layer. Before screening, the facility inventory has the same feature counts as the Global Renewables Watch v1.0 GeoPackages for 2024 Q2.

## Reuse

See `LICENSE-NOTICE.txt` and `data/reference/README.md`. These materials do not grant a licence to any third-party data. The contributors have not yet selected release terms for the code or tables.
