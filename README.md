# National wind and solar potential and local alternative sites under tighter ecological protection

**生态保护收紧后，全国风光发电潜力降幅难以反映局地替代选址损失**

Cheng Rui, Chiwei Xiao and Yunfeng Hu · manuscript third edition · data and analysis package v3.3, atlas scripts updated 21 December 2026

How closely do losses of national wind and solar generation potential track losses of feasible alternative sites near existing facilities? The study compares national potential under the S2 and S3 protection rules with joint matching for the same S2 facilities under both candidate rules. It then separates scarcity from competition for shared land. The unit of analysis for matching is demand. A matched fraction is a modelled capacity bound, with no requirement for facilities to move.

The atlas scripts and shared layout modules were revised on 21 December 2026 for the journal figure edition. The redraw changes panel layout, labelling and display scales only; the archived data, derived tables and numerical results are unchanged. The `figures/atlas` scripts here correspond to that revision and reproduce the public panels with the authorised display boundary. The complete 13-figure edition, side-by-side comparisons and local verification records are kept in the local figure package.

## Reproduce the aggregate results

Unpack the code and data archives into the same parent directory, retaining the folder names `GitHub` and `Zenodo`. With Python 3.12 and the listed dependencies installed, run from that parent directory. Use a new output directory on each run. The computation uses local files and makes no network requests.

```bash
python -m pip install -r GitHub/requirements.txt
python -I -B -X utf8 GitHub/reproduce.py --zenodo Zenodo --out results --boundary DISPLAY_BOUNDARY.shp --statistical-geometry STATISTICAL_GEOMETRY.shp
python -I -B -X utf8 GitHub/reproduce.py --zenodo Zenodo --out results-figures --figures-only --boundary DISPLAY_BOUNDARY.shp --statistical-geometry STATISTICAL_GEOMETRY.shp
python -I -B -X utf8 GitHub/reproduce.py --zenodo Zenodo --out results-tables --no-figures
```

`--figures-only` checks the two `SHA256SUMS` inventories and draws. It does not rerun the statistics, workbook, supplementary tables, core tests or derived-table checks. `--no-figures` keeps those scientific checks and skips drawing. Do not combine the two switches. Use a new empty output directory for each run. Arial and STIX math fonts were used in the reference renders. Image pixels can vary between environments. `requirements-tested.txt` records versions used for the aggregate checks. Preserve original line endings when unpacking or checking out the scripts.

Drawing reads an authorised display boundary and a separate statistical geometry cache. Pass them with `--boundary` and `--statistical-geometry`, or set `GREEN_ECO_DISPLAY_BOUNDARY` and `GREEN_ECO_STATISTICAL_GEOMETRY`. Inside this project tree, an omitted display path resolves beside `Zenodo` at `本地复现/复用补图/FigS13/inputs/basemap/display_boundary.shp`, and the statistical cache defaults to `ne_10m_admin_0_countries.shp` in that same folder. A standalone unpack does not contain that folder. Neither archive contains those shapefiles, their sidecars, or a GeoJSON derivative. If no authorised file is available, drawing stops. No other outline is substituted. The three masks `TWN`, `HKG` and `MAC` come only from the statistical cache and are not administrative outlines.

| Output | Evidence and implementation |
|---|---|
| `independent.json` | `check_evidence.py` calculates national contractions, changes in matching, net components, India's contribution and 50 km spatial benchmarks using country and replicate records. |
| `Source_Data.xlsx` | `tables/build_source_data.py` reads 34 CSVs and their dictionary. The runner compares every worksheet value against the distributed workbook. |
| `supplementary/TableS1.csv` to `TableS8.csv` | `tables/supplementary.py` rebuilds the eight supplementary tables, including correlations with average ranks for ties. The output is checked against the deposited tables. |
| `global_totals.json` and test logs | `analysis/` recomputes pooled results from aggregate reference data and checks matching on small graphs. |
| `figures/` | `figures/atlas/make.py` draws 10 complete figures and the partial files `Fig4_panels_abc` and `FigS7_panels_ab`. Passing `--private` with a local reproduction root draws all 13 complete figures instead. Each product is written as PDF, SVG and PNG. The draw fails closed without the external display boundary and statistical geometry. |
| `panel_exports/` and `panels.json` | `figures/atlas/derive.py` recreates the ten numerical tables in `Zenodo/data/revision` and the runner compares every value. `figures/atlas/verify_panels.py` checks country and window summaries, box plot populations, repeated random layouts, contribution shares and radius profiles. |
| `atlas_tables/` | `figures/atlas/map_data.py` recreates every CSV in `Zenodo/data/atlas` except the organised base table `S7_map.csv`. The runner compares those CSV values. No file other than these summary tables is accepted from that step. |
| `verification.json` | `mode` is `full`, `no-figures` or `figures-only`. `scientific_recompute` is false only for `figures-only`, whose `completed_steps` is `draw_figures`. A full run also records the scientific checks. Individual steps write logs. |

To draw the public figures, run `python -I -B -X utf8 GitHub/figures/atlas/make.py --data Zenodo/data --out figures --boundary DISPLAY_BOUNDARY.shp --statistical-geometry STATISTICAL_GEOMETRY.shp`. Add `--private PATH_TO_LOCAL_REPRODUCTION_ROOT` to draw all 13 figures. The plotting modules specify the expected local file names. Both archives exclude those facility records, candidate arrays, and every boundary geometry. Select products with `--fig`, for example `--fig 1 4 S9`. Supplementary Fig. 2 is refused when `--private` is absent. See [plotting details](figures/atlas/README.md). The ten revision tables and the atlas summaries are in the companion archive. Individual facility records and complete facility-map layers remain excluded.

## Interpretation and scope

The global fixed-cohort comparison covers 119 countries and territories and 213,874 demand units. The national correlation uses the 117 countries and territories with potential data, covering 213,844 demand units. A further comparison covers the 63 countries and territories with at least 50 demand units each. `S3_new` redefines the conflict cohort. Use `FIX_S3` for the main within-cohort comparison with `S2_new`. At 50 km, the net increase in competition accounts for 43,963 of 81,831 additional unmatched units. India's increase is 36,793 of those 43,963 units. These fractions use different denominators. A decrease in competition at a small radius is possible when previously shared candidates become unavailable.

The full global raster calculation and the per-facility assignments require external inputs and earlier preparation steps. `analysis/docs/DATA_INPUTS.md` and `analysis/docs/METHODS.md` give the data contracts, screening rules and limitations. `analysis/scripts/PUBLISHED_SOURCES.json` tracks the 32 adapted production scripts. The archived carbon index and the Chinese protected-area zoning layer dated 24 December 2020 are external inputs. Reconstructing them from current downloads would require the original carbon calibration and the processing history of the zoning layer. The archived solar and wind counts match the Global Renewables Watch v1.0 GeoPackages.

## Citation and rights

Cite the authors, manuscript title and version given above when referring to this candidate. The source datasets and background publications are identified in `Zenodo/data/evidence/external_sources.csv`. The authors have not selected release licences or assigned a repository DOI. No permission to redistribute third-party inputs is implied.

## Manuscript notation

The joint matching rate (JMR) is recorded as `sfc` or `SFC` in the archived tables and source code. Independent access (IA) is the demand share accessible when facilities are assessed separately. Competition loss (CL) equals IA minus JMR. Archived field names containing `crowding` refer to this same competition component. `S2_new` uses core protection, `FIX_S3` applies extended protection to candidate sites for the fixed S2 cohort, and `S3_new` identifies all facilities in conflict under extended protection. The national comparison uses each country or territory as one observation.
