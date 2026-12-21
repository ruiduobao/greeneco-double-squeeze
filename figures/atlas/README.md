# Map-led figures

`make.py` is the figure entry point. It reads the root of `Zenodo/data` and writes PDF, SVG and PNG files to a separate folder. The canvas is 183 mm wide. Reference renders use Arial and STIX math text. PNG and vector exports use the script settings, including 600 dpi PNG files. Image pixels can vary between environments. The run uses local files only. Shared boundary simplification needs Shapely 2.1 or later with GEOS 3.12 or later. The reference renders used Shapely 2.1.1 and GEOS 3.13.1.

From the parent of the `GitHub` and `Zenodo` folders.

```bash
python -I -B -X utf8 GitHub/figures/atlas/make.py --data Zenodo/data --out figures --boundary DISPLAY_BOUNDARY.shp --statistical-geometry STATISTICAL_GEOMETRY.shp
python -I -B -X utf8 GitHub/figures/atlas/make.py --data Zenodo/data --out figures --private PATH_TO_LOCAL_REPRODUCTION_ROOT --boundary DISPLAY_BOUNDARY.shp --statistical-geometry STATISTICAL_GEOMETRY.shp
```

`--boundary` is the authorised display shapefile. `--statistical-geometry` is the cache used only for the three statistical masks `TWN`, `HKG` and `MAC`. The same paths can be selected with `GREEN_ECO_DISPLAY_BOUNDARY` and `GREEN_ECO_STATISTICAL_GEOMETRY`. If those arguments are omitted inside the project tree, the display file resolves to `本地复现/复用补图/FigS13/inputs/basemap/display_boundary.shp` next to the `Zenodo` directory, and the statistical cache defaults to `ne_10m_admin_0_countries.shp` beside that display file. A standalone unpack has neither file. Drawing then stops. No GeoJSON and no other outline is substituted. `cartography.py` checks the file hashes and does not draw the three masks as administrative outlines.

`--private` is optional. Pass the local reproduction root, not an archive directory. The plotting code names the required local inputs. Those files, and both boundary layers, remain outside the packages. Without `--private`, the default run writes 10 complete figures and 2 partial figures. With it, the default run writes all 13 complete figures. Supplementary Fig. 2 is refused when `--private` is absent.

| Run | Output stems |
|---|---|
| Packaged data plus the external display and mask layers | `Fig1`, `Fig2`, `Fig3`, `Fig4_panels_abc`, `FigS1`, `FigS3`, `FigS4`, `FigS5`, `FigS6`, `FigS7_panels_ab`, `FigS8`, `FigS9` |
| Local reproduction root | `Fig1`, `Fig2`, `Fig3`, `Fig4`, `FigS1`, `FigS2`, `FigS3`, `FigS4`, `FigS5`, `FigS6`, `FigS7`, `FigS8`, `FigS9` |

`--fig` selects figure IDs such as `1`, `4`, `S2` and `S9`. The standard reproduction does not pass `--qa`. For an optional layout audit, pass `--qa` with a directory and set `NATURE_FIGURE_SCRIPTS` to a trusted local installation containing `audit_panel_alignment.py`. That audit is separate from the numerical checks.

## Ten revision tables

These are the numerical exports already stored in `Zenodo/data/revision`. `derive.py` recreates all ten in a new directory and compares them with the deposited tables. `verify_panels.py` repeats the checks from the public country and replicate tables. It does not import the figure modules. `GitHub/reproduce.py` runs both and compares the recreated tables again.

```bash
python -I -B -X utf8 GitHub/figures/atlas/derive.py --data Zenodo/data --out panel_exports
python -I -B -X utf8 GitHub/figures/atlas/verify_panels.py --data Zenodo/data --derived panel_exports --out panels.json
```

The runner comparison uses relative tolerance `1e-9` and absolute tolerance `1e-10`. `verify_panels.py` keeps absolute tolerance `4e-8` and relative tolerance `3e-9`. The ten names are `fig1_display_data.csv`, six `Fig2` tables, and `fig3_mechanism_50km.csv`, `fig3_country_groups_50km.csv` and `fig3_global_shares_50km.csv`. Their definitions remain in `Zenodo/data/revision/README.md`.

## Atlas summary tables

`map_data.py` recreates the derived public map tables. The caller must pass a new empty directory:

```bash
python -I -B -X utf8 GitHub/figures/atlas/map_data.py --data Zenodo/data --out atlas_tables
```

`GitHub/reproduce.py` creates that empty directory, runs the command, and compares every `Zenodo/data/atlas/*.csv` except `S7_map.csv`. `S7_map.csv` is the organised country summary used as a base table. Its fields are `iso3_join`, `fac_all`, `sfc` and `map_category`. It is not a recompute target. The same `1e-9` and `1e-10` tolerances are used. A subdirectory or a non-CSV output is rejected, and CSV names must match the deposited derived tables exactly. This step does not add data beyond those summary tables.

## Public inputs and excluded layers

Country outlines are not in either archive. `Zenodo/data/revision/boundary_source.txt` records the external display boundary, the separate statistical geometry, and the refusal to substitute another outline. The former file `ne_10m_admin_0_countries_simplified.geojson` is not part of v3.3. Figs. 1 to 3 and the public Fig. 4 panels use the archived revision, core and case summary tables together with the external boundary. Complete Fig. 4, Supplementary Fig. 2 and complete Supplementary Fig. 7 require the local reproduction root. Facility identifiers, coordinates, assignments, fine-resolution candidate maps, and every geometric derivative remain outside both archives.
