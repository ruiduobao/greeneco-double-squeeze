# Source Data workbook

From the folder containing both `GitHub` and `Zenodo`, run the following commands with Python 3.12 and openpyxl installed.

```bash
python -I GitHub/tables/verify_source_data.py --tables-dir Zenodo/data/tables
python -I GitHub/tables/build_source_data.py --tables-dir Zenodo/data/tables --out output/Source_Data.xlsx
```

The verifier reads CSVs. It tests country pairing, fixed facility and demand counts, global and national decompositions, the three case studies, the six solar windows, solver diagnostics and the consistency of selected tables. It also checks for individual facility identifiers, coordinates and local paths. It exits with a nonzero status on failure. The companion `check_evidence.py` at the code root independently aggregates country data and randomisation records. Full spatial inputs are needed to solve the original matching problem.

The workbook contains 34 data sheets, a guide and a variable dictionary. Each data sheet has an autofilter and frozen headers. Empty cells are missing or inapplicable. Use the CSVs for calculations requiring the full recorded precision. The dictionary records units for each field, including percentage points, percentages, fractions and model-specific flow units. Tables T01 and T02 have the same denominator for `demand_weight_share_pct`. T06 also provides weights within each cohort. The supplementary table numbers in the article are separate from the internal D numbers, which identify data sources.
