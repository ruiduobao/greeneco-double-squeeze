#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Rebuild the public Source Data workbook from the published CSV tables.

Read the CSVs from the companion Zenodo/data/tables folder, or use
--tables-dir to point to a different copy. Numeric measurements are written
as Excel numbers. For full floating-point precision use the original CSVs.

Usage
-----
    python build_source_data.py                        # rebuild Source_Data.xlsx here
    python build_source_data.py --tables-dir DIR --out FILE

Run with ``python -I`` so that no local module shadows a standard library
module.
"""
from __future__ import annotations

import argparse
import re
import math
import csv
import os
import sys
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except AttributeError:  # pragma: no cover
    pass

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_v] = "1"

try:
    from openpyxl import Workbook
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
except ImportError:  # pragma: no cover
    sys.stderr.write("openpyxl is required: pip install openpyxl\n")
    raise

# ---------------------------------------------------------------------------
# Table order: (sheet name, csv file, sheet purpose)
# ---------------------------------------------------------------------------
TABLES = [
    ("README",                    None,                                    "Read me"),
    ("Fig1_paired_country_50km",  "fig1_paired_country_50km.csv",           "Fig 1"),
    ("Fig1_cohort63_country_50km", "fig1_cohort63_country_50km.csv",        "Fig 1"),
    ("Fig1_summary_statistics",   "fig1_cohort_summary_statistics.csv",    "Fig 1"),
    ("Fig1_correlations_long",    "fig1_correlations_long.csv",             "Fig 1"),
    ("Fig1_correlations_wide",    "fig1_correlations_wide.csv",             "Fig 1"),
    ("Fig1_leverage_diagnostics", "fig1_leverage_diagnostics.csv",         "Fig 1"),
    ("Fig1_coverage_exclusions",  "fig1_coverage_exclusions.csv",           "Fig 1"),
    ("Fig1_decomposition",        "fig1_decomposition_summary.csv",         "Fig 1"),
    ("Fig1_plot_data",            "fig1_plot_data.csv",                     "Fig 1"),
    ("Fig2_sfc_curves_global_s2", "fig2_sfc_curves_global_s2.csv",         "Fig 2"),
    ("Fig2_technology_stratified", "fig2_technology_stratified.csv",       "Fig 2"),
    ("Fig2_null_model_means",     "fig2_null_model_country_means.csv",     "Fig 2"),
    ("Fig3_decomposition_radii",  "fig3_fixed_queue_decomposition_six_radii.csv", "Fig 3"),
    ("Fig3_country_fixed_queue",  "fig3_country_fixed_queue_six_radii.csv", "Fig 3"),
    ("Fig4_country_case_studies", "fig4_country_case_studies.csv",         "Fig 4"),
    ("Fig4_map_window_rules",     "fig4_map_window_two_rules.csv",         "Fig 4"),
    ("SuppFigS8_pv_window_rules", "s8_pv_window_two_rules.csv",             "Fig S8"),
    ("SuppFigS8_pv_window_runs",  "s8_pv_window_flow_runs.csv",            "Fig S8"),
    ("SI_D01_selectivity_null",   "si_d01_selectivity_null.csv",           "SI"),
    ("SI_D02_selectivity_tests",  "si_d02_selectivity_tests.csv",          "SI"),
    ("SI_D03_scenarios_baseline", "si_d03_static_scenarios_baseline.csv",  "SI"),
    ("SI_D04_table1_global",      "si_d04_table1_global.csv",              "SI"),
    ("SI_D06_pooled_results",     "si_d06_pooled_results.csv",             "SI"),
    ("SI_D07_potential_weighted", "si_d07_potential_weighted_global.csv",  "SI"),
    ("SI_D09_tech_stratified",    "si_d09_tech_stratified_global.csv",     "SI"),
    ("SI_D10_country_results",    "si_d10_country_results.csv",            "SI"),
    ("SI_D12_move_distance",      "si_d12_move_distance_summary.csv",      "SI"),
    ("SI_D14_null_scale_reversal", "si_d14_null_scale_reversal_summary.csv", "SI"),
    ("SI_D15_null_tests_50km",    "si_d15_null_tests_50km.csv",            "SI"),
    ("SI_D18_move_distance_bins", "si_d18_move_distance_bins.csv",        "SI"),
    ("SI_D20_energy_threshold",   "si_d20_energy_threshold_sensitivity.csv", "SI"),
    ("SI_D38_pa_mask_endpoints",  "si_d38_pa_mask_endpoints.csv",          "SI"),
    ("SI_D39_block_null_model",   "si_d39_block_null_model.csv",           "SI"),
    ("SI_D40_leave_one_unit_out", "si_d40_leave_one_unit_out.csv",         "SI"),
    ("Data_dictionary",           "data_dictionary.csv",                   "SI"),
]

HEADER_FILL = PatternFill("solid", fgColor="DDEBF7")
HEADER_FONT = Font(bold=True)

README_TEXT = [
    ("Item", "Content"),
    ("Title", "National wind and solar potential and local alternative sites under tighter ecological protection"),
    ("Study", "生态保护收紧后，全国风光发电潜力降幅难以反映局地替代选址损失"),
    ("Authors", "Cheng Rui, Chiwei Xiao & Yunfeng Hu"),
    ("Scope", "Country, technology, radius and window summaries. No individual facility locations or assignments are distributed."),
    ("Layout", "34 data sheets plus this guide and the Data_dictionary sheet. D codes refer to archived source tables. The CSVs retain full numerical precision."),
    ("Units", "Energy units are specified by column. Rates are fractions unless labelled in percent. Changes marked pp are percentage points. Empty values may be undefined or inapplicable."),
    ("Demand", "One unit per turbine. PV demand is footprint area in hectares rounded to the nearest integer, with a minimum of one. One cell has unit capacity in the main analysis. Its area varies with latitude."),
    ("Scenarios", "S1 is the technical baseline. S2 excludes core protected areas and cells above either P80 cutoff. S3 uses both P67 cutoffs and excludes all protected areas with a ten-cell buffer."),
    ("Flow variants", "S2_new and S3_new use each scenario's own facilities and candidates. FIX_S3 retains the S2 facilities and changes candidate eligibility to S3. FIX_S2 is its baseline. The old variants use the earlier protection mask."),
    ("Decomposition", "1 - SFC = (1 - IA) + CL. IA is independent reachability. SFC is the jointly matched fraction. CL is the additional loss due to competition for shared capacity."),
    ("Geography", "119 countries and territories contribute to the global S2 demand. 117 have paired potential estimates. 63 have at least 50 demand units."),
    ("Rebuild", "python build_source_data.py --tables-dir <dir> --out Source_Data.xlsx"),
    ("Verification", "python verify_source_data.py --tables-dir <dir>"),
]


def read_table(path: Path):
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.reader(fh)
        rows = list(reader)
    if not rows:
        return [], []
    return rows[0], rows[1:]


def excel_value(name, value):
    if not value:
        return None
    if name in {"iso3", "cohort", "scenario", "variant", "window_id", "bin_label"}:
        return value
    if value in {"True", "False"}:
        return value == "True"
    if re.fullmatch(r"[+-]?\d+", value):
        return int(value)
    try:
        number = float(value)
        if math.isfinite(number):
            return number
    except ValueError:
        pass
    return value


def autosize(ws, header, rows, cap=52):
    widths = []
    sample = rows[:400]
    for i, h in enumerate(header):
        w = len(str(h))
        for r in sample:
            if i < len(r) and r[i] != "":
                w = max(w, len(str(r[i])))
        widths.append(min(w + 2, cap))
    for i, w in enumerate(widths, start=1):
        ws.column_dimensions[get_column_letter(i)].width = w


def main(argv=None):
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables-dir", default=str(here.parent.parent / "Zenodo" / "data" / "tables"),
                    help="directory holding the published CSV tables")
    ap.add_argument("--out", default=str(here.parent.parent / "Zenodo" / "Source_Data.xlsx"),
                    help="workbook to write")
    args = ap.parse_args(argv)

    tdir = Path(args.tables_dir).resolve()
    if not tdir.is_dir():
        sys.stderr.write(f"tables directory not found: {tdir}\n")
        return 2
    out = Path(args.out).resolve()
    out.parent.mkdir(parents=True, exist_ok=True)

    wb = Workbook()
    wb.remove(wb.active)

    missing = []
    for sheet, fname, purpose in TABLES:
        ws = wb.create_sheet(sheet[:31])
        if fname is None:
            for r in README_TEXT:
                ws.append(list(r))
            for c in ws[1]:
                c.font = HEADER_FONT
                c.fill = HEADER_FILL
            ws.column_dimensions["A"].width = 22
            ws.column_dimensions["B"].width = 110
            for row in ws.iter_rows(min_row=2, max_col=1):
                for c in row:
                    c.alignment = Alignment(vertical="top")
            for row in ws.iter_rows(min_row=2, max_col=2):
                for c in row:
                    c.alignment = Alignment(wrap_text=True, vertical="top")
            for i in range(2, ws.max_row + 1):
                ws.row_dimensions[i].height = 46
            ws.freeze_panes = "A2"
            continue

        fpath = tdir / fname
        if not fpath.is_file():
            missing.append(fname)
            ws.append(["MISSING", fname])
            continue
        header, rows = read_table(fpath)
        ws.append(header)
        for r in rows:
            ws.append([excel_value(key, val) for key, val in zip(header, r, strict=True)])
        for c in ws[1]:
            c.font = HEADER_FONT
            c.fill = HEADER_FILL
            c.alignment = Alignment(wrap_text=True, vertical="top")
        autosize(ws, header, rows)
        if sheet == "Data_dictionary":
            for key, width in {"B": 46, "C": 45, "D": 84, "G": 38, "H": 55}.items():
                ws.column_dimensions[key].width = width
            for row in ws.iter_rows(min_row=2):
                for c in row:
                    c.alignment = Alignment(wrap_text=True, vertical="top")
                ws.row_dimensions[row[0].row].height = 61
        ws.row_dimensions[1].height = 34
        ws.freeze_panes = "A2"
        if header:
            ws.auto_filter.ref = (f"A1:{get_column_letter(len(header))}"
                                  f"{max(1, len(rows) + 1)}")

    wb.properties.title = README_TEXT[1][1]
    wb.properties.creator = "Cheng Rui, Chiwei Xiao & Yunfeng Hu"
    wb.save(out)

    print(f"wrote {out}")
    print(f"sheets: {len(wb.sheetnames)}")
    if missing:
        print("WARNING missing tables: " + ", ".join(missing))
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
