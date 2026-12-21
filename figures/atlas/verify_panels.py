#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Independent numerical verification for GreenEco Figures 1–4.

Portable public-data command:
    python -I -B -X utf8 verify_panels.py --data <Zenodo/data> \
        --derived <directory-containing-the-10-exported-CSVs> --out <report.json>

Uses only the Python standard library. It reads public tables and D10/D13
country-level records, recomputes statistics directly, and never imports figure
renderers or their derive functions. No coordinates or pixel locations are
written to the report.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Iterable

RADII = (1, 5, 10, 20, 50, 100)
COUNTRIES = ("BRA", "ESP", "JPN")
FLOAT_ABS_TOL = 4e-8
FLOAT_REL_TOL = 3e-9


class Verifier:
    def __init__(self) -> None:
        self.failures: list[dict[str, Any]] = []
        self.groups: dict[str, dict[str, Any]] = {}

    def group(self, name: str, **details: Any) -> None:
        prior = self.groups.get(name, {})
        status = "FAIL" if prior.get("status") == "FAIL" else "PASS"
        self.groups[name] = {**prior, **details, "status": status}

    def fail(self, group: str, check: str, detail: str) -> None:
        self.failures.append({"group": group, "check": check, "detail": detail})
        self.groups.setdefault(group, {"status": "PASS"})["status"] = "FAIL"

    def require(self, condition: bool, group: str, check: str, detail: str) -> None:
        if not condition:
            self.fail(group, check, detail)

    def close(self, actual: Any, expected: Any, group: str, check: str,
              row: str = "", atol: float = FLOAT_ABS_TOL) -> None:
        try:
            a, e = float(actual), float(expected)
            ok = ((math.isnan(a) and math.isnan(e)) or
                  (math.isfinite(a) and math.isfinite(e) and abs(a - e) <= max(atol, FLOAT_REL_TOL * abs(e))))
        except (TypeError, ValueError):
            ok = False
            a, e = actual, expected
        if not ok:
            where = f" [{row}]" if row else ""
            self.fail(group, check, f"{check}{where}: observed {a!r}, independently computed {e!r}")

    def equal(self, actual: Any, expected: Any, group: str, check: str,
              row: str = "") -> None:
        if str(actual) != str(expected):
            where = f" [{row}]" if row else ""
            self.fail(group, check, f"{check}{where}: observed {actual!r}, independently computed {expected!r}")


def read_csv(path: Path, omit_fields: set[str] | None = None) -> tuple[list[str], list[dict[str, str]]]:
    if not path.is_file():
        raise FileNotFoundError(f"Required public/derived CSV missing: {path.name}")
    omit = omit_fields or set()
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle)
        try:
            header = next(reader)
        except StopIteration:
            raise ValueError(f"CSV has no header: {path.name}")
        kept = [(index, field) for index, field in enumerate(header) if field not in omit]
        fields = [field for _, field in kept]
        rows = [{field: raw[index] for index, field in kept} for raw in reader]
        return fields, rows


def number(row: dict[str, str], key: str) -> float:
    value = row.get(key, "")
    if value is None or value.strip() == "":
        return math.nan
    return float(value)


def integer(row: dict[str, str], key: str) -> int:
    value = number(row, key)
    if not math.isfinite(value) or not value.is_integer():
        raise ValueError(f"Expected integer in field {key}: {row.get(key)!r}")
    return int(value)


def boolean(value: Any) -> bool:
    if isinstance(value, bool):
        return value
    text = str(value).strip().lower()
    if text in ("true", "1", "yes"):
        return True
    if text in ("false", "0", "no"):
        return False
    raise ValueError(f"Cannot parse boolean value {value!r}")


def by_key(rows: Iterable[dict[str, str]], keys: tuple[str, ...]) -> dict[tuple[str, ...], dict[str, str]]:
    result: dict[tuple[str, ...], dict[str, str]] = {}
    for row in rows:
        key = tuple(str(row[k]) for k in keys)
        if key in result:
            raise ValueError(f"Duplicate row key {keys}={key}")
        result[key] = row
    return result


def percentile_linear(values: list[float], p: float) -> float:
    """NumPy-compatible linear percentile (the default used by matplotlib boxplots)."""
    if not values:
        return math.nan
    ordered = sorted(values)
    h = (len(ordered) - 1) * p
    lo = int(math.floor(h))
    hi = int(math.ceil(h))
    return ordered[lo] + (h - lo) * (ordered[hi] - ordered[lo])


def share(numerator: float, denominator: float) -> float:
    return numerator / denominator if denominator else math.nan


def read_public_inputs(data: Path) -> dict[str, list[dict[str, str]]]:
    specs = {
        "paired117": "tables/fig1_paired_country_50km.csv",
        "fig1_archive": "core/fig1_country_pairing_scatter.csv",
        "cohort_stats": "tables/fig1_cohort_summary_statistics.csv",
        "data_dictionary": "tables/data_dictionary.csv",
        "d10": "tables/si_d10_country_results.csv",
        "d13": "evidence/D13_null_results.csv",
        "fig3_country": "tables/fig3_country_fixed_queue_six_radii.csv",
        "fig3_global": "core/fig3_radius_decomposition.csv",
        "fig3_global_table": "tables/fig3_fixed_queue_decomposition_six_radii.csv",
        "fig4_country": "tables/fig4_country_case_studies.csv",
        "fig4_window": "tables/fig4_map_window_two_rules.csv",
        "fig4_country_summary": "cases/cases_country_summary.csv",
        "fig4_window_summary": "cases/cases_map_window_summary.csv",
    }
    result: dict[str, list[dict[str, str]]] = {}
    for key, relative in specs.items():
        omitted = {"window_lat0_deg", "window_lon0_deg"} if key == "fig4_window_summary" else set()
        _, result[key] = read_csv(data / relative, omit_fields=omitted)
    return result


def verify_fig1(v: Verifier, data: dict[str, list[dict[str, str]]], derived: Path) -> None:
    name = "Fig1"
    fields, display = read_csv(derived / "fig1_display_data.csv")
    paired = data["paired117"]
    archive = data["fig1_archive"]
    d10 = data["d10"]
    d13 = data["d13"]
    required_source_fields = [
        "iso3", "in_paired_cohort_117", "in_demand_cohort_63", "s2_potential_twh_per_yr",
        "s3_potential_twh_per_yr", "potential_contraction_pct", "s2_sfc_50km", "s2_ia_50km",
        "s2_cl_50km", "fix_s3_sfc_50km", "fix_s3_ia_50km", "fix_s3_cl_50km", "sfc_decline_pp",
        "delta_scarcity_pp", "delta_crowding_pp", "decomposition_error_pp", "scarcity_share_pct",
        "crowding_share_pct", "dominant_mechanism", "s2_demand_units_100m", "s2_demand_facilities",
        "demand_weight_share_pct", "zero_decline",
    ]
    extra_fields = ["map_state", "map_join_key", "s2_new_sfc_50km_pct", "fix_s3_sfc_50km_pct"]
    v.group(name, derived_rows=len(display), derived_columns=len(fields),
            target="117 paired countries, two plotted variables", variable_fields=["potential_contraction_pct", "sfc_decline_pp"])
    v.require(fields == required_source_fields + extra_fields, name, "column_schema",
              "fig1_display_data.csv must contain the 23 source fields followed by its four display fields in order")
    v.require(len(display) == 117 and len({r["iso3"] for r in display}) == 117, name,
              "117_country_sample", f"Expected 117 unique display rows, found {len(display)} rows")
    pair_map = by_key(paired, ("iso3",))
    disp_map = by_key(display, ("iso3",))
    v.require(len(pair_map) == 117, name, "public_117_cohort", f"Public paired table has {len(pair_map)} rows")
    # Compare every source field in the display export against the public paired-country table.
    field_map = {f: f for f in required_source_fields}
    for iso, out in disp_map.items():
        src = pair_map.get(iso)
        if src is None:
            v.fail(name, "paired_source_join", f"Display country {iso[0]} is absent from the public paired table")
            continue
        for dest, source in field_map.items():
            if dest in ("iso3", "dominant_mechanism"):
                v.equal(out[dest], src[source], name, f"source_field:{dest}", iso[0])
            elif dest in ("in_paired_cohort_117", "in_demand_cohort_63", "zero_decline"):
                v.equal(boolean(out[dest]), boolean(src[source]), name, f"source_field:{dest}", iso[0])
            else:
                v.close(number(out, dest), number(src, source), name, f"source_field:{dest}", iso[0])
        s2 = number(out, "s2_potential_twh_per_yr")
        s3 = number(out, "s3_potential_twh_per_yr")
        v.close(number(out, "potential_contraction_pct"), (1 - s3 / s2) * 100,
                name, "potential_contraction_identity", iso[0])
        v.close(number(out, "sfc_decline_pp"),
                (number(out, "s2_sfc_50km") - number(out, "fix_s3_sfc_50km")) * 100,
                name, "sfc_decline_identity", iso[0])
        v.close(number(out, "s2_new_sfc_50km_pct"), number(out, "s2_sfc_50km") * 100,
                name, "display_s2_sfc_pct", iso[0])
        v.close(number(out, "fix_s3_sfc_50km_pct"), number(out, "fix_s3_sfc_50km") * 100,
                name, "display_fix_s3_sfc_pct", iso[0])
        v.equal(out["map_join_key"], "XKX" if iso[0] == "KOS" else iso[0],
                name, "map_join_key", iso[0])
        v.equal(out["map_state"], "zero_sfc_decline" if boolean(out["zero_decline"]) else "positive_sfc_decline",
                name, "map_state", iso[0])
    # Cross-check both plotted variables against the separately archived pairing table.
    archive_map = by_key(archive, ("iso3",))
    plotted = ("potential_contraction_pct", "sfc_decline_pp")
    archive_rows = 0
    for iso, out in disp_map.items():
        src = archive_map.get(iso)
        if src is None:
            v.fail(name, "archive_pairing_join", f"{iso[0]} missing from archived country pairing")
            continue
        archive_rows += 1
        for col in plotted:
            v.close(number(out, col), number(src, col), name, f"archive_two_variable:{col}", iso[0])
    # D10 independently validates the S2 and fixed-queue 50 km matching coordinates.
    d10_map = {(r["iso3"], r["variant"], int(float(r["radius_km"]))): r for r in d10
               if int(float(r["radius_km"])) == 50 and r["variant"] in ("S2_new", "FIX_S3")}
    d10_rows = 0
    for iso, out in disp_map.items():
        for variant, cols in (("S2_new", ("sfc", "ia", "cl")), ("FIX_S3", ("sfc", "ia", "cl"))):
            raw = d10_map.get((iso[0], variant, 50))
            if raw is None:
                v.fail(name, "D10_50km_join", f"Missing D10 {variant} 50 km row for {iso[0]}")
                continue
            d10_rows += 1
            prefix = "s2" if variant == "S2_new" else "fix_s3"
            for metric in cols:
                v.close(number(out, f"{prefix}_{metric}_50km"), number(raw, metric), name,
                        f"D10_{variant}_{metric}", iso[0])
            if variant == "S2_new":
                v.equal(integer(out, "s2_demand_units_100m"), integer(raw, "units"), name, "D10_demand_units", iso[0])
                v.equal(integer(out, "s2_demand_facilities"), integer(raw, "facilities"), name, "D10_facilities", iso[0])
    # D13's observed 50 km subset independently checks the 63-country overlap (N1/N2 repetitions are not used here).
    d13_real = {(r["iso3"], int(float(r["radius_km"]))): r for r in d13
                if r["variant"] == "S2_new" and r["model"] == "real" and int(float(r["radius_km"])) == 50}
    d13_rows = 0
    for iso, out in disp_map.items():
        if not boolean(out["in_demand_cohort_63"]):
            continue
        raw = d13_real.get((iso[0], 50))
        if raw is None:
            v.fail(name, "D13_real_join", f"Missing D13 observed 50 km row for {iso[0]}")
            continue
        d13_rows += 1
        for metric in ("sfc", "ia"):
            v.close(number(out, f"s2_{metric}_50km"), number(raw, metric), name, f"D13_real_{metric}", iso[0])
    zero_n = sum(boolean(r["zero_decline"]) for r in display)
    v.require(sum(boolean(r["in_demand_cohort_63"]) for r in display) == 63, name,
              "63_country_overlap", "Display cohort must contain 63 rows in the D13 demand cohort")
    v.require(zero_n == 69, name, "zero_decline_count", f"Expected 69 zero declines, found {zero_n}")
    # Independent numeric summary of the two coordinates, including all zeros.
    x = [number(r, "potential_contraction_pct") for r in display]
    y = [number(r, "sfc_decline_pp") for r in display]
    v.group(name, derived_rows=len(display), derived_columns=len(fields), archive_rows_checked=archive_rows,
            D10_country_metric_rows_checked=d10_rows, D13_observed_rows_checked=d13_rows,
            zero_decline_countries=zero_n, plotted_variable_summary={
                "potential_contraction_pct": {"mean": statistics.mean(x), "min": min(x), "max": max(x)},
                "sfc_decline_pp": {"mean": statistics.mean(y), "min": min(y), "max": max(y)}})


def verify_fig2(v: Verifier, data: dict[str, list[dict[str, str]]], derived: Path) -> None:
    name = "Fig2"
    d10 = data["d10"]
    d13 = data["d13"]
    # Independent D10 index; only the published S2 conflict queue is used.
    s2 = {(r["iso3"], int(float(r["radius_km"]))): r for r in d10 if r["variant"] == "S2_new"}
    d10_s2 = [r for r in d10 if r["variant"] == "S2_new"]
    global_fields, global_rows = read_csv(derived / "Fig2_global_S2_curve_data.csv")
    country_fields, country_rows = read_csv(derived / "Fig2_country_boxplot_data.csv")
    box_fields, box_rows = read_csv(derived / "Fig2_country_boxplot_summary.csv")
    sel_fields, selection_rows = read_csv(derived / "Fig2_top10_country_selection.csv")
    rep_fields, replicate_rows = read_csv(derived / "Fig2_top10_country_null_replicates_50km.csv")
    stat_fields, null_summary_rows = read_csv(derived / "Fig2_top10_country_null_summary_50km.csv")

    expected_schemas = {
        "global": ["scenario", "variant", "radius_km", "countries", "facilities", "demand_units_100m", "sfc", "ia", "cl", "joint_matching_gap_pp"],
        "country": ["iso3", "radius_km", "facilities", "units", "sfc", "ia", "cl", "unmatched_share_pct", "crowding_of_unmatched_pct", "ratio_defined"],
        "box": ["radius_km", "n_countries_defined", "n_zero_crowding", "q1_pct", "median_pct", "q3_pct", "min_pct", "max_pct"],
        "selection": ["iso3", "rank_by_S2_units"],
        "replicate": ["iso3", "rank_by_S2_units", "units", "model", "rep", "radius_km", "sfc", "ia", "cl"],
        "summary": ["iso3", "rank_by_S2_units", "units", "model", "n_replicates", "mean_cl_pct", "sample_sd_cl_pp", "lower_mean_minus_sd_pct", "upper_mean_plus_sd_pct"],
    }
    schemas = {"global": global_fields, "country": country_fields, "box": box_fields,
               "selection": sel_fields, "replicate": rep_fields, "summary": stat_fields}
    for key, expected in expected_schemas.items():
        v.require(schemas[key] == expected, name, f"{key}_schema", f"Unexpected {key} CSV schema/order")
    v.group(name, derived_files=6, file_rows={"global": len(global_rows), "country": len(country_rows),
            "box_summary": len(box_rows), "selection": len(selection_rows),
            "D13_replicates": len(replicate_rows), "null_summary": len(null_summary_rows)},
            radii=list(RADII))

    # Global curves recomputed by demand-weighting D10 country-level rows.
    global_map = by_key(global_rows, ("radius_km",))
    total_facilities = sum(integer(r, "facilities") for r in d10_s2 if int(float(r["radius_km"])) == 50)
    total_units = sum(integer(r, "units") for r in d10_s2 if int(float(r["radius_km"])) == 50)
    for radius in RADII:
        source = [r for r in d10_s2 if int(float(r["radius_km"])) == radius]
        expected_units = sum(integer(r, "units") for r in source)
        expected_facilities = sum(integer(r, "facilities") for r in source)
        expected_sfc = sum(integer(r, "relocated") for r in source) / expected_units
        expected_ia = sum(number(r, "ia") * integer(r, "units") for r in source) / expected_units
        expected_cl = sum(number(r, "cl") * integer(r, "units") for r in source) / expected_units
        out = global_map.get((str(radius),))
        if out is None:
            v.fail(name, "global_radius_key", f"Missing radius {radius}")
            continue
        for field, expected in (("scenario", "S2"), ("variant", "S2_new")):
            v.equal(out[field], expected, name, f"global_{field}", str(radius))
        for field, expected in (("countries", len(source)), ("facilities", expected_facilities),
                                ("demand_units_100m", expected_units)):
            v.equal(integer(out, field), expected, name, f"global_{field}", str(radius))
        for field, expected in (("sfc", expected_sfc), ("ia", expected_ia), ("cl", expected_cl),
                                ("joint_matching_gap_pp", (expected_ia - expected_sfc) * 100)):
            v.close(number(out, field), expected, name, f"global_{field}", str(radius))
    v.require(len(global_rows) == 6 and total_units == 213874 and total_facilities == 71068,
              name, "global_source_totals", "S2 source should cover 119 countries, 71,068 facilities and 213,874 units")

    # All 714 country observations are joined back to D10; recompute both ratios.
    country_map = by_key(country_rows, ("iso3", "radius_km"))
    country_values: dict[int, list[float]] = defaultdict(list)
    for (iso, radius_text), out in country_map.items():
        radius = int(radius_text)
        raw = s2.get((iso, radius))
        if raw is None:
            v.fail(name, "country_D10_join", f"Missing D10 S2 row for {iso} at {radius} km")
            continue
        for field in ("facilities", "units"):
            v.equal(integer(out, field), integer(raw, field), name, f"country_{field}", f"{iso},{radius}")
        for field in ("sfc", "ia", "cl"):
            v.close(number(out, field), number(raw, field), name, f"country_{field}", f"{iso},{radius}")
        sfc_value, ia_value, cl_value = number(raw, "sfc"), number(raw, "ia"), number(raw, "cl")
        unmatched = 1 - sfc_value
        defined = unmatched > 1e-12
        v.close(number(out, "unmatched_share_pct"), unmatched * 100,
                name, "country_unmatched_share_pct", f"{iso},{radius}")
        v.equal(boolean(out["ratio_defined"]), defined, name, "country_ratio_defined", f"{iso},{radius}")
        ratio = cl_value / unmatched * 100 if defined else math.nan
        if defined:
            country_values[radius].append(ratio)
            v.close(number(out, "crowding_of_unmatched_pct"), ratio,
                    name, "country_crowding_of_unmatched_pct", f"{iso},{radius}")
        else:
            v.require(out["crowding_of_unmatched_pct"].strip() == "", name,
                      "undefined_ratio_blank", f"Expected blank ratio for fully matched {iso} at {radius} km")
    v.require(len(country_rows) == 119 * 6, name, "country_sample_size", f"Expected 714 country-radius observations, found {len(country_rows)}")
    # Recompute every box statistic from all defined country observations (including every zero).
    box_map = by_key(box_rows, ("radius_km",))
    box_summary: dict[str, Any] = {}
    for radius in RADII:
        values = country_values[radius]
        zeros = sum(abs(z) <= 1e-12 for z in values)
        expected = {"n_countries_defined": len(values), "n_zero_crowding": zeros,
                    "q1_pct": percentile_linear(values, .25), "median_pct": percentile_linear(values, .5),
                    "q3_pct": percentile_linear(values, .75), "min_pct": min(values), "max_pct": max(values)}
        out = box_map.get((str(radius),))
        if out is None:
            v.fail(name, "box_radius_key", f"Missing box summary for {radius} km")
            continue
        for field, value in expected.items():
            if field in ("n_countries_defined", "n_zero_crowding"):
                v.equal(integer(out, field), value, name, f"box_{field}", str(radius))
            else:
                v.close(number(out, field), value, name, f"box_{field}", str(radius))
        box_summary[str(radius)] = {"n": len(values), "zeros": zeros,
                                    "median_pct": expected["median_pct"],
                                    "q1_pct": expected["q1_pct"], "q3_pct": expected["q3_pct"]}

    # D13 top-ten selection and every observed/null replicate; SD is ddof=1 per country.
    d13_50 = [r for r in d13 if r["variant"] == "S2_new" and int(float(r["radius_km"])) == 50]
    d13_real = [r for r in d13_50 if r["model"] == "real"]
    d13_units = {r["iso3"]: integer(r, "units") for r in d13_real}
    ranked = sorted(d13_units, key=lambda iso: (-d13_units[iso], iso))[:10]
    selection_map = by_key(selection_rows, ("rank_by_S2_units",))
    for rank, iso in enumerate(ranked, 1):
        out = selection_map.get((str(rank),))
        if out is None:
            v.fail(name, "selection_rank", f"Missing rank {rank}")
            continue
        v.equal(out["iso3"], iso, name, "selection_iso3", str(rank))
    chosen = set(ranked)
    raw_reps = [r for r in d13_50 if r["iso3"] in chosen]
    expected_rep_map: dict[tuple[str, str, str], dict[str, Any]] = {}
    values_by_model: dict[tuple[str, str], list[float]] = defaultdict(list)
    for row in raw_reps:
        cl = number(row, "ia") - number(row, "sfc")
        key = (row["iso3"], row["model"], row["rep"])
        expected_rep_map[key] = {"iso3": row["iso3"], "rank_by_S2_units": ranked.index(row["iso3"]) + 1,
                                 "units": integer(row, "units"), "model": row["model"], "rep": row["rep"],
                                 "radius_km": 50, "sfc": number(row, "sfc"), "ia": number(row, "ia"), "cl": cl}
        values_by_model[(row["iso3"], row["model"])].append(cl)
    observed_map = by_key(replicate_rows, ("iso3", "model", "rep"))
    v.require(set(observed_map) == set(expected_rep_map), name, "D13_replicate_keys",
              f"Derived D13 replicate keys differ: expected {len(expected_rep_map)}, found {len(observed_map)}")
    for key, expected in expected_rep_map.items():
        out = observed_map.get(key)
        if out is None:
            continue
        for field in ("iso3", "model", "rep"):
            v.equal(out[field], expected[field], name, f"replicate_{field}", ",".join(key))
        for field in ("rank_by_S2_units", "units", "radius_km"):
            v.equal(integer(out, field), expected[field], name, f"replicate_{field}", ",".join(key))
        for field in ("sfc", "ia", "cl"):
            v.close(number(out, field), expected[field], name, f"replicate_{field}", ",".join(key))
    summary_map = by_key(null_summary_rows, ("iso3", "model"))
    for iso in ranked:
        for model in ("real", "N1", "N2"):
            vals = values_by_model[(iso, model)]
            out = summary_map.get((iso, model))
            if out is None:
                v.fail(name, "null_summary_key", f"Missing summary for {iso} {model}")
                continue
            mean_pct = statistics.mean(vals) * 100
            nrep = len(vals)
            sd_pct = statistics.stdev(vals) * 100 if nrep > 1 else math.nan
            v.equal(integer(out, "rank_by_S2_units"), ranked.index(iso) + 1, name, "summary_rank", f"{iso},{model}")
            v.equal(integer(out, "units"), d13_units[iso], name, "summary_units", f"{iso},{model}")
            v.equal(integer(out, "n_replicates"), nrep, name, "summary_n", f"{iso},{model}")
            v.close(number(out, "mean_cl_pct"), mean_pct, name, "summary_mean", f"{iso},{model}")
            if model == "real":
                for field in ("sample_sd_cl_pp", "lower_mean_minus_sd_pct", "upper_mean_plus_sd_pct"):
                    v.require(out[field].strip() == "", name, "real_has_no_spread", f"Real single observation must leave {field} blank")
            else:
                v.close(number(out, "sample_sd_cl_pp"), sd_pct, name, "summary_sample_sd", f"{iso},{model}")
                v.close(number(out, "lower_mean_minus_sd_pct"), mean_pct - sd_pct, name, "summary_lower_endpoint", f"{iso},{model}")
                v.close(number(out, "upper_mean_plus_sd_pct"), mean_pct + sd_pct, name, "summary_upper_endpoint", f"{iso},{model}")
    replicate_counts = Counter((model, len(values_by_model[(iso, model)]))
                               for iso in ranked for model in ("N1", "N2"))
    v.require(replicate_counts == Counter({("N1", 19): 2, ("N2", 19): 2,
                                           ("N1", 99): 8, ("N2", 99): 8}),
              name, "D13_replicate_counts", f"Unexpected N1/N2 replication pattern: {replicate_counts}")
    v.group(name, derived_files=6, csv_column_counts={"global": len(global_fields), "country": len(country_fields),
            "box_summary": len(box_fields), "selection": len(sel_fields), "replicates": len(rep_fields),
            "null_summary": len(stat_fields)}, country_radius_rows=len(country_rows), box_sample_sizes=box_summary,
            D13_replicate_rows_checked=len(expected_rep_map), selected_countries=ranked,
            D13_replicates_per_country={iso: {m: len(values_by_model[(iso, m)]) for m in ("N1", "N2")} for iso in ranked},
            sample_sd_definition="country/model sample standard deviation (n-1 denominator); no global SD/CI")


def d10_index(rows: list[dict[str, str]]) -> dict[tuple[str, str, int], dict[str, str]]:
    return {(r["iso3"], r["variant"], int(float(r["radius_km"]))): r for r in rows
            if r["variant"] in ("S2_new", "FIX_S3") and int(float(r["radius_km"])) in RADII}


def derive_country_components(raw_s2: dict[str, str], raw_fix: dict[str, str]) -> dict[str, float | int]:
    demand = integer(raw_s2, "units")
    s2_relocated = integer(raw_s2, "relocated")
    fix_relocated = integer(raw_fix, "relocated")
    gap = s2_relocated - fix_relocated
    scarcity_units = round(demand * number(raw_s2, "ia")) - round(demand * number(raw_fix, "ia"))
    crowding_units = round(demand * number(raw_fix, "cl")) - round(demand * number(raw_s2, "cl"))
    decline = gap / demand * 100 if demand else math.nan
    scarcity = scarcity_units / demand * 100 if demand else math.nan
    crowding = crowding_units / demand * 100 if demand else math.nan
    return {"demand": demand, "gap": gap, "scarcity": scarcity_units, "crowding": crowding_units,
            "s2_sfc": s2_relocated / demand if demand else math.nan,
            "fix_s3_sfc": fix_relocated / demand if demand else math.nan,
            "sfc_decline_pp": decline, "delta_scarcity_pp": scarcity,
            "delta_crowding_pp": crowding, "decomposition_error_pp": decline - scarcity - crowding,
            "scarcity_share_pct": scarcity_units / gap * 100 if gap else math.nan,
            "crowding_share_pct": crowding_units / gap * 100 if gap else math.nan,
            "zero_decline": gap == 0}


def derive_radius_summary(country_components: dict[tuple[str, int], dict[str, float | int]],
                          paired_flags: dict[str, bool], radius: int) -> dict[str, float | int]:
    rows = {iso: row for (iso, r), row in country_components.items() if r == radius}
    demand_total = sum(int(x["demand"]) for x in rows.values())
    gap_total = sum(int(x["gap"]) for x in rows.values())
    scar_total = sum(int(x["scarcity"]) for x in rows.values())
    crowd_total = sum(int(x["crowding"]) for x in rows.values())
    without_ind = {iso: x for iso, x in rows.items() if iso != "IND"}
    demand_no_ind = sum(int(x["demand"]) for x in without_ind.values())
    gap_no_ind = sum(int(x["gap"]) for x in without_ind.values())
    scar_no_ind = sum(int(x["scarcity"]) for x in without_ind.values())
    crowd_no_ind = sum(int(x["crowding"]) for x in without_ind.values())
    paired = {iso: x for iso, x in rows.items() if paired_flags.get(iso, False)}
    paired_ex = {iso: x for iso, x in paired.items() if iso != "IND"}
    mean_decline = statistics.mean(float(x["sfc_decline_pp"]) for x in paired.values())
    mean_decline_ex = statistics.mean(float(x["sfc_decline_pp"]) for x in paired_ex.values())
    mean_scarcity = statistics.mean(float(x["delta_scarcity_pp"]) for x in paired.values())
    mean_crowding = statistics.mean(float(x["delta_crowding_pp"]) for x in paired.values())
    mean_crowding_ex = statistics.mean(float(x["delta_crowding_pp"]) for x in paired_ex.values())
    mean_decline_ex_from_rows = mean_decline_ex
    mean_crowding_share = mean_crowding / mean_decline * 100 if mean_decline else math.nan
    mean_crowding_share_ex = mean_crowding_ex / mean_decline_ex_from_rows * 100 if mean_decline_ex_from_rows else math.nan
    india = rows["IND"]
    global_decline = gap_total / demand_total * 100
    global_ex_decline = gap_no_ind / demand_no_ind * 100
    s2_sfc = sum(int(x["demand"]) * float(x["s2_sfc"]) for x in rows.values()) / demand_total
    fix_s3_sfc = sum(int(x["demand"]) * float(x["fix_s3_sfc"]) for x in rows.values()) / demand_total
    paired_zero = sum(int(x["gap"]) == 0 for x in paired.values())
    return {
        "radius_km": radius,
        "global_sfc_s2": s2_sfc,
        "global_sfc_fix_s3": fix_s3_sfc,
        "global_sfc_decline_pp": global_decline,
        "global_excl_india_sfc_decline_pp": global_ex_decline,
        "global_excl_india_to_global_decline_ratio": global_ex_decline / global_decline if global_decline else math.nan,
        "global_scarcity_component_pp": scar_total / demand_total * 100,
        "global_crowding_component_pp": crowd_total / demand_total * 100,
        "global_scarcity_share_pct": scar_total / gap_total * 100 if gap_total else math.nan,
        "global_crowding_share_pct": crowd_total / gap_total * 100 if gap_total else math.nan,
        "paired117_equal_weight_mean_decline_pp": mean_decline,
        "paired117_equal_weight_mean_scarcity_pp": mean_scarcity,
        "paired117_equal_weight_mean_crowding_pp": mean_crowding,
        "paired117_equal_weight_crowding_share_pct": mean_crowding_share,
        "paired117_excl_india_equal_weight_mean_decline_pp": mean_decline_ex,
        "paired117_excl_india_equal_weight_mean_crowding_pp": mean_crowding_ex,
        "paired117_excl_india_equal_weight_crowding_share_pct": mean_crowding_share_ex,
        "equal_weight_to_global_decline_ratio": mean_decline / global_decline if global_decline else math.nan,
        "india_sfc_decline_pp": float(india["sfc_decline_pp"]),
        "india_demand_units_100m": int(india["demand"]),
        "india_demand_weight_share_pct": int(india["demand"]) / demand_total * 100,
        "india_contribution_to_global_decline_pp": int(india["gap"]) / demand_total * 100,
        "india_share_of_global_decline_pct": int(india["gap"]) / gap_total * 100 if gap_total else math.nan,
        "n_countries_global": len(rows), "n_countries_paired117": len(paired),
        "n_countries_zero_decline": sum(int(x["gap"]) == 0 for x in rows.values()),
        "n_countries_zero_decline_paired117": paired_zero,
        "n_countries": len(rows), "demand_units_100m": demand_total,
        "sfc_s2": s2_sfc, "sfc_fix_s3": fix_s3_sfc, "delta_sfc_pp": global_decline,
        "delta_scarcity_pp": scar_total / demand_total * 100,
        "delta_crowding_pp": crowd_total / demand_total * 100,
        "crowding_share_of_increment_pct": crowd_total / gap_total * 100 if gap_total else math.nan,
        "scarcity_share_of_increment_pct": scar_total / gap_total * 100 if gap_total else math.nan,
        "delta_sfc_pp_excl_india": global_ex_decline,
        "delta_scarcity_pp_excl_india": scar_no_ind / demand_no_ind * 100,
        "delta_crowding_pp_excl_india": crowd_no_ind / demand_no_ind * 100,
        "crowding_share_of_increment_pct_excl_india": crowd_no_ind / gap_no_ind * 100 if gap_no_ind else math.nan,
        "n_countries_excl_india": len(without_ind), "demand_units_100m_excl_india": demand_no_ind,
        "paired117_n_countries": len(paired),
        "paired117_equal_weight_mean_decline_pp": mean_decline,
        "paired117_equal_weight_mean_scarcity_pp": mean_scarcity,
        "paired117_equal_weight_mean_crowding_pp": mean_crowding,
        "paired117_equal_weight_crowding_share_pct": mean_crowding_share,
        "paired117_excl_india_equal_weight_mean_decline_pp": mean_decline_ex,
        "paired117_excl_india_equal_weight_mean_crowding_pp": mean_crowding_ex,
        "paired117_excl_india_equal_weight_crowding_share_pct": mean_crowding_share_ex,
        "n_countries_zero_decline_119": sum(int(x["gap"]) == 0 for x in rows.values()),
        "n_countries_zero_decline_paired117": paired_zero,
        "_demand_total": demand_total, "_gap_total": gap_total,
        "_scar_total": scar_total, "_crowd_total": crowd_total,
        "_demand_no_ind": demand_no_ind,
    }


def verify_fig3(v: Verifier, data: dict[str, list[dict[str, str]]], derived: Path) -> None:
    name = "Fig3"
    d10 = d10_index(data["d10"])
    country_source = data["fig3_country"]
    paired_flags = {r["iso3"]: boolean(r["in_paired_cohort_117"]) for r in country_source if int(float(r["radius_km"])) == 50}
    country_components: dict[tuple[str, int], dict[str, float | int]] = {}
    v.require(len(country_source) == 714, name, "public_country_source_rows", f"Expected 714 rows, found {len(country_source)}")
    for row in country_source:
        iso, radius = row["iso3"], int(float(row["radius_km"]))
        s2 = d10.get((iso, "S2_new", radius))
        fix = d10.get((iso, "FIX_S3", radius))
        if s2 is None or fix is None:
            v.fail(name, "D10_country_radius_join", f"Missing S2_new/FIX_S3 source for {iso} at {radius} km")
            continue
        expected = derive_country_components(s2, fix)
        country_components[(iso, radius)] = expected
        # All public fixed-queue country table fields checked against D10 or independent formulas.
        exact = {"s2_units_100m": expected["demand"], "s2_facilities": integer(s2, "facilities"),
                 "s2_relocated": integer(s2, "relocated"), "fix_s3_relocated": integer(fix, "relocated"),
                 "zero_decline": expected["zero_decline"]}
        for field, value in exact.items():
            if field == "zero_decline":
                v.equal(boolean(row[field]), value, name, f"country_source_{field}", f"{iso},{radius}")
            else:
                v.equal(integer(row, field), int(value), name, f"country_source_{field}", f"{iso},{radius}")
        for field, value in (("s2_sfc", expected["s2_sfc"]), ("s2_ia", number(s2, "ia")),
                             ("s2_cl", number(s2, "cl")), ("fix_s3_sfc", expected["fix_s3_sfc"]),
                             ("fix_s3_ia", number(fix, "ia")), ("fix_s3_cl", number(fix, "cl")),
                             ("sfc_decline_pp", expected["sfc_decline_pp"]),
                             ("delta_scarcity_pp", expected["delta_scarcity_pp"]),
                             ("delta_crowding_pp", expected["delta_crowding_pp"]),
                             ("decomposition_error_pp", expected["decomposition_error_pp"])):
            v.close(number(row, field), float(value), name, f"country_source_{field}", f"{iso},{radius}")
        for field, value in (("scarcity_share_pct", expected["scarcity_share_pct"]),
                             ("crowding_share_pct", expected["crowding_share_pct"])):
            a = number(row, field)
            if math.isnan(float(value)):
                v.require(math.isnan(a), name, f"country_source_{field}_undefined", f"Expected undefined {field} for zero gap {iso},{radius}")
            else:
                v.close(a, value, name, f"country_source_{field}", f"{iso},{radius}")

    # The three Figure 3 CSVs: each column and every row is recalculated from D10.
    mech_fields, mech_rows = read_csv(derived / "fig3_mechanism_50km.csv")
    group_fields, group_rows = read_csv(derived / "fig3_country_groups_50km.csv")
    share_fields, share_rows = read_csv(derived / "fig3_global_shares_50km.csv")
    expected_mech_schema = ["iso3", "demand", "gap", "scarcity", "crowding", "larger_increment"]
    expected_group_schema = ["iso3", "demand", "gap", "scarcity", "crowding"]
    v.require(mech_fields == expected_mech_schema, name, "mechanism_schema", "Unexpected mechanism CSV columns/order")
    v.require(group_fields == expected_group_schema, name, "country_groups_schema", "Unexpected country-groups CSV columns/order")
    v.require(share_fields == expected_group_schema, name, "global_shares_schema", "Unexpected global-shares CSV columns/order")
    mechanism = {iso: x for (iso, r), x in country_components.items() if r == 50}
    mech_map = by_key(mech_rows, ("iso3",))
    v.require(len(mech_rows) == 119, name, "mechanism_country_count", f"Expected 119 countries, found {len(mech_rows)}")
    for iso, expected in mechanism.items():
        out = mech_map.get((iso,))
        if out is None:
            v.fail(name, "mechanism_country_key", f"Missing {iso}")
            continue
        expected_class = "no_loss" if int(expected["gap"]) == 0 else ("scarcity" if int(expected["scarcity"]) > int(expected["crowding"]) else "crowding")
        for field in ("demand", "gap", "scarcity", "crowding"):
            v.equal(integer(out, field), int(expected[field]), name, f"mechanism_{field}", iso)
        v.equal(out["larger_increment"], expected_class, name, "mechanism_larger_increment", iso)

    # Rank countries by exact added loss at 50 km; leading five are named and the rest aggregate to Others.
    ranked = sorted(mechanism, key=lambda iso: (-int(mechanism[iso]["gap"]), iso))
    top5 = ranked[:5]
    labels = top5 + ["Others"]
    group_expected: dict[str, dict[str, int]] = {}
    for label in labels:
        members = [label] if label != "Others" else ranked[5:]
        group_expected[label] = {field: sum(int(mechanism[i][field]) for i in members)
                                 for field in ("demand", "gap", "scarcity", "crowding")}
    for label, rows, group in (("country_groups", group_rows, "Fig3"),):
        group_map = by_key(rows, ("iso3",))
        v.require([r["iso3"] for r in rows] == labels, name, "country_group_order", "Expected top five by added gap followed by Others")
        for iso in labels:
            out = group_map.get((iso,))
            if out is None:
                v.fail(name, "country_group_key", f"Missing group {iso}")
                continue
            for field in ("demand", "gap", "scarcity", "crowding"):
                v.equal(integer(out, field), group_expected[iso][field], name, f"group_{field}", iso)
    share_map = by_key(share_rows, ("iso3",))
    totals = {field: sum(int(x[field]) for x in mechanism.values()) for field in ("demand", "gap", "scarcity", "crowding")}
    v.require([r["iso3"] for r in share_rows] == labels, name, "share_group_order", "Global share table must use the same top-five plus Others order")
    for iso in labels:
        out = share_map.get((iso,))
        if out is None:
            v.fail(name, "share_group_key", f"Missing group {iso}")
            continue
        for field in ("demand", "gap", "scarcity", "crowding"):
            expected = group_expected[iso][field] / totals[field] * 100 if totals[field] else math.nan
            v.close(number(out, field), expected, name, f"share_{field}", iso)
    for field in ("demand", "gap", "scarcity", "crowding"):
        total_share = sum(number(r, field) for r in share_rows)
        v.close(total_share, 100.0, name, f"share_column_sum_{field}")

    # Independently recalculate each published six-radius aggregate table from D10.
    summary_expected = {radius: derive_radius_summary(country_components, paired_flags, radius) for radius in RADII}
    public_global = data["fig3_global"]
    public_table = data["fig3_global_table"]
    core_fields = ["radius_km", "n_countries", "demand_units_100m", "sfc_s2", "sfc_fix_s3", "delta_sfc_pp",
                   "delta_scarcity_pp", "delta_crowding_pp", "crowding_share_of_increment_pct",
                   "scarcity_share_of_increment_pct", "delta_sfc_pp_excl_india", "delta_scarcity_pp_excl_india",
                   "delta_crowding_pp_excl_india", "crowding_share_of_increment_pct_excl_india",
                   "n_countries_excl_india", "demand_units_100m_excl_india", "paired117_n_countries",
                   "paired117_equal_weight_mean_decline_pp", "paired117_equal_weight_mean_scarcity_pp",
                   "paired117_equal_weight_mean_crowding_pp", "paired117_equal_weight_crowding_share_pct",
                   "paired117_excl_india_equal_weight_mean_decline_pp",
                   "paired117_excl_india_equal_weight_mean_crowding_pp",
                   "paired117_excl_india_equal_weight_crowding_share_pct",
                   "n_countries_zero_decline_119", "n_countries_zero_decline_paired117"]
    table_fields = ["radius_km", "global_sfc_s2", "global_sfc_fix_s3", "global_sfc_decline_pp",
                    "global_excl_india_sfc_decline_pp", "global_excl_india_to_global_decline_ratio",
                    "global_scarcity_component_pp", "global_crowding_component_pp", "global_scarcity_share_pct",
                    "global_crowding_share_pct", "paired117_equal_weight_mean_decline_pp",
                    "paired117_excl_india_equal_weight_mean_decline_pp", "equal_weight_to_global_decline_ratio",
                    "india_sfc_decline_pp", "india_demand_units_100m", "india_demand_weight_share_pct",
                    "india_contribution_to_global_decline_pp", "india_share_of_global_decline_pct",
                    "n_countries_global", "n_countries_paired117", "n_countries_zero_decline"]
    v.require(list(public_global[0].keys()) == core_fields, name, "six_radius_core_schema",
              "Unexpected public core six-radius summary fields/order")
    v.require(list(public_table[0].keys()) == table_fields, name, "six_radius_table_schema",
              "Unexpected six-radius table fields/order")
    integer_fields = {"radius_km", "n_countries", "demand_units_100m", "n_countries_excl_india",
                      "demand_units_100m_excl_india", "paired117_n_countries",
                      "n_countries_zero_decline_119", "n_countries_zero_decline_paired117",
                      "india_demand_units_100m", "n_countries_global", "n_countries_paired117",
                      "n_countries_zero_decline"}
    dictionary_rows = [r for r in data["data_dictionary"]
                       if r.get("file") == "fig3_fixed_queue_decomposition_six_radii.csv"
                       and r.get("variable") == "n_countries_zero_decline"]
    v.require(len(dictionary_rows) == 1 and "paired countries" in dictionary_rows[0].get("definition", ""),
              name, "zero_count_dictionary_definition",
              "Dictionary must define the unqualified zero-decline count as the paired-country sample")
    zero_count_definition = dictionary_rows[0]["definition"] if dictionary_rows else "missing dictionary entry"
    core_zero_map = by_key(public_global, ("radius_km",))
    zero_count_comparison = []
    for table_name, rows, fields in (("six_radius_global_core", public_global, core_fields),
                                     ("six_radius_global_table", public_table, table_fields)):
        v.require(len(rows) == 6, name, f"{table_name}_row_count", f"Expected six radius rows, found {len(rows)}")
        rm = by_key(rows, ("radius_km",))
        for radius in RADII:
            out = rm.get((str(radius),))
            if out is None:
                v.fail(name, f"{table_name}_radius", f"Missing radius {radius}")
                continue
            for field in fields:
                expected = summary_expected[radius][field]
                if table_name == "six_radius_global_table" and field == "n_countries_zero_decline":
                    all_zero = int(summary_expected[radius]["n_countries_zero_decline_119"])
                    paired_zero = int(summary_expected[radius]["n_countries_zero_decline_paired117"])
                    expected = paired_zero
                    observed = integer(out, field)
                    core_row = core_zero_map[(str(radius),)]
                    core_all = integer(core_row, "n_countries_zero_decline_119")
                    core_paired = integer(core_row, "n_countries_zero_decline_paired117")
                    v.equal(core_all, all_zero, name, "core_zero_decline_119", str(radius))
                    v.equal(core_paired, paired_zero, name, "core_zero_decline_paired117", str(radius))
                    zero_count_comparison.append({"radius_km": radius, "paired_summary_observed": observed,
                                                  "D10_zero_decline_all_119": all_zero,
                                                  "core_zero_decline_119": core_all,
                                                  "D10_zero_decline_paired117": paired_zero,
                                                  "core_zero_decline_paired117": core_paired,
                                                  "summary_matches_paired117": observed == paired_zero})
                if field in integer_fields:
                    v.equal(integer(out, field), int(expected), name, f"{table_name}_{field}", str(radius))
                else:
                    v.close(number(out, field), float(expected), name, f"{table_name}_{field}", str(radius))
    v.group(name, exported_files=3, csv_column_counts={"mechanism_50km": len(mech_fields),
            "country_groups_50km": len(group_fields), "global_shares_50km": len(share_fields),
            "core_six_radius_decomposition": len(core_fields), "table_six_radius_decomposition": len(table_fields)},
            mechanism_countries=len(mech_rows), country_groups=len(group_rows),
            global_share_groups=len(share_rows), radii=list(RADII), six_radius_source_rows=714,
            total_demand_units=summary_expected[50]["_demand_total"], top_five_gap_order=top5,
            zero_count_summary_definition=zero_count_definition,
            public_six_radius_zero_count_comparison=zero_count_comparison)


def verify_fig4(v: Verifier, data: dict[str, list[dict[str, str]]]) -> None:
    name = "Fig4_public_summaries"
    country_rows = data["fig4_country"]
    window_rows = data["fig4_window"]
    country_summary = data["fig4_country_summary"]
    window_summary = data["fig4_window_summary"]
    v.require(len(country_rows) == 6 and len({r["iso3"] for r in country_rows}) == 3,
              name, "three_country_cases", "Expected 3 countries × 2 protection rules")
    v.require(len(window_rows) == 6 and len({r["iso3"] for r in window_rows}) == 3,
              name, "six_windows", "Expected 6 public windows, 2 rules for each of 3 countries")
    d10 = d10_index(data["d10"])
    # Country facility/unit counts and independently published matching rates are checked against D10.
    country_verified = 0
    for out in country_rows:
        iso, rule = out["iso3"], out["protection_rule"]
        variant = "S2_new" if rule == "S2" else "FIX_S3"
        raw = d10.get((iso, variant, 50))
        if raw is None:
            v.fail(name, "D10_case_country_join", f"Missing D10 {variant} 50 km row for {iso}")
            continue
        country_verified += 1
        v.equal(integer(out, "facilities"), integer(raw, "facilities"), name, "country_facilities", f"{iso},{rule}")
        v.equal(integer(out, "units"), integer(raw, "units"), name, "country_demand_units", f"{iso},{rule}")
        v.equal(integer(out, "published_flow_units"), integer(raw, "relocated"), name, "country_matched_units", f"{iso},{rule}")
        v.close(number(out, "ia"), number(raw, "ia"), name, "country_ia", f"{iso},{rule}")
        v.close(number(out, "published_sfc"), number(raw, "sfc"), name, "country_sfc", f"{iso},{rule}")
        v.close(number(out, "crowding"), number(raw, "cl"), name, "country_cl", f"{iso},{rule}")
        v.close(number(out, "scarcity"), 1 - number(raw, "ia"), name, "country_scarcity", f"{iso},{rule}")
        v.close(number(out, "crowding") + number(out, "scarcity") + number(out, "published_sfc"),
                1.0, name, "country_decomposition_identity", f"{iso},{rule}")
        v.equal(integer(out, "facilities_with_candidates") + integer(out, "facilities_without_candidates"),
                integer(out, "facilities"), name, "candidate_facility_count_identity", f"{iso},{rule}")
    # Public window summaries are compared without loading or emitting any window coordinates.
    wsum = by_key(window_summary, ("iso3", "protection_rule", "window_size_deg"))
    window_fields = {
        "selection_criterion": "selection_criterion", "selection_score": "selection_score",
        "s2_candidate_links": "s2_candidate_links", "facilities_in_window": "facilities_classified_total",
        "land_cells": "land_cells", "pool_cells": "pool_cells", "units": "units",
        "matched_units": "matched_units", "facilities_fully_matched": "facilities_fully_matched",
        "facilities_crowding_only": "facilities_crowding_only", "facilities_any_scarcity": "facilities_any_scarcity",
        "candidate_cells": "candidate_cells", "exclusive_cells": "exclusive_cells",
        "shared_by_2": "shared_by_2", "shared_by_10": "shared_by_10", "shared_by_100": "shared_by_100",
        "compliant_out_of_reach": "compliant_out_of_reach", "lost_from_s2_candidate_set": "lost_from_s2_candidate_set",
        "facilities_per_cell_median": "facilities_per_cell_median", "facilities_per_cell_max": "facilities_per_cell_max",
    }
    window_verified = 0
    counts_by_country: dict[str, dict[str, int]] = defaultdict(dict)
    for out in window_rows:
        key = (out["iso3"], out["protection_rule"], out["window_size_deg"])
        src = wsum.get(key)
        if src is None:
            v.fail(name, "window_summary_join", f"Missing public non-spatial summary row for {key}")
            continue
        window_verified += 1
        iso, rule = out["iso3"], out["protection_rule"]
        counts_by_country[iso][rule] = integer(out, "facilities_in_window")
        for field, source_field in window_fields.items():
            if field in ("selection_criterion",):
                v.equal(out[field], src[source_field], name, f"window_{field}", f"{iso},{rule}")
            elif field in ("facilities_per_cell_median", "facilities_per_cell_max"):
                a, b = number(out, field), number(src, source_field)
                if math.isnan(a) and math.isnan(b):
                    continue
                v.close(a, b, name, f"window_{field}", f"{iso},{rule}")
            else:
                a, b = number(out, field), number(src, source_field)
                if math.isnan(a) and math.isnan(b):
                    continue
                v.close(a, b, name, f"window_{field}", f"{iso},{rule}")
        units = integer(out, "units")
        v.close(number(out, "matched_unit_share"), integer(out, "matched_units") / units if units else math.nan,
                name, "window_matched_unit_share", f"{iso},{rule}")
        classified = sum(integer(out, field) for field in
                         ("facilities_fully_matched", "facilities_crowding_only", "facilities_any_scarcity"))
        v.equal(classified, integer(out, "facilities_in_window"), name,
                "window_facility_classification_count", f"{iso},{rule}")
        for field in ("land_cells", "pool_cells", "candidate_cells", "exclusive_cells", "shared_by_2", "shared_by_10", "shared_by_100"):
            v.require(integer(out, field) >= 0, name, f"window_nonnegative_{field}", f"Negative public count in {iso},{rule}")
    v.require(country_verified == 6, name, "country_summary_rows_checked", f"Checked {country_verified} country-rule rows")
    v.require(window_verified == 6, name, "window_summary_rows_checked", f"Checked {window_verified} public window rows")
    # Reports contain only public counts and the three ISO3 labels; never window origins or coordinates.
    v.group(name, countries=list(COUNTRIES), country_rule_rows_checked=country_verified,
            public_window_rows_checked=window_verified,
            window_facility_counts=counts_by_country,
            coordinate_columns_retained=False, report_contains_locations=False)


def build_report(v: Verifier, data_dir: Path, derived_dir: Path) -> dict[str, Any]:
    return {
        "title": "Independent panel statistics verification",
        "status": "PASS" if not v.failures else "FAIL",
        "scope": ["Figure 1 two-variable 117-country panel", "all six Figure 2 derived CSVs",
                  "all three Figure 3 derived CSVs and six-radius decomposition",
                  "Figure 4 three-country and six-window public counts"],
        "method": "Python standard library only; independently recomputed from public country-level D10/D13 records and public tables; no plotting code imported or invoked",
        "privacy": {"coordinates_written": False, "pixel_locations_written": False},
        "inputs": {"data_root_label": "Zenodo/data", "derived_csv_count_expected": 10,
                   "derived_root_label": "provided derived directory"},
        "groups": v.groups,
        "failure_count": len(v.failures),
        "failures": v.failures,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True, type=Path, help="Public Zenodo/data directory")
    parser.add_argument("--derived", required=True, type=Path,
                        help="Directory containing fig1_display_data.csv, six Fig2 CSVs, and three Fig3 CSVs")
    parser.add_argument("--out", required=True, type=Path, help="JSON verification report path")
    args = parser.parse_args()
    verifier = Verifier()
    try:
        data = read_public_inputs(args.data)
        verify_fig1(verifier, data, args.derived)
        verify_fig2(verifier, data, args.derived)
        verify_fig3(verifier, data, args.derived)
        verify_fig4(verifier, data)
    except Exception as exc:
        verifier.fail("runtime", "independent_verification_completed", f"{type(exc).__name__}: {exc}")
    report = build_report(verifier, args.data, args.derived)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    print(json.dumps({"status": report["status"], "failure_count": report["failure_count"],
                      "report": str(args.out)}, ensure_ascii=False))
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
