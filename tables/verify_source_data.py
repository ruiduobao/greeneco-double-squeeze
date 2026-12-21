#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Cross-check the published Source Data tables against each other.

Tests the main table identities, coverage and selected headline estimates
using the aggregate tables supplied with the study.

Usage
-----
    python verify_source_data.py
    python verify_source_data.py --tables-dir DIR

Run with ``python -I``.
"""
from __future__ import annotations

import argparse
import csv
import os
import re
import sys
from pathlib import Path

try:
    sys.stdout.reconfigure(encoding="utf-8")
except AttributeError:  # pragma: no cover
    pass

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[_v] = "1"

TOL = 1e-9

CHECKS = []


def check(name, ok, detail=""):
    CHECKS.append((name, bool(ok), detail))


def read(path: Path):
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))


def num(v, default=None):
    if v is None or v == "":
        return default
    try:
        return float(v)
    except ValueError:
        return default


def truthy(v):
    return str(v).strip().lower() in ("true", "1", "yes")


def main(argv=None):
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--tables-dir", default=str(here.parent.parent / "Zenodo" / "data" / "tables"),
                    help="directory holding the published CSV tables")
    args = ap.parse_args(argv)
    tdir = Path(args.tables_dir).resolve()
    if not tdir.is_dir():
        sys.stderr.write(f"tables directory not found: {tdir}\n")
        return 2

    def T(name):
        p = tdir / name
        if not p.is_file():
            check(f"table present: {name}", False, "file missing")
            return []
        return read(p)

    # ---------------------------------------------------------------- Fig. 1
    t01 = T("fig1_paired_country_50km.csv")
    t02 = T("fig1_cohort63_country_50km.csv")
    t07 = T("fig1_coverage_exclusions.csv")
    t08 = T("fig1_decomposition_summary.csv")

    if t01:
        check("Fig 1 paired cohort has 117 countries", len(t01) == 117, f"n={len(t01)}")
        check("Fig 1 63-country subset has 63 countries", len(t02) == 63, f"n={len(t02)}")
        total = sum(int(r['s2_demand_units_100m']) for r in t01)
        check('Fig 1 subset weights refer to the full paired sample',
              all(abs(float(r['demand_weight_share_pct']) - 100 * int(r['s2_demand_units_100m']) / total) < 1e-8
                  for r in t01 + t02), f'paired denominator = {total}')
        m1 = max(abs(num(r["decomposition_error_pp"], 0.0)) for r in t01)
        check("Fig 1 decomposition identity holds in every country",
              m1 < 1e-9, f"max |error| = {m1:.3e} pp")
        m2 = max(abs(num(r["sfc_decline_pp"], 0.0) -
                     (100.0 * (num(r["s2_sfc_50km"], 0.0) - num(r["fix_s3_sfc_50km"], 0.0))))
                 for r in t01)
        check("Fig 1 decline equals the difference of the two avoidabilities",
              m2 < 1e-9, f"max |diff| = {m2:.3e} pp")
        wsum = sum(num(r["demand_weight_share_pct"], 0.0) for r in t01)
        check("Fig 1 demand weight shares sum to 100 percent in the 117-country cohort",
              abs(wsum - 100.0) < 1e-6, f"sum = {wsum:.9f} percent")
        ind = [r for r in t01 if r["iso3"] == "IND"]
        if ind:
            share = num(ind[0]["demand_weight_share_pct"], 0.0)
            check("Fig 1 India demand weight is below 50 percent",
                  share < 50.0, f"India weight = {share:.4f} percent")
            check("Fig 1 India contraction is above 90 percent",
                  num(ind[0]["potential_contraction_pct"], 0.0) > 90.0,
                  f"India contraction = {num(ind[0]['potential_contraction_pct'], 0.0):.4f} percent")
            check("Fig 1 India matching-rate decline is above 50 pp",
                  num(ind[0]["sfc_decline_pp"], 0.0) > 50.0,
                  f"India decline = {num(ind[0]['sfc_decline_pp'], 0.0):.4f} pp")
        zero = sum(1 for r in t01 if truthy(r["zero_decline"]))
        check("Fig 1 zero-decline countries are 69 of 117", zero == 69, f"zero-decline n = {zero}")
        c63 = {r["iso3"] for r in t02}
        check("Fig 1 every 63-country member is inside the 117-country cohort",
              c63.issubset({r["iso3"] for r in t01}), f"n63 = {len(c63)}")

    if t07:
        excl = [r["iso3"] for r in t07 if not truthy(r["in_paired_analysis"])
                and truthy(r["in_s2_demand"])]
        check("Fig 1 excluded demand countries are exactly NCL and SGP",
              sorted(excl) == ["NCL", "SGP"], f"excluded = {sorted(excl)}")
        no_pot = [r["iso3"] for r in t07 if not truthy(r["in_potential_s3"])
                  and truthy(r["in_potential_s2"])]
        check("Fig 1 countries without an S3 potential record are GGY and MCO",
              sorted(no_pot) == ["GGY", "MCO"], f"missing = {sorted(no_pot)}")
        paired = [r for r in t07 if truthy(r["in_paired_analysis"])]
        check("Fig 1 coverage table yields 117 paired countries",
              len(paired) == 117, f"n = {len(paired)}")

    if t08:
        for r in t08:
            e = abs(num(r["identity_error_pp"], 0.0))
            check(f"Fig 1 decomposition identity holds for the {r['cohort']} cohort "
                  f"under {r['weighting']} weighting", e < 1e-8, f"error = {e:.3e} pp")

    # ---------------------------------------------------------------- Fig. 2
    t10 = T("fig2_sfc_curves_global_s2.csv")
    t11 = T("fig2_technology_stratified.csv")
    t12 = T("fig2_null_model_country_means.csv")

    if t10:
        radii = sorted({int(r["radius_km"]) for r in t10})
        check("Fig 2 covers the six radii 1, 5, 10, 20, 50 and 100 km",
              radii == [1, 5, 10, 20, 50, 100], f"radii = {radii}")
        m = max(abs((1.0 - num(r["sfc"], 0.0)) -
                    ((1.0 - num(r["ia"], 0.0)) + num(r["cl"], 0.0))) for r in t10)
        check("Fig 2 identity 1 - sfc = (1 - ia) + cl holds at every radius",
              m < 1e-9, f"max |error| = {m:.3e}")
        check("Fig 2 avoidability increases with the radius",
              all(num(t10[i]["sfc"], 0.0) <= num(t10[i + 1]["sfc"], 0.0)
                  for i in range(len(t10) - 1)), "monotone non-decreasing in radius")
        check("Fig 2 the 50 km S2 avoidable fraction is 0.736116",
              abs(num([r for r in t10 if r["radius_km"] == "50"][0]["sfc"], 0.0) - 0.736115656882) < 1e-9,
              "S2 sfc at 50 km")
        check("Fig 2 solar avoidability is below wind avoidability at 50 km",
              num([r for r in t10 if r["radius_km"] == "50"][0]["sfc_solar"], 0.0) <
              num([r for r in t10 if r["radius_km"] == "50"][0]["sfc_wind"], 0.0),
              "solar < wind")

    if t11:
        m = max(abs((1.0 - num(r["sfc"], 0.0)) -
                    ((1.0 - num(r["ia"], 0.0)) + num(r["cl"], 0.0))) for r in t11)
        check("Fig 2 technology-stratified identity holds for every row",
              m < 1e-9, f"max |error| = {m:.3e}")
        check("Fig 2 technology table has 24 rows (2 scenarios x 2 technologies x 6 radii)",
              len(t11) == 24, f"n = {len(t11)}")

    if t12:
        check("Fig 2 null-model table uses 63 countries in every row",
              all(r["n_countries"] == "63" for r in t12),
              f"n_countries = {sorted({r['n_countries'] for r in t12})}")
        check("Fig 2 null-model table covers radii 1, 5 and 50 km",
              sorted({int(r["radius_km"]) for r in t12}) == [1, 5, 50],
              f"radii = {sorted({int(r['radius_km']) for r in t12})}")
        for rad in ("1", "5", "50"):
            for model in ("real", "N1", "N2"):
                row = [r for r in t12 if r["radius_km"] == rad and r["model"] == model]
                if not row:
                    continue
                rr = row[0]
                m = abs((1.0 - num(rr["weighted_sfc"], 0.0)) -
                        ((1.0 - num(rr["weighted_ia"], 0.0)) + num(rr["weighted_cl"], 0.0)))
                check(f"Fig 2 null-model identity holds at {rad} km for {model}",
                      m < 1e-9, f"max |error| = {m:.3e}")

    # ---------------------------------------------------------------- Fig. 3
    t13 = T("fig3_fixed_queue_decomposition_six_radii.csv")
    t14 = T("fig3_country_fixed_queue_six_radii.csv")

    if t13:
        check("Fig 3 decomposition table covers the six radii",
              sorted(int(r["radius_km"]) for r in t13) == [1, 5, 10, 20, 50, 100],
              f"radii = {sorted(int(r['radius_km']) for r in t13)}")
        m = max(abs(num(r["global_sfc_decline_pp"], 0.0) -
                    (num(r["global_scarcity_component_pp"], 0.0) +
                     num(r["global_crowding_component_pp"], 0.0))) for r in t13)
        check("Fig 3 global decomposition identity holds at every radius",
              m < 1e-8, f"max |error| = {m:.3e} pp")
        m2 = max(abs(num(r["global_sfc_decline_pp"], 0.0) -
                     (100.0 * (num(r["global_sfc_s2"], 0.0) - num(r["global_sfc_fix_s3"], 0.0))))
                 for r in t13)
        check("Fig 3 global decline equals the difference of the two avoidabilities",
              m2 < 1e-8, f"max |diff| = {m2:.3e} pp")
        r50 = [r for r in t13 if r["radius_km"] == "50"][0]
        check("Fig 3 the 50 km global decline is 38.2613 pp",
              abs(num(r50["global_sfc_decline_pp"], 0.0) - 38.2613127355) < 1e-6,
              f"value = {num(r50['global_sfc_decline_pp'], 0.0):.6f} pp")
        check("Fig 3 the 50 km India-free decline is 22.9565 pp",
              abs(num(r50["global_excl_india_sfc_decline_pp"], 0.0) - 22.9565) < 1e-3,
              f"value = {num(r50['global_excl_india_sfc_decline_pp'], 0.0):.6f} pp")
        check("Fig 3 the 50 km India-free to global decline ratio is 0.6000",
              abs(num(r50["global_excl_india_to_global_decline_ratio"], 0.0) - 0.6000) < 1e-3,
              f"value = {num(r50['global_excl_india_to_global_decline_ratio'], 0.0):.6f}")
        check("Fig 3 the 50 km equal-weight 117-country mean decline is 10.6579 pp",
              abs(num(r50["paired117_equal_weight_mean_decline_pp"], 0.0) - 10.6579081255) < 1e-6,
              f"value = {num(r50['paired117_equal_weight_mean_decline_pp'], 0.0):.6f} pp")
        check("Fig 3 India carries 69.8 percent of the 50 km global decline",
              abs(num(r50["india_share_of_global_decline_pct"], 0.0) - 69.794) < 5e-3,
              f"value = {num(r50['india_share_of_global_decline_pct'], 0.0):.6f} percent")
        check("Fig 3 the global decline grows with the radius",
              all(num(t13[i]["global_sfc_decline_pp"], 0.0) <=
                  num(t13[i + 1]["global_sfc_decline_pp"], 0.0)
                  for i in range(len(t13) - 1)), "non-decreasing in radius")

    if t14:
        check("Fig 3 country table covers 119 demand countries and six radii",
              len(t14) == 119 * 6, f"n = {len(t14)}")
        m = max(abs(num(r["decomposition_error_pp"], 0.0)) for r in t14)
        check("Fig 3 country decomposition identity holds in every row",
              m < 1e-8, f"max |error| = {m:.3e} pp")
        m2 = max(abs(num(r["sfc_decline_pp"], 0.0) -
                     (100.0 * (num(r["s2_sfc"], 0.0) - num(r["fix_s3_sfc"], 0.0))))
                 for r in t14)
        check("Fig 3 country decline equals the difference of the two avoidabilities",
              m2 < 1e-8, f"max |diff| = {m2:.3e} pp")
        flow = {(r['iso3'], r['radius_km'], r['variant']): r
                for r in T('si_d10_country_results.csv')}
        same = True
        for r in t14:
            key = r['iso3'], r['radius_km']
            a, b = (flow.get((*key, v)) for v in ('S2_new', 'FIX_S3'))
            if not a or not b or not (int(a['units']) == int(b['units']) == int(r['s2_units_100m']) > 0
                                      and int(a['facilities']) == int(b['facilities']) == int(r['s2_facilities'])):
                same = False
        check('Fig 3 has identical demand and facility counts in both rules', same,
              '119 countries and territories at six radii, compared against D10')

    # ---------------------------------------------------------------- Fig. 4
    t15 = T("fig4_country_case_studies.csv")
    t16 = T("s8_pv_window_two_rules.csv")
    t17 = T("s8_pv_window_flow_runs.csv")

    if t15:
        countries = sorted({r["iso3"] for r in t15})
        check("Fig 4 covers Brazil, Spain and Japan",
              countries == ["BRA", "ESP", "JPN"], f"countries = {countries}")
        rules = sorted({r["protection_rule"] for r in t15})
        check("Fig 4 reports both protection rules", len(rules) == 2, f"rules = {rules}")
        m = max(abs((1.0 - num(r["published_sfc"], 0.0)) -
                    (num(r["scarcity"], 0.0) + num(r["crowding"], 0.0)))
                for r in t15 if num(r["published_sfc"], None) is not None)
        check("Fig 4 identity 1 - sfc = scarcity + crowding holds for every country and rule",
              m < 1e-9, f"max |error| = {m:.3e}")
        esp_s2 = [r for r in t15 if r["iso3"] == "ESP" and r["protection_rule"] == "S2"]
        bra_s2 = [r for r in t15 if r["iso3"] == "BRA" and r["protection_rule"] == "S2"]
        check("Fig 4 Spain is crowding-dominated under S2 while Brazil is fully avoidable under S2",
              len(esp_s2) == 1 and num(esp_s2[0]["crowding"], 0.0) > 0.3 and
              len(bra_s2) == 1 and num(bra_s2[0]["crowding"], 0.0) == 0.0,
              "ESP crowding > 0.3 and BRA crowding = 0 under S2")

    if t16:
        windows = sorted({r["window_id"] for r in t16})
        check("Supp Fig S8 window table covers the six photovoltaic windows",
              len(windows) == 6, f"windows = {windows}")
        rules = sorted({r["capacity_rule"] for r in t16})
        check("Supp Fig S8 window table reports both capacity rules",
              len(rules) == 2, f"rules = {rules}")
        m = max(abs(num(r["added_gap_pp"], 0.0) -
                    (num(r["added_scarcity_pp"], 0.0) + num(r["added_crowding_pp"], 0.0)))
                for r in t16)
        check("Supp Fig S8 added gap equals its scarcity and crowding parts",
              m < 1e-8, f"max |error| = {m:.3e} pp")
        check("Supp Fig S8 the added gap is non-negative in every window and rule",
              all(num(r["added_gap_pp"], 0.0) >= -1e-9 for r in t16),
              "added_gap_pp >= 0")

    t16b = T("fig4_map_window_two_rules.csv")
    if t16b:
        countries = sorted({r["iso3"] for r in t16b})
        check("Fig 4 map-window table covers Brazil, Spain and Japan",
              countries == ["BRA", "ESP", "JPN"], f"countries = {countries}")
        check("Fig 4 map-window table reports both protection rules",
              len({r["protection_rule"] for r in t16b}) == 2, "S2 and FIX_S3")
        m = max(abs(num(r["facilities_classified_total"], 0.0) -
                    (num(r["facilities_fully_matched"], 0.0) +
                     num(r["facilities_crowding_only"], 0.0) +
                     num(r["facilities_any_scarcity"], 0.0)))
                for r in t16b)
        check("Fig 4 map-window facility classes sum to the window facility count",
              m < 1e-9 and all(int(r["facilities_classified_total"]) == int(r["facilities_in_window"]) for r in t16b), f"max |error| = {m:.3e}")
        m2 = max(abs(num(r["matched_unit_share"], 0.0) -
                     (num(r["matched_units"], 0.0) / num(r["units"], 1.0)))
                 for r in t16b if num(r["units"], 0.0))
        check("Fig 4 map-window matched unit share is consistent",
              m2 < 1e-12, f"max |error| = {m2:.3e}")
        jpn_fix = [r for r in t16b if r["iso3"] == "JPN" and r["protection_rule"] == "FIX_S3"]
        esp_s2 = [r for r in t16b if r["iso3"] == "ESP" and r["protection_rule"] == "S2"]
        check("Fig 4 has zero matches in the tightened Japanese window and crowding-only facilities in the Spanish S2 window",
              len(jpn_fix) == 1 and num(jpn_fix[0]["matched_units"], 1.0) == 0 and
              len(esp_s2) == 1 and num(esp_s2[0]["facilities_crowding_only"], 0.0) > 0,
              "JPN FIX_S3 matched_units = 0 and ESP S2 crowding-only > 0")

    if t17:
        check("Supp Fig S8 flow-run table covers the six windows",
              len({r["window_id"] for r in t17}) == 6 and sum(r["record_type"] == "run" for r in t17) == 24,
              f"windows = {sorted({r['window_id'] for r in t17})}")
        check("Supp Fig S8 every run reports max flow equal to the minimum cut",
              all(truthy(r["flow_equals_mincut"]) for r in t17 if r["record_type"] == "run"),
              "flow_equals_mincut")
        check("Supp Fig S8 every run reports zero flow-conservation residual",
              all(abs(num(r["conservation_max_abs"], 1.0)) < 1e-6 for r in t17),
              "conservation_max_abs < 1e-6")
        check("Supp Fig S8 the two solver implementations agree in every run",
              all(truthy(r["ortools_matches_dinic"]) for r in t17 if r["record_type"] == "run"),
              "ortools_matches_dinic")
        m = 0.0
        for r in t17:
            if r["record_type"] != "run":
                continue
            m = max(m, abs((1.0 - num(r["sfc"], 0.0)) -
                           ((1.0 - num(r["ia_over_demand"], 0.0)) + num(r["cl"], 0.0))))
        check("Supp Fig S8 identity 1 - sfc = (1 - ia) + cl holds in every run",
              m < 1e-9, f"max |error| = {m:.3e}")

    # ------------------------------------------------- cross-table consistency
    t05 = T("si_d10_country_results.csv")
    if t05 and t14:
        idx = {}
        for r in t05:
            idx[(r["iso3"], r["radius_km"], r["variant"])] = r
        m = 0.0
        for r in t14:
            a = idx.get((r["iso3"], r["radius_km"], "S2_new"))
            b = idx.get((r["iso3"], r["radius_km"], "FIX_S3"))
            if a is None or b is None:
                continue
            m = max(m, abs(num(r["s2_sfc"], 0.0) - num(a["sfc"], 0.0)))
            m = max(m, abs(num(r["fix_s3_sfc"], 0.0) - num(b["sfc"], 0.0)))
        check("Fig 3 country values reproduce the published country results table",
              m < 1e-12, f"max |diff| = {m:.3e}")
    if t05 and t10:
        idx = {}
        for r in t05:
            idx[(r["iso3"], r["radius_km"], r["variant"])] = r
        m = 0.0
        for r in t10:
            tu = 0.0
            acc = 0.0
            for k, v in idx.items():
                if k[2] == "S2_new" and k[1] == r["radius_km"]:
                    tu += num(v["units"], 0.0)
                    acc += num(v["relocated"], 0.0)
            if tu:
                m = max(m, abs(acc / tu - num(r["sfc"], 0.0)))
        check("Fig 2 global curves reproduce the published country results table",
              m < 1e-12, f"max |diff| = {m:.3e}")

    t15b = T("si_d06_pooled_results.csv")
    if t15b and t13:
        got = {(r["variant"], r["radius_km"]): r for r in t15b}
        m = 0.0
        for r in t13:
            g = got.get(("S2_new", r["radius_km"]))
            f = got.get(("FIX_S3", r["radius_km"]))
            if g is None or f is None:
                continue
            m = max(m, abs(num(r["global_sfc_s2"], 0.0) - num(g["sfc"], 0.0)))
            m = max(m, abs(num(r["global_sfc_fix_s3"], 0.0) - num(f["sfc"], 0.0)))
        check("Fig 3 global aggregates match the published pooled results table",
              m < 1e-12, f"max |diff| = {m:.3e}")

    # --------------------------------------------------------- privacy screen
    # Exact column names that must never appear: facility identifiers and any
    # geographic position of an individual facility or cell.
    banned_columns = {
        "facility_id", "source_x", "source_y", "sink_x", "sink_y",
        "x", "y", "lon", "lng", "longitude", "latitude", "lat", "lon0", "lat0",
        "longitude_window_west", "latitude_mean", "pixel_x", "pixel_y", "row", "col",
    }
    # Values that must never appear: a local drive path or a facility identifier.
    path_re = re.compile(r"[A-Za-z]:[\\/]{1,2}")
    facid_re = re.compile(r"\b(?:SOLAR|WIND)_\d+\b")
    leaks = []
    for p in sorted(tdir.glob("*.csv")):
        with p.open(encoding="utf-8", newline="") as fh:
            reader = csv.reader(fh)
            try:
                header = next(reader)
            except StopIteration:
                continue
            for h in header:
                if h.strip().lower() in banned_columns:
                    leaks.append(f"{p.name}: column {h!r}")
            for i, row in enumerate(reader, start=2):
                for j, v in enumerate(row):
                    if not v:
                        continue
                    if path_re.search(v):
                        leaks.append(f"{p.name} row {i} col {header[j] if j < len(header) else j}: local path")
                        break
                    if facid_re.search(v):
                        leaks.append(f"{p.name} row {i} col {header[j] if j < len(header) else j}: facility identifier")
                        break
                if len(leaks) > 20:
                    break
    check("no facility identifiers, coordinates or machine paths in the published tables",
          not leaks, "; ".join(leaks[:8]) if leaks else "clean")

    # -------------------------------------------------------------- reporting
    passed = sum(1 for _n, ok, _d in CHECKS if ok)
    failed = len(CHECKS) - passed
    width = max(len(n) for n, _o, _d in CHECKS)
    for name, ok, detail in CHECKS:
        status = "PASS" if ok else "FAIL"
        line = f"{status}  {name.ljust(width)}"
        if detail:
            line += f"  |  {detail}"
        print(line)
    print()
    print(f"checks: {len(CHECKS)} | PASS {passed} | FAIL {failed}")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
