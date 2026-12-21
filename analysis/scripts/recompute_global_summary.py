"""Recompute the published global summary from the published per-country tables.

This script is the reproducible part of the analysis that needs no restricted
raster. It

1. sums the published per-country Table 1 into the global Table 1 and compares
   it with the published global table (the difference must be at float
   rounding level only);
2. reports the single-technology development potential of the three nested
   scenarios S1, S2 and S3 and their contractions;
3. recomputes the SFC / IA / CL identity from the published per-country
   relocation results, for every variant and radius;
4. recomputes the demand-weighted pooled relocation rates of the published
   elasticity table and compares them with the published global rows.

usage:
    python -I scripts/recompute_global_summary.py [--data-dir data/reference] [--out out.json]
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))

from greeneco import summarize  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", default=str(HERE.parent / "data" / "reference"))
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    data = Path(args.data_dir)
    country = pd.read_parquet(data / "results" / "table1_country.parquet")
    published_global = pd.read_csv(data / "results" / "table1_global.csv")
    country_results = pd.read_csv(data / "results" / "country_results.csv")
    elasticity = pd.read_csv(data / "results" / "relocation_elasticity.csv")

    report = {}

    # 1. Global table from the per-country table.
    rebuilt = summarize.aggregate_country_table(country)
    merged = published_global.merge(
        rebuilt, on=["pa", "scenario", "tech"], suffixes=("_published", "_rebuilt"))
    diffs = {}
    for column in summarize.SUM_COLUMNS:
        a = merged[f"{column}_published"].to_numpy(dtype=np.float64)
        b = merged[f"{column}_rebuilt"].to_numpy(dtype=np.float64)
        denom = np.maximum(np.abs(a), 1.0)
        diffs[column] = dict(
            max_abs_diff=float(np.max(np.abs(a - b))),
            max_rel_diff=float(np.max(np.abs(a - b) / denom)),
        )
    report["global_table_rebuild"] = dict(
        n_rows=int(len(merged)),
        columns=diffs,
        max_rel_diff=float(max(v["max_rel_diff"] for v in diffs.values())),
        reproduced=bool(max(v["max_rel_diff"] for v in diffs.values()) < 1e-12),
    )

    # 2. Headline potentials.
    potential = summarize.headline_potential(published_global)
    report["headline_potential_pwh_per_year"] = potential
    report["contraction_percent"] = {
        k: 100.0 * v for k, v in potential.get("contraction_vs_S1", {}).items()
    }

    # 3. SFC / IA / CL identity on the published per-country results.
    decomp = summarize.decomposition_from_country_results(country_results)
    report["sfc_decomposition"] = dict(
        n_rows=decomp["n_rows"],
        max_abs_residual=decomp["max_abs_residual"],
        identity_holds=decomp["residual_within_1e_12"],
    )
    pooled = {}
    for (variant, radius), values in sorted(decomp["pooled"].items()):
        pooled[f"{variant}@{radius}km"] = dict(
            sfc=values["sfc"], ia=values["ia"], cl=values["cl"], units=values["units"],
            gap_1_minus_sfc=1.0 - values["sfc"],
            identity_residual=abs((1.0 - values["sfc"])
                                  - ((1.0 - values["ia"]) + values["cl"])),
        )
    report["pooled_rates"] = pooled

    # 4. Elasticity table cross-check (the GLOBAL rows).
    glob = elasticity[elasticity.iso3 == "GLOBAL"].copy()
    check = []
    for _, row in glob.iterrows():
        sub = country_results[(country_results.variant == row.variant)
                              & (country_results.radius_km == row.radius_km)]
        w = sub.units.to_numpy(dtype=np.float64)
        sfc = float((sub.sfc * w).sum() / w.sum())
        ia = float((sub.ia * w).sum() / w.sum())
        cl = float((sub.cl * w).sum() / w.sum())
        check.append(dict(
            variant=row.variant, radius_km=int(row.radius_km),
            published_elasticity=float(row.elasticity), recomputed_sfc=sfc,
            published_ia=float(row.ia), recomputed_ia=ia,
            published_cl=float(row.cl), recomputed_cl=cl,
            sfc_diff=abs(sfc - float(row.elasticity)),
            ia_diff=abs(ia - float(row.ia)),
            cl_diff=abs(cl - float(row.cl)),
        ))
    report["elasticity_crosscheck"] = dict(
        n_rows=len(check),
        max_sfc_diff=float(max(c["sfc_diff"] for c in check)),
        max_ia_diff=float(max(c["ia_diff"] for c in check)),
        max_cl_diff=float(max(c["cl_diff"] for c in check)),
        reproduced=bool(max(c["sfc_diff"] for c in check) < 1e-12
                        and max(c["ia_diff"] for c in check) < 1e-12
                        and max(c["cl_diff"] for c in check) < 1e-12),
    )

    text = json.dumps(report, ensure_ascii=False, indent=2)
    if args.out:
        out = Path(args.out)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(text, encoding="utf-8")
        print(f"wrote {out}")
    else:
        print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
