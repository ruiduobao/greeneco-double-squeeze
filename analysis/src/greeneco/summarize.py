"""Aggregation of published per-country tables and recomputation of headline numbers.

This module is the part of the analysis that can be reproduced from published
aggregate data alone, with no restricted raster. It provides

* :func:`aggregate_country_table` - rebuild the global Table 1 from the
  published per-country table (exact: the global table is the sum over
  countries);
* :func:`headline_potential` - the single-technology development potential of
  the three nested scenarios and their contractions;
* :func:`decomposition_from_country_results` - the SFC / IA / CL identity
  recomputed from the published per-country relocation results;
* :func:`pooled_rate` and :func:`weighted_correlations` - the demand-weighted
  pooling and correlation definitions of the December 2026 experiment 1.

The "public" data used here are the frozen result tables shipped in
``data/reference/results``. They are research outputs, not raw data; their
redistribution terms are stated in ``data/reference/README.md``.
"""

from __future__ import annotations

import numpy as np

__all__ = [
    "aggregate_country_table",
    "headline_potential",
    "decomposition_from_country_results",
    "pooled_rate",
    "weighted_pearson",
    "weighted_midrank",
    "weighted_spearman",
]

#: Columns that are summed when the per-country table is aggregated.
SUM_COLUMNS = ("cells", "area_km2", "compatible_area_km2", "compatible_energy_kwh",
               "carbon_area_km2", "biodiv_area_km2")


def aggregate_country_table(country_table, keys=("pa", "scenario", "tech")):
    """Sum the per-country table over countries.

    Parameters
    ----------
    country_table : pandas.DataFrame
        Columns ``pa``, ``scenario``, ``tech`` plus the columns of
        :data:`SUM_COLUMNS`.
    keys : tuple
        Grouping keys.

    Returns
    -------
    pandas.DataFrame with the grouped keys and the summed columns.
    """
    missing = [c for c in (*keys, *SUM_COLUMNS) if c not in country_table.columns]
    if missing:
        raise KeyError(f"missing columns in the country table: {missing}")
    grouped = country_table.groupby(list(keys), as_index=False, dropna=False)
    return grouped[list(SUM_COLUMNS)].sum()


def headline_potential(global_table, pa="new", tech="union_single_tech"):
    """Single-technology development potential of each scenario, in PWh/yr.

    The potential of a scenario is the compatible energy of its cells, i.e. the
    energy after discounting by the strict buildable fraction ``f``.
    """
    sub = global_table[(global_table.pa == pa) & (global_table.tech == tech)]
    out = {}
    for _, row in sub.iterrows():
        out[row.scenario] = float(row.compatible_energy_kwh) / 1e12
    if "BASE" in out:
        base = out["BASE"]
        out = {k: v for k, v in out.items()}
        out["contraction_vs_S1"] = {
            k: (base - v) / base for k, v in out.items() if k != "BASE"
        }
    return out


def decomposition_from_country_results(country_results, variants=None, radii=None):
    """Recompute the SFC / IA / CL identity from the published relocation table.

    For every country, variant and radius the identity

    .. math:: 1 - \\mathrm{SFC} = (1 - \\mathrm{IA}) + \\mathrm{CL}

    must hold exactly. The function returns the maximum absolute residual and
    the demand-weighted pooled rates.
    """
    df = country_results
    if variants is not None:
        df = df[df.variant.isin(list(variants))]
    if radii is not None:
        df = df[df.radius_km.isin(list(radii))]
    df = df.dropna(subset=["sfc", "ia"])
    residual = np.abs((1.0 - df.sfc) - ((1.0 - df.ia) + df.cl))
    weights = df.units.to_numpy(dtype=np.float64)
    pooled = {}
    for (variant, radius), grp in df.groupby(["variant", "radius_km"]):
        w = grp.units.to_numpy(dtype=np.float64)
        pooled[(variant, int(radius))] = dict(
            sfc=float((grp.sfc * w).sum() / w.sum()),
            ia=float((grp.ia * w).sum() / w.sum()),
            cl=float((grp.cl * w).sum() / w.sum()),
            units=float(w.sum()),
        )
    return dict(max_abs_residual=float(residual.max()) if residual.size else 0.0,
                n_rows=int(len(df)), pooled=pooled,
                residual_within_1e_12=bool(residual.size == 0 or residual.max() < 1e-12),
                weights=weights)


def pooled_rate(values, weights):
    """Demand-weighted mean of ``values`` with ``weights``."""
    values = np.asarray(values, dtype=np.float64)
    weights = np.asarray(weights, dtype=np.float64)
    total = weights.sum()
    return float((values * weights).sum() / total) if total else float("nan")


def weighted_pearson(x, y, w):
    """Weighted Pearson correlation."""
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    mx = (x * w).sum() / w.sum()
    my = (y * w).sum() / w.sum()
    cov = (w * (x - mx) * (y - my)).sum()
    vx = (w * (x - mx) ** 2).sum()
    vy = (w * (y - my) ** 2).sum()
    if vx <= 0 or vy <= 0:
        return float("nan")
    return float(cov / np.sqrt(vx * vy))


def weighted_midrank(x, w):
    """Weighted mid-rank of each observation.

    ``R_i = (W_less + 0.5 * W_equal) / W_total`` where ``W_less`` is the total
    weight strictly below ``x_i`` and ``W_equal`` the total weight tied at
    ``x_i``. Tied observations receive the same rank. With equal weights this
    is ``(rankdata(x, method="average") - 0.5) / n``; the constant shift does
    not change a Pearson correlation, so the weighted rank correlation reduces
    to the ordinary Spearman correlation for equal weights.
    """
    x = np.asarray(x, dtype=np.float64)
    w = np.asarray(w, dtype=np.float64)
    total = w.sum()
    order = np.argsort(x, kind="stable")
    ranks = np.empty(x.size, dtype=np.float64)
    i = 0
    while i < x.size:
        j = i
        while j + 1 < x.size and x[order[j + 1]] == x[order[i]]:
            j += 1
        group = order[i:j + 1]
        less = w[order[:i]].sum()
        equal = w[group].sum()
        ranks[group] = (less + 0.5 * equal) / total
        i = j + 1
    return ranks


def weighted_spearman(x, y, w):
    """Weighted rank correlation (weighted mid-rank Pearson)."""
    rx = weighted_midrank(x, w)
    ry = weighted_midrank(y, w)
    return weighted_pearson(rx, ry, w)
