"""Recomputation of the published aggregates from the published per-country tables."""

from __future__ import annotations

import numpy as np
import pytest

from greeneco import summarize


def test_global_table_is_the_sum_over_countries(table1_country, table1_global):
    rebuilt = summarize.aggregate_country_table(table1_country)
    merged = table1_global.merge(rebuilt, on=["pa", "scenario", "tech"],
                                 suffixes=("_published", "_rebuilt"))
    assert len(merged) == len(table1_global)
    for column in summarize.SUM_COLUMNS:
        a = merged[f"{column}_published"].to_numpy(dtype=np.float64)
        b = merged[f"{column}_rebuilt"].to_numpy(dtype=np.float64)
        scale = np.maximum(np.abs(a), 1.0)
        assert np.max(np.abs(a - b) / scale) < 1e-12


def test_headline_potentials(table1_global):
    potential = summarize.headline_potential(table1_global)
    assert potential["BASE"] == pytest.approx(379.3581920029964, rel=1e-12)
    assert potential["P80"] == pytest.approx(304.2175766809976, rel=1e-12)
    assert potential["S3_P67_PABUF"] == pytest.approx(242.12890915239856, rel=1e-12)
    contraction = potential["contraction_vs_S1"]
    assert 100 * contraction["P80"] == pytest.approx(19.8073, abs=1e-3)
    assert 100 * contraction["S3_P67_PABUF"] == pytest.approx(36.1741, abs=1e-3)


def test_sfc_ia_cl_identity_holds_on_every_published_row(country_results):
    report = summarize.decomposition_from_country_results(country_results)
    assert report["n_rows"] == len(country_results)
    assert report["residual_within_1e_12"] is True
    assert report["max_abs_residual"] < 1e-12


def test_pooled_rates_match_the_published_elasticity_rows(country_results):
    report = summarize.decomposition_from_country_results(country_results)
    pooled = report["pooled"]
    key = ("S2_new", 50)
    assert key in pooled
    # the identity holds for the pooled rates as well
    values = pooled[key]
    assert (1.0 - values["sfc"]) == pytest.approx((1.0 - values["ia"]) + values["cl"], abs=1e-12)


def test_weighted_midrank_matches_the_ordinary_rank_for_equal_weights():
    x = np.array([1.0, 2.0, 2.0, 4.0])
    w = np.ones(4)
    ranks = summarize.weighted_midrank(x, w)
    # R_i = (W_less + 0.5 * W_equal) / W_total, which for equal weights is
    # (average rank - 0.5) / n; the constant shift does not change a Pearson
    # correlation, so the weighted rank correlation equals the ordinary one.
    expected = np.array([0.125, 0.5, 0.5, 0.875])
    assert np.allclose(ranks, expected)


def test_weighted_correlations_of_a_perfect_relation():
    x = np.array([1.0, 2.0, 3.0, 4.0])
    y = 2.0 * x + 1.0
    w = np.array([1.0, 1.0, 5.0, 2.0])
    assert summarize.weighted_pearson(x, y, w) == pytest.approx(1.0)
    assert summarize.weighted_spearman(x, y, w) == pytest.approx(1.0)
    assert summarize.weighted_pearson(x, -y, w) == pytest.approx(-1.0)


def test_pooled_rate_is_the_demand_weighted_mean():
    values = np.array([0.2, 0.8])
    weights = np.array([1.0, 3.0])
    assert summarize.pooled_rate(values, weights) == pytest.approx(0.65)
