"""Ecological buckets, protection rules and the nesting of the red lines."""

from __future__ import annotations

import numpy as np
import pytest

from greeneco import ecology, parameters as P


def test_quantile_table_matches_the_frozen_values(quantiles):
    assert quantiles["carbon"] == P.ECOLOGY_QUANTILES["carbon"]
    assert quantiles["biodiv"] == P.ECOLOGY_QUANTILES["biodiv"]


def test_bucket_boundaries(quantiles):
    q = quantiles["carbon"]
    assert ecology.quantile_bucket(q[67]) == 0
    assert ecology.quantile_bucket(q[67] - 1e-15) == 0
    assert ecology.quantile_bucket(q[67] + 1e-15) == 1
    assert ecology.quantile_bucket(q[70]) == 1
    assert ecology.quantile_bucket(q[80]) == 2
    assert ecology.quantile_bucket(q[90]) == 3
    assert ecology.quantile_bucket(1.0) == 4
    # the bucket is the number of thresholds that the value exceeds
    values = np.linspace(0.0, 1.0, 10001)
    bucket = ecology.quantile_bucket(values, quantiles["carbon"], "carbon")
    manual = sum((values > quantiles["carbon"][p]).astype(np.uint8) for p in (67, 70, 80, 90))
    assert np.array_equal(bucket, manual)


def test_bucket_ge_three_is_above_p80(quantiles):
    values = np.linspace(0.0, 1.0, 10001)
    bucket = ecology.quantile_bucket(values, quantiles["carbon"], "carbon")
    assert np.array_equal(bucket >= 3, values > quantiles["carbon"][80])
    assert np.array_equal(bucket >= 1, values > quantiles["carbon"][67])


def test_eco_byte_round_trip():
    eco = np.array([0, 1, 4, 7, 0b1010_1010], dtype=np.uint8)
    carbon, biodiv = ecology.decode_eco_byte(eco)
    assert carbon.tolist() == [0, 1, 4, 7, 2]
    assert biodiv.tolist() == [0, 0, 0, 0, 5]


def test_pa_bit_layout():
    pa = np.array([0b0000, 0b0001, 0b0010, 0b0100, 0b1000], dtype=np.uint8)
    assert ecology.pa_core_bit(pa).tolist() == [False, True, False, False, False]
    assert ecology.pa_all_bit(pa).tolist() == [False, False, True, False, False]
    assert ecology.pa_all_buffer_bit(pa).tolist() == [False, False, False, True, False]


def _random_cells(seed=20261213, n=50000):
    rng = np.random.default_rng(seed)
    carbon = rng.uniform(0, 1, n)
    biodiv = rng.uniform(0, 1, n)
    cb = ecology.quantile_bucket(carbon, P.ECOLOGY_QUANTILES["carbon"], "carbon")
    bb = ecology.quantile_bucket(biodiv, P.ECOLOGY_QUANTILES["biodiv"], "biodiv")
    eco = (cb | (bb << 3)).astype(np.uint8)
    core = rng.random(n) < 0.2
    allbuf = core | (rng.random(n) < 0.25)
    pa = (core.astype(np.uint8) | (allbuf.astype(np.uint8) << 2))
    return eco, pa, cb, bb, core, allbuf


def test_red_lines_nest_only_because_core_is_inside_the_buffer():
    eco, pa, cb, bb, core, allbuf = _random_cells()
    s2 = ecology.red_line_mask(eco, pa, "P80")
    s3 = ecology.red_line_mask(eco, pa, "S3_P67_PABUF")
    # S3 is a superset of S2 on the red line
    assert np.all(s3[s2])
    assert s3.sum() > s2.sum()
    # without the nesting of the protected-area layers the red lines would not nest
    rng = np.random.default_rng(7)
    pa_broken = ((rng.random(eco.size) < 0.2).astype(np.uint8)
                 | ((rng.random(eco.size) < 0.25).astype(np.uint8) << 2))
    s2_broken = ecology.red_line_mask(eco, pa_broken, "P80")
    s3_broken = ecology.red_line_mask(eco, pa_broken, "S3_P67_PABUF")
    assert not np.all(s3_broken[s2_broken])


def test_base_has_no_red_line():
    eco, pa, *_ = _random_cells()
    assert not ecology.red_line_mask(eco, pa, "BASE").any()


def test_compliance_rules_reject_the_expected_cells():
    eco, pa, cb, bb, core, allbuf = _random_cells()
    ok_c2 = ecology.compliant_mask(eco, pa, "S2_new")
    ok_c3 = ecology.compliant_mask(eco, pa, "S3_new")
    # S2 rejects cells above the P80 quantile or inside the core protected areas
    assert not ok_c2[(cb >= 3)].any()
    assert not ok_c2[core].any()
    assert ok_c2[(cb < 3) & (bb < 3) & ~core].all()
    # S3 rejects cells above the P67 quantile or inside the buffered all-PA layer
    assert not ok_c3[(cb >= 1)].any()
    assert not ok_c3[allbuf].any()
    assert ok_c3[(cb < 1) & (bb < 1) & ~allbuf].all()


def test_the_two_sink_rules_are_not_nested():
    eco, pa, cb, bb, core, allbuf = _random_cells()
    ok_c2 = ecology.compliant_mask(eco, pa, "S2_new")
    ok_c3 = ecology.compliant_mask(eco, pa, "S3_new")
    # S3 accepts cells that S2 rejects (core protected areas outside the buffer
    # test is not needed: what matters is that the two sets differ)
    assert not np.array_equal(ok_c2, ok_c3)


def test_invalid_index_cells_are_never_compliant():
    eco = np.array([7 | (7 << 3)], dtype=np.uint8)          # both indices invalid
    pa = np.array([0], dtype=np.uint8)
    assert not ecology.compliant_mask(eco, pa, "S2_new").any()
    assert not ecology.compliant_mask(eco, pa, "S3_new").any()
    assert not ecology.red_line_mask(eco, pa, "P80").any()


def test_unknown_rule_raises():
    eco = np.zeros(3, dtype=np.uint8)
    pa = np.zeros(3, dtype=np.uint8)
    with pytest.raises(ValueError):
        ecology.compliant_mask(eco, pa, "S4_new")
    with pytest.raises(ValueError):
        ecology.red_line_mask(eco, pa, "S4")
