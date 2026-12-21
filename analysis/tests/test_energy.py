"""The frozen energy model and its dimensional consistency."""

from __future__ import annotations

import numpy as np
import pytest

from greeneco import energy, grid, parameters as P


def test_constants_match_the_manuscript_formula():
    assert P.PV_K == pytest.approx(365.0 * 5.0 / 1000.0, abs=0.0)
    assert P.WIND_K == pytest.approx(8760.0 * 1.5 / 1000.0, abs=0.0)
    assert energy.PV_K == pytest.approx(1.825, abs=1e-12)
    assert energy.WIND_K == pytest.approx(13.14, abs=1e-12)


def test_dimensional_statement_of_the_capacity_densities():
    # 5.0 MWp/km^2 is 5.0e-3 kWp/m^2, so one square metre carries
    # PVOUT * 365 * 5.0e-3 kWh per year.
    assert 5.0 * 1e-3 * 365.0 == pytest.approx(P.PV_K, abs=1e-12)
    # 1.5 MW/km^2 is 1.5e-6 MW/m^2, so one square metre carries
    # CF * 8760 * 1.5e-6 * 1000 kWh per year.
    assert 1.5e-6 * 8760.0 * 1000.0 == pytest.approx(P.WIND_K, abs=1e-12)


def test_cell_energy_is_the_maximum_of_the_two_technologies():
    area = 10000.0
    pv = energy.pv_energy_kwh(5.0, area)
    wd = energy.wind_energy_kwh(0.35, area)
    assert pv == pytest.approx(5.0 * 1.825 * area)
    assert wd == pytest.approx(0.35 * 13.14 * area)
    both = energy.cell_energy_kwh(5.0, 0.35, area)
    assert both == pytest.approx(max(pv, wd))


def test_masks_zero_the_inadmissible_technology():
    area = 10000.0
    both = energy.cell_energy_kwh(5.0, 0.35, area,
                                  pv_mask=[True, False], wind_mask=[False, True])
    assert both[0] == pytest.approx(energy.pv_energy_kwh(5.0, area))
    assert both[1] == pytest.approx(energy.wind_energy_kwh(0.35, area))


def test_compatible_energy_applies_the_buildable_fraction():
    assert energy.compatible_energy_kwh(100.0, 0.3) == pytest.approx(30.0)


def test_published_energy_density_is_consistent_with_the_constants(table1_global):
    """The published global table must be compatible with the frozen constants.

    The published S1 baseline carries a mean energy density over the
    compatible area. Dividing it by the constant and by the buildable fraction
    bound gives the mean resource value, which must exceed the admissibility
    threshold.
    """
    base = table1_global[(table1_global.pa == "new")
                         & (table1_global.scenario == "BASE")]
    pv = base[base.tech == "pv"].iloc[0]
    area_m2 = float(pv.compatible_area_km2) * 1e6
    density = float(pv.compatible_energy_kwh) / area_m2
    implied = density / P.PV_K
    assert implied > P.PV_MIN_PVOUT
    assert 1.0 < implied < 20.0

    wd = base[base.tech == "wind"].iloc[0]
    area_m2 = float(wd.compatible_area_km2) * 1e6
    density = float(wd.compatible_energy_kwh) / area_m2
    implied_cf = density / P.WIND_K
    assert implied_cf > P.WIND_MIN_CF
    assert implied_cf < 1.0


def test_area_and_energy_use_the_same_cell_size():
    area = grid.pixel_area_m2(np.array([80640]))[0]     # the equator row
    e = energy.pv_energy_kwh(5.0, area)
    # a 110 m cell at 5 kWh/kWp/day and 5 MWp/km^2 gives 9.125 kWh per m^2
    assert e == pytest.approx(9.125 * area, rel=1e-12)
    assert float(area) == pytest.approx(12114.47, abs=0.5)
