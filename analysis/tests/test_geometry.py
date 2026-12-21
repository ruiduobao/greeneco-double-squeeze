"""The grid geometry and the exact WGS84 cell area."""

from __future__ import annotations

import math

import numpy as np
import pytest

from greeneco import geometry, grid, parameters as P


def test_grid_shape_and_registration():
    assert grid.GRID_WIDTH == 362880
    assert grid.GRID_HEIGHT == 141120
    assert math.isclose(grid.CELL_DEGREES, 360.0 / 362880, rel_tol=0, abs_tol=0)
    # centre registered: first cell centre on lon -180 and lat 80
    assert float(grid.pixel_lon(0)) == pytest.approx(-180.0, abs=1e-12)
    assert float(grid.pixel_lat(0)) == pytest.approx(80.0, abs=1e-12)
    assert float(grid.pixel_lat(grid.GRID_HEIGHT - 1)) == pytest.approx(-59.99900794, abs=1e-6)
    a, b, c, d, e, f = grid.affine()
    assert (a, b, d, e) == (grid.CELL_DEGREES, 0.0, 0.0, -grid.CELL_DEGREES)
    assert c == pytest.approx(-180.0 - grid.CELL_DEGREES / 2)
    assert f == pytest.approx(80.0 + grid.CELL_DEGREES / 2)


def test_pixel_keys_are_unique():
    keys = grid.pixel_key([0, 1, 141119], [0, 1, 362879])
    assert len(set(keys.tolist())) == 3
    assert int(keys[0]) == 0
    assert int(keys[2]) == 141119 * grid.GRID_WIDTH + 362879


@pytest.mark.parametrize("row", [0, 1, 1000, 40000, 70000, 141118, 141119])
def test_cell_area_matches_geodesic_polygon(row):
    """The analytic cell area must equal the exact geodesic area of the cell."""
    pyproj = pytest.importorskip("pyproj")
    geod = pyproj.Geod(ellps="WGS84")
    lat_top = P.GRID_ORIGIN_LAT + row * (-grid.CELL_DEGREES)
    lat_bottom = P.GRID_ORIGIN_LAT + (row + 1) * (-grid.CELL_DEGREES)
    expected = float(grid.pixel_area_m2(np.array([row]))[0])
    for col in (0, 12345, 200000, grid.GRID_WIDTH - 1):
        lon_left = P.GRID_ORIGIN_LON + col * grid.CELL_DEGREES
        lon_right = lon_left + grid.CELL_DEGREES
        lons = [lon_left, lon_right, lon_right, lon_left]
        lats = [lat_top, lat_top, lat_bottom, lat_bottom]
        area, _ = geod.polygon_area_perimeter(lons, lats)
        assert abs(abs(area) - expected) / abs(area) < 1e-9


def test_cell_area_scale_and_latitude_dependence():
    equator_row = 80.0 / grid.CELL_DEGREES
    a_eq = float(grid.pixel_area_m2(np.array([equator_row]))[0])
    a_pole = float(grid.pixel_area_m2(np.array([0]))[0])
    a_south = float(grid.pixel_area_m2(np.array([grid.GRID_HEIGHT - 1]))[0])
    assert a_eq > a_pole and a_eq > a_south
    # the cell is about 110 m across at the equator
    assert math.sqrt(a_eq) == pytest.approx(110.07, abs=0.1)
    # a spherical approximation would be visibly wrong
    assert abs(a_pole / a_eq - 1.0) > 0.05


def test_grid_total_area_is_within_a_tenth_of_a_percent_of_a_spherical_reference():
    total = float(grid.pixel_area_m2(np.arange(grid.GRID_HEIGHT, dtype=np.float64)).sum())
    total *= grid.GRID_WIDTH
    lat_top = P.GRID_ORIGIN_LAT
    lat_bottom = P.GRID_ORIGIN_LAT + grid.GRID_HEIGHT * (-grid.CELL_DEGREES)
    r = P.EARTH_RADIUS_KM * 1000.0
    reference = r ** 2 * 2 * math.pi * (
        math.sin(math.radians(lat_top)) - math.sin(math.radians(lat_bottom)))
    assert abs(total - reference) / reference < 1e-3
    # the grid covers 80 degrees north to 60 degrees south
    assert total / 1e12 == pytest.approx(471.74, abs=0.5)


def test_haversine_against_known_distances():
    # one degree of latitude at the equator
    d = geometry.haversine_km(0.0, 0.0, 1.0, 0.0)
    assert d == pytest.approx(111.19, abs=0.2)
    # Greenwich to Paris, about 343.5 km
    d = geometry.haversine_km(48.8566, 2.3522, 51.5007, -0.1246)
    assert d == pytest.approx(343.5, abs=1.0)
    assert geometry.haversine_km(10.0, 20.0, 10.0, 20.0) == pytest.approx(0.0, abs=1e-9)


def test_chord_conversion_round_trip():
    for km in (0.0, 1.0, 50.0, 100.0):
        chord = geometry.km_to_chord(km)
        assert float(geometry.chord_to_km(chord)) == pytest.approx(km, abs=1e-9)
    # a chord of the unit sphere corresponds to a great-circle distance
    points = geometry.unit_sphere_xyz([0.0, 1.0], [0.0, 0.0])
    chord = float(np.linalg.norm(points[0] - points[1]))
    assert float(geometry.chord_to_km(chord)) == pytest.approx(111.19, abs=0.2)


def test_geodesic_area_of_a_band():
    """The area of a one degree band must match the spherical reference."""
    area = geometry.geodesic_area_m2(1.0, 0.0, 0.0, 1.0)
    r = P.EARTH_RADIUS_KM * 1000.0
    reference = r ** 2 * math.radians(1.0) * (
        math.sin(math.radians(1.0)) - math.sin(math.radians(0.0)))
    assert area == pytest.approx(reference, rel=1e-2)


def test_geodesic_band_equals_the_sum_of_its_cells():
    """The analytic band area must equal the sum of the analytic cell areas."""
    row0 = int(np.ceil((80.0 - 10.0) / grid.CELL_DEGREES))
    row1 = row0 + 100
    lat_top = P.GRID_ORIGIN_LAT - row0 * grid.CELL_DEGREES
    lat_bottom = P.GRID_ORIGIN_LAT - (row1 + 1) * grid.CELL_DEGREES
    per_row = grid.pixel_area_m2(np.arange(row0, row1 + 1, dtype=np.float64))
    n_columns = int(round(1.0 / grid.CELL_DEGREES))
    band = geometry.geodesic_area_m2(lat_top, lat_bottom, 0.0, 1.0)
    assert per_row.sum() * n_columns == pytest.approx(band, rel=1e-6)
