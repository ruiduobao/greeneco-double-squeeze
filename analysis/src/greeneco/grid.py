"""The global analysis grid: shape, registration and pixel identifiers.

The grid is a regular latitude/longitude raster on WGS84 with a cell size of
1/1008 degree in both directions. It is *centre registered*: the centre of the
first cell sits exactly on longitude -180 and latitude 80, and the last row of
centres sits at latitude -59.99900794 (the grid covers 80 degrees north to 60
degrees south).

All downstream stages address a cell by its integer ``(row, col)`` pair, and
convert it to a longitude/latitude pair with the same analytic constant. This is
why the origin offset between the analytic grid and the origin stored in the
product rasters (about 2e-10 degrees, that is 2e-5 m) has no effect on any
distance: source and sink positions always use the same convention.
"""

from __future__ import annotations

import numpy as np

from . import parameters as P

__all__ = [
    "GRID_WIDTH",
    "GRID_HEIGHT",
    "CELL_DEGREES",
    "pixel_lon",
    "pixel_lat",
    "pixel_lonlat",
    "pixel_area_m2",
    "pixel_key",
    "grid_box",
    "affine",
]

GRID_WIDTH = P.GRID_WIDTH
GRID_HEIGHT = P.GRID_HEIGHT
CELL_DEGREES = P.CELL_DEGREES


def pixel_lon(col):
    """Longitude of a cell centre, in degrees."""
    return -180.0 + np.asarray(col, dtype=np.float64) * CELL_DEGREES


def pixel_lat(row):
    """Latitude of a cell centre, in degrees."""
    return 80.0 - np.asarray(row, dtype=np.float64) * CELL_DEGREES


def pixel_lonlat(row, col):
    """Return ``(lon, lat)`` of one or more cell centres."""
    return pixel_lon(col), pixel_lat(row)


def affine():
    """The six-element affine transform of the grid, in the order used by rasterio.

    Returns ``(a, b, c, d, e, f)`` with the upper-left corner at
    ``(c, f)`` and negative ``e`` because rows run north to south.
    """
    return (CELL_DEGREES, 0.0, P.GRID_ORIGIN_LON,
            0.0, -CELL_DEGREES, P.GRID_ORIGIN_LAT)


def pixel_area_m2(rows):
    """Exact area of one grid cell, in square metres, for each row index.

    This is the exact area of the WGS84 ellipsoidal zone between the two parallel
    edges of the row, restricted to the longitude width of one cell:

    .. math::

        A = \\Delta\\lambda \\int_{\\phi_1}^{\\phi_2}
            \\frac{a^2 (1-e^2)}{(1-e^2\\sin^2\\phi)^2}\\cos\\phi\\, d\\phi

    evaluated in closed form. The equatorial cell is about 110.44 m by
    109.70 m. With a mean radius of 6371.0088 km the spherical approximation
    overstates area by 0.45% at the equator and understates it by 0.85% at 80 N.
    """
    rows = np.asarray(rows, dtype=np.float64)
    f = P.WGS84_FLATTENING
    e2 = f * (2.0 - f)
    e = np.sqrt(e2)
    a = P.WGS84_SEMI_MAJOR_M

    def zone_integral(phi):
        s = np.sin(phi)
        return a ** 2 * (1.0 - e2) / 2.0 * (s / (1.0 - e2 * s * s) + np.arctanh(e * s) / e)

    lat_top = np.deg2rad(P.GRID_ORIGIN_LAT + rows * (-CELL_DEGREES))
    lat_bottom = np.deg2rad(P.GRID_ORIGIN_LAT + (rows + 1) * (-CELL_DEGREES))
    return np.abs(np.deg2rad(CELL_DEGREES) * (zone_integral(lat_bottom) - zone_integral(lat_top)))


def pixel_key(row, col):
    """Compact integer identifier of a cell, unique over the whole grid."""
    return np.asarray(row, dtype=np.int64) * GRID_WIDTH + np.asarray(col, dtype=np.int64)


def grid_box(lat_min, lat_max, lon_min, lon_max):
    """Inclusive ``(row_min, row_max, col_min, col_max)`` of the cells whose centres
    fall inside the given geographic window.

    The bounds are clipped to the grid. A window that contains no cell centre
    yields an empty range, which the callers must handle.
    """
    row_max = int(np.floor((80.0 - lat_min) / CELL_DEGREES))
    row_min = int(np.ceil((80.0 - lat_max) / CELL_DEGREES))
    col_min = int(np.ceil((lon_min + 180.0) / CELL_DEGREES))
    col_max = int(np.floor((lon_max + 180.0) / CELL_DEGREES))
    row_min = max(row_min, 0)
    row_max = min(row_max, GRID_HEIGHT - 1)
    col_min = max(col_min, 0)
    col_max = min(col_max, GRID_WIDTH - 1)
    if row_min > row_max or col_min > col_max:
        return 0, -1, 0, -1
    return row_min, row_max, col_min, col_max
