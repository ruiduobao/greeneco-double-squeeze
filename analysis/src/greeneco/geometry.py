"""Distances on the WGS84 ellipsoid and on the unit sphere.

Two distance notions are used by the pipeline and they are deliberately different:

* **Relocation distances** (how far a facility moves) use the great-circle
  (haversine) distance on a sphere of radius ``EARTH_RADIUS_KM = 6371.0088 km``.
  This is the distance that enters the min-cost max-flow objective and every
  reported distance statistic.
* **Cell areas** use the exact WGS84 ellipsoidal zone area
  (:func:`greeneco.grid.pixel_area_m2`).

The candidate search itself uses a KD-tree on unit-sphere coordinates, i.e. the
same great-circle metric, and converts the chord length back to kilometres.
"""

from __future__ import annotations

import math

import numpy as np

from . import parameters as P

__all__ = [
    "haversine_km",
    "unit_sphere_xyz",
    "chord_to_km",
    "km_to_chord",
    "geodesic_area_m2",
]


def haversine_km(lat1, lon1, lat2, lon2):
    """Great-circle distance in kilometres between two points given in degrees."""
    p1 = np.deg2rad(np.asarray(lat1, dtype=np.float64))
    p2 = np.deg2rad(np.asarray(lat2, dtype=np.float64))
    dlon = np.deg2rad(np.asarray(lon2, dtype=np.float64) - np.asarray(lon1, dtype=np.float64))
    a = np.sin((p2 - p1) / 2.0) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dlon / 2.0) ** 2
    return 2.0 * P.EARTH_RADIUS_KM * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))


def unit_sphere_xyz(lon, lat):
    """Cartesian coordinates on the unit sphere, one row per point.

    The KD-tree of the candidate search is built on these coordinates, so the
    chord length between two points is ``2 sin(theta/2)`` with ``theta`` the
    central angle.
    """
    lon = np.deg2rad(np.asarray(lon, dtype=np.float64))
    lat = np.deg2rad(np.asarray(lat, dtype=np.float64))
    cl = np.cos(lat)
    return np.column_stack((cl * np.cos(lon), cl * np.sin(lon), np.sin(lat)))


def chord_to_km(chord):
    """Convert a chord length on the unit sphere to a great-circle distance in km."""
    return 2.0 * P.EARTH_RADIUS_KM * np.arcsin(
        np.clip(np.asarray(chord, dtype=np.float64) / 2.0, 0.0, 1.0)
    )


def km_to_chord(distance_km):
    """Convert a great-circle distance in km to a chord length on the unit sphere."""
    return 2.0 * math.sin(float(distance_km) / (2.0 * P.EARTH_RADIUS_KM))


def geodesic_area_m2(lat_top, lat_bottom, lon_left, lon_right):
    """Exact area of a WGS84 ellipsoidal quadrilateral between two parallels.

    The area of the zone between the two parallels is evaluated in closed form
    and multiplied by the longitude width. This is the same integral that
    :func:`greeneco.grid.pixel_area_m2` evaluates for one cell, generalised to
    an arbitrary window.
    """
    f = P.WGS84_FLATTENING
    e2 = f * (2.0 - f)
    e = np.sqrt(e2)
    a = P.WGS84_SEMI_MAJOR_M

    def zone_integral(phi):
        s = np.sin(phi)
        return a ** 2 * (1.0 - e2) / 2.0 * (s / (1.0 - e2 * s * s) + np.arctanh(e * s) / e)

    phi_top = np.deg2rad(lat_top)
    phi_bottom = np.deg2rad(lat_bottom)
    return float(
        np.abs(np.deg2rad(lon_right - lon_left)
               * (zone_integral(phi_bottom) - zone_integral(phi_top)))
    )
