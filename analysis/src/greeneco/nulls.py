"""Building blocks of the N1 and N2 null models.

The null models answer the question: *would the observed relocation rates also
be obtained if the conflict facilities had been placed at random?*

N1 (independent placement)
    Every real conflict facility is replaced by a random red-line cell of the
    same country, the same technology, the same strict land status and the same
    country-specific resource tercile. Cells are drawn with probability
    proportional to their area, without replacement inside a replicate.
    Demand is inherited from the real facility; the source energy is the energy
    of the random cell.

N2 (clustered placement)
    The real facilities are linked into clusters by single linkage with a 2 km
    threshold between centroids. Each cluster is moved rigidly so that its
    anchor lands on an N1 draw; the move is accepted only when every member
    lands on a red-line cell of its own technology in the same country. Up to 50
    tries are made per cluster, otherwise the members fall back to N1 draws.
    The share of facilities placed by accepted cluster moves is reported.

This module implements the *pure* parts: the clustering, the area-proportional
sampling without replacement, and the acceptance test of a rigid move. The
raster plumbing stays in the caller.
"""

from __future__ import annotations

import numpy as np
from scipy.sparse.csgraph import connected_components

from . import parameters as P
from .geometry import haversine_km

__all__ = [
    "cluster_by_linkage",
    "area_proportional_sample",
    "rigid_cluster_move",
    "tercile_of",
]


def cluster_by_linkage(lon, lat, threshold_km=P.NULL_CLUSTER_LINKAGE_KM):
    """Single-linkage clusters of points with a distance threshold.

    Parameters
    ----------
    lon, lat : ndarray
        Centroid coordinates in degrees.
    threshold_km : float
        Maximum link distance.

    Returns
    -------
    labels : ndarray of int
        Cluster label of every point.
    """
    lon = np.asarray(lon, dtype=np.float64)
    lat = np.asarray(lat, dtype=np.float64)
    n = lon.size
    if n == 0:
        return np.zeros(0, np.int64)
    if n == 1:
        return np.zeros(1, np.int64)
    # Distance matrix of the (small) cohort; the null models run per country.
    d = haversine_km(lat[:, None], lon[:, None], lat[None, :], lon[None, :])
    adjacency = (d <= threshold_km).astype(np.int8)
    n_comp, labels = connected_components(adjacency, directed=False)
    return labels.astype(np.int64)


def area_proportional_sample(weights, size, rng):
    """Draw ``size`` indices without replacement, with probability proportional
    to ``weights``.

    The exact sequential (Efraimidis-Spirakis) scheme is used: the key of every
    cell is ``u^(1/w)`` with ``u`` uniform, and the cells with the largest keys
    are taken. This is unbiased and reproducible under a seeded generator.
    """
    weights = np.asarray(weights, dtype=np.float64)
    if weights.sum() <= 0:
        raise ValueError("weights must have a positive sum")
    u = rng.random(weights.size)
    with np.errstate(divide="ignore"):
        keys = np.log(u) / np.log(weights)
    keys[~np.isfinite(keys)] = -np.inf
    take = min(int(size), weights.size)
    return np.argsort(keys)[-take:][::-1]


def rigid_cluster_move(anchor_lon, anchor_lat, offsets_km, candidate_lon, candidate_lat):
    """Acceptance test of a rigid cluster move.

    The cluster is translated so that its anchor lands on a candidate cell; the
    offsets of the members (east/north in kilometres) are kept. The move is
    accepted when every member lands inside the given set of allowed cells.

    Parameters
    ----------
    anchor_lon, anchor_lat : float
        Centroid of the anchor facility.
    offsets_km : ndarray of shape (n_members, 2)
        East and north offsets of every member relative to the anchor, in km.
    candidate_lon, candidate_lat : ndarray
        Coordinates of the cells the members are allowed to land on.

    Returns
    -------
    (accepted, member_lon, member_lat)
    """
    offsets_km = np.asarray(offsets_km, dtype=np.float64)
    if candidate_lon.size == 0:
        return False, np.empty(0), np.empty(0)
    # Convert the kilometre offsets to degree offsets at the anchor latitude.
    cos_lat = max(float(np.cos(np.deg2rad(anchor_lat))), 1e-6)
    member_lon = anchor_lon + offsets_km[:, 0] / (111.320 * cos_lat)
    member_lat = anchor_lat + offsets_km[:, 1] / 110.574
    # A member is accepted when its landing point coincides with an allowed cell.
    for lon, lat in zip(member_lon, member_lat):
        d = haversine_km(lat, lon, candidate_lat, candidate_lon)
        if d.min() > 1e-3:
            return False, member_lon, member_lat
    return True, member_lon, member_lat


def tercile_of(values, edges):
    """Assign a value to one of three terciles defined by ``edges``.

    ``edges`` holds the two cut points; values below the first cut are in
    tercile 0, values between the cuts in tercile 1 and values above the second
    cut in tercile 2.
    """
    values = np.asarray(values, dtype=np.float64)
    out = np.zeros(values.size, np.int64)
    out[values > edges[0]] = 1
    out[values > edges[1]] = 2
    return out
