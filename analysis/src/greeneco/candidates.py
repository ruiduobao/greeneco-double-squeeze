"""Complete candidate neighbourhoods for the relocation search.

A *candidate* of a facility is a compliant sink cell that

1. carries the same technology as the facility,
2. lies within the search radius,
3. delivers at least ``ENERGY_KEEP = 0.80`` of the mean single-pixel energy of
   the facility's footprint (a per-cell criterion, not a condition on the
   total facility energy),
4. is not the cell the facility itself stands on.

Two retrieval modes are provided.

``complete_neighbourhood``
    Returns **every** candidate of every facility, with no truncation. This is
    what the December 2026 restructuring experiments use, because they need the
    exact number of candidates per facility (the independent availability) and
    the exact candidate graph.

``nearest_valid``
    Returns the ``need[i]`` nearest candidates of each facility, with ties at
    the cut fully included. This is the mode of the global Stage 1 engine,
    where the candidate lists are truncated for memory and the flow value is
    certified by the residual-graph certificate of :mod:`greeneco.flow`.

Both modes use a KD-tree on unit-sphere coordinates, i.e. the great-circle
metric that also defines the relocation distances.
"""

from __future__ import annotations

import numpy as np
from scipy.spatial import cKDTree

from . import parameters as P
from .geometry import chord_to_km, km_to_chord, unit_sphere_xyz

__all__ = ["SinkIndex", "complete_neighbourhood", "nearest_valid"]


class SinkIndex:
    """KD-tree over the compliant sinks of one technology.

    Parameters
    ----------
    lon, lat : ndarray
        Coordinates of the sinks.
    row, col : ndarray
        Grid indices of the sinks, used as deterministic tie breakers.
    pool_idx : ndarray
        Identifier of each sink in the caller's arrays (for example a global
        cell key). The sink is unique over the whole pool, which is what makes
        the "one cell, one facility" rule of the flow model meaningful.
    """

    def __init__(self, lon, lat, row, col, pool_idx):
        self.lon = np.asarray(lon, np.float64)
        self.lat = np.asarray(lat, np.float64)
        self.row = np.asarray(row, np.int64)
        self.col = np.asarray(col, np.int64)
        self.pool_idx = np.asarray(pool_idx, np.int64)
        self.n = self.lon.size
        self.tree = cKDTree(unit_sphere_xyz(self.lon, self.lat)) if self.n else None

    def query_ball(self, lon, lat, radius_km):
        """Indices of the sinks within ``radius_km`` of one point."""
        if self.tree is None or self.n == 0:
            return np.empty(0, np.int64)
        point = unit_sphere_xyz(np.array([lon]), np.array([lat]))[0]
        reach = km_to_chord(radius_km) * (1.0 + 1e-9) + 1e-12
        loc = np.asarray(self.tree.query_ball_point(point, reach, workers=1,
                                                    return_sorted=False), np.int64)
        if loc.size == 0:
            return loc
        chords = np.sqrt(((unit_sphere_xyz(self.lon[loc], self.lat[loc]) - point) ** 2).sum(1))
        keep = chord_to_km(chords) <= radius_km + 1e-9
        return loc[keep]


def complete_neighbourhood(index, src_lon, src_lat, radius_km, valid_fn):
    """Every candidate of every facility.

    Parameters
    ----------
    index : SinkIndex
        The sinks of one technology.
    src_lon, src_lat : ndarray
        Coordinates of the facilities.
    radius_km : float
        Search radius.
    valid_fn : callable
        ``valid_fn(i, positions)`` returns a boolean mask over the candidate
        positions of facility ``i``. It carries the energy floor and the
        "not the facility's own cell" rule.

    Returns
    -------
    (positions, distances) lists, one entry per facility. ``positions`` holds
    indices into ``index``.
    """
    positions, distances = [], []
    for i in range(len(src_lon)):
        loc = index.query_ball(src_lon[i], src_lat[i], radius_km)
        if loc.size == 0:
            positions.append(loc)
            distances.append(np.empty(0, np.float64))
            continue
        point = unit_sphere_xyz(np.array([src_lon[i]]), np.array([src_lat[i]]))[0]
        chords = np.sqrt(((unit_sphere_xyz(index.lon[loc], index.lat[loc]) - point) ** 2).sum(1))
        dist = chord_to_km(chords)
        keep = np.asarray(valid_fn(i, loc), bool)
        positions.append(loc[keep])
        distances.append(dist[keep])
    return positions, distances


def nearest_valid(index, src_lon, src_lat, need, radius_km, valid_fn, workers=-1, k0=64):
    """The ``need[i]`` nearest candidates of each facility.

    Ties at the cut are fully included, so the returned list is never shorter
    than ``need[i]`` when enough candidates exist. The order is by rounded
    distance, then row, then column.

    Returns
    -------
    (positions, distances, complete)
    """
    n = len(src_lon)
    empty = (np.empty(0, np.int64), np.empty(0, np.float64))
    if index.n == 0:
        return [empty] * n, [np.empty(0, np.float64) for _ in range(n)], np.ones(n, bool)
    points = unit_sphere_xyz(src_lon, src_lat)
    max_chord = km_to_chord(radius_km) * (1.0 + 1e-9) + 1e-12
    out_pos = [None] * n
    out_dist = [None] * n
    complete = np.zeros(n, bool)
    pending = np.arange(n)
    need = np.asarray(need, np.int64)
    k = min(k0, index.n)
    while pending.size:
        nxt = []
        for s in range(0, pending.size, max(1, int(2.5e7 // k))):
            part = pending[s:s + max(1, int(2.5e7 // k))]
            chords, ix = index.tree.query(points[part], k=k, workers=workers,
                                          distance_upper_bound=max_chord)
            chords = chords.reshape(part.size, -1)
            ix = ix.reshape(part.size, -1)
            for j, i in enumerate(part):
                ok = ix[j] < index.n
                cand, c = ix[j][ok], chords[j][ok]
                dist = chord_to_km(c)
                keep = np.asarray(valid_fn(int(i), cand), bool)
                vcand, vdist = cand[keep], dist[keep]
                exhausted = (cand.size < k) or (k >= index.n)
                if not exhausted and vcand.size >= need[i]:
                    kth = np.partition(vdist, need[i] - 1)[need[i] - 1]
                    complete[i] = bool(dist[-1] > kth + P.TIE_MARGIN_KM)
                else:
                    complete[i] = exhausted
                if not complete[i]:
                    nxt.append(i)
                    continue
                if vcand.size == 0:
                    out_pos[i] = np.empty(0, np.int64)
                    out_dist[i] = np.empty(0, np.float64)
                    continue
                order = np.lexsort((index.col[vcand], index.row[vcand],
                                    np.round(vdist, P.DIST_DECIMALS)))[:need[i]]
                out_pos[i] = vcand[order]
                out_dist[i] = vdist[order]
        pending = np.asarray(nxt, np.int64)
        if pending.size:
            k = min(index.n, k * 4)
    return out_pos, out_dist, complete
