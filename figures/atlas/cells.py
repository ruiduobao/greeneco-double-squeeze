# -*- coding: utf-8 -*-
"""Private-cache case-map helpers for the portable Fig. 4 renderer."""
from __future__ import annotations

import json
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

CELL = ["#b4ddec", "#72bed1", "#347bad", "#183c6d"]
REMOVED = "#ce7956"
MARKS = {1:"o", 2:"^", 3:"s"}
S2 = "#2166AC"
S3 = "#7951A1"
SCARCITY = "#b43962"
CROWDING = "#e18b29"
MATCHED = "#087f79"
LAND = "#f4f1e9"
WATER = "#dcecf2"
INK = "#202830"
MUTED = "#61707A"
COUNTRIES = ("BRA", "ESP", "JPN")
PLACES = {"BRA": "Brazil", "ESP": "Spain", "JPN": "Japan"}


def load_window(private_dir, iso3):
    with np.load(private_dir / f"{iso3}_map_inputs.npz", allow_pickle=False) as z:
        return {key: z[key].copy() for key in z.files}


def candidate_counts(win, rule):
    comp = win["compliant_s2" if rule == "S2" else "compliant_ext"].astype(bool)
    nfac = win["n_fac_s2" if rule == "S2" else "n_fac_ext"].astype(int)
    return comp & (nfac > 0), nfac


def local_xy(win, lon, lat):
    """Equirectangular local coordinates in km, calibrated at window centre."""
    lat0 = 0.5 * (float(win["lat_min"]) + float(win["lat_max"]))
    x = (np.asarray(lon) - float(win["lon_min"])) * 111.32 * np.cos(np.deg2rad(lat0))
    y = (np.asarray(lat) - float(win["lat_min"])) * 111.32
    return x, y


def _cell_xy(win, sel):
    row, col = win["cell_row"][sel], win["cell_col"][sel]
    lon = win["lon_min"] + (col + 0.5) * (win["lon_max"] - win["lon_min"]) / win["width"]
    lat = win["lat_max"] - (row + 0.5) * (win["lat_max"] - win["lat_min"]) / win["height"]
    return local_xy(win, lon, lat)


def map_width_mm(win, height_mm):
    lat0 = 0.5 * (float(win["lat_min"]) + float(win["lat_max"]))
    return height_mm * float(np.cos(np.deg2rad(lat0))) * float(win["width"])/float(win["height"])


def draw_map(ax, win, rule, iso3, *, annotate_max=False):
    """Draw native 100 m candidate pixels in a locally metric map frame."""
    h, w = int(win["height"]), int(win["width"])
    extent = [float(win["lon_min"]), float(win["lon_max"]),
              float(win["lat_min"]), float(win["lat_max"])]
    lat0 = 0.5 * (extent[2] + extent[3])
    x_max = (extent[1] - extent[0]) * 111.32 * np.cos(np.deg2rad(lat0))
    y_max = (extent[3] - extent[2]) * 111.32
    metric_extent = [0, x_max, 0, y_max]

    base = np.empty((h, w, 3), dtype=float)
    base[:] = to_rgb(WATER)
    base[win["land"].astype(bool)] = to_rgb(LAND)
    ax.imshow(base, extent=metric_extent, origin="upper", interpolation="nearest", aspect="equal", zorder=0)

    rule_key = "s2" if rule == "S2" else "ext"
    footprint = win[f"footprint_status_{rule_key}"].astype(np.uint8)
    footprint_rgba = np.zeros((h, w, 4), dtype=float)
    for status, color in ((1, MATCHED), (2, CROWDING), (3, SCARCITY)):
        footprint_rgba[footprint == status] = (*to_rgb(color), 0.65)
    if np.any(footprint):
        ax.imshow(footprint_rgba, extent=metric_extent, origin="upper", interpolation="nearest", aspect="equal", zorder=1)

    reachable, nfac = candidate_counts(win, rule)
    vals = nfac[reachable]
    candidate_rgba = np.zeros((h, w, 4), dtype=float)
    if vals.size:
        rows, cols = win["cell_row"][reachable].astype(int), win["cell_col"][reachable].astype(int)
        # A pixel is coloured once at its native grid location. Hue encodes sharing load.
        classes = np.digitize(vals, [2, 10, 100])
        for level, color in enumerate(CELL):
            sel = classes == level
            candidate_rgba[rows[sel], cols[sel]] = (*to_rgb(color), 1.0)
        ax.imshow(candidate_rgba, extent=metric_extent, origin="upper", interpolation="nearest", aspect="equal", zorder=3)

        if annotate_max:
            i = int(np.argmax(vals))
            x, y = _cell_xy(win, reachable)
            ax.scatter([x[i]], [y[i]], s=41, facecolors="none", edgecolors=INK,
                       linewidths=0.75, marker="o", zorder=7)
            ax.annotate(f"{int(vals[i]):,} eligible facilities",
                        xy=(x[i], y[i]), xycoords="data", xytext=(0.11, 0.82),
                        textcoords="axes fraction", fontsize=6.6, color=INK,
                        ha="left", va="bottom",
                        arrowprops=dict(arrowstyle="-", lw=0.65, color=INK,
                                        shrinkA=2, shrinkB=3),
                        zorder=8)

    # Render removed candidates at their original cell positions.
    if rule != "S2":
        lost = candidate_counts(win, "S2")[0] & ~reachable
        if np.any(lost):
            rows, cols = win["cell_row"][lost].astype(int), win["cell_col"][lost].astype(int)
            lost_rgba = np.zeros((h, w, 4), dtype=float)
            lost_rgba[rows, cols] = (*to_rgb(REMOVED), 1.0)
            ax.imshow(lost_rgba, extent=metric_extent, origin="upper", interpolation="nearest", aspect="equal", zorder=4)

    # Facility positions retain point geometry and their rule-specific status.
    status = win[f"fac_status_{rule_key}"].astype(np.uint8)
    fx, fy = local_xy(win, win["fac_x"], win["fac_y"])
    for value, color in ((1, MATCHED), (2, CROWDING), (3, SCARCITY)):
        sel = status == value
        if np.any(sel):
            ax.scatter(fx[sel], fy[sel], s=10.2 if iso3 != "ESP" else 6.1, c=color, marker=MARKS[value], linewidths=0.23,
                       edgecolors="white", zorder=5, rasterized=True)

    # Outline each sparse candidate in Spain. The open symbols encode location only.
    if iso3 == "ESP" and reachable.any():
        xp, yp = _cell_xy(win, reachable)
        ax.scatter(xp, yp, s=13.6, facecolor="none", edgecolor="#132B58", linewidths=.63, zorder=6)
    ax.set_xlim(0, x_max)
    ax.set_ylim(0, y_max)
    ax.set_aspect("equal", adjustable="box")
    lon_ticks = np.arange(np.ceil(extent[0] / 0.2) * 0.2, extent[1] + 1e-8, 0.2)
    lat_ticks = np.arange(np.ceil(extent[2] / 0.2) * 0.2, extent[3] + 1e-8, 0.2)
    xt = (lon_ticks - extent[0]) * 111.32 * np.cos(np.deg2rad(lat0))
    yt = (lat_ticks - extent[2]) * 111.32
    ax.set_xticks(xt)
    ax.set_yticks(yt)
    ax.set_xticklabels([f"{abs(t):.1f}°{'W' if t < 0 else 'E'}" for t in lon_ticks], fontsize=6.55)
    ax.set_yticklabels([f"{abs(t):.1f}°{'S' if t < 0 else 'N'}" for t in lat_ticks], fontsize=6.55,
                       rotation=90, rotation_mode="anchor", ha="center", va="bottom")
    ax.tick_params(length=2.0, width=0.45, pad=1.4, colors=MUTED)
    ax.grid(False)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("#89949B")
        spine.set_linewidth(0.55)
    return int(reachable.sum()), int(vals.max(initial=0))


