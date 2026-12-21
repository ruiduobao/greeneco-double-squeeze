# -*- coding: utf-8 -*-
"""Portable publication figure style for the core manuscript figures.

This module is a self-contained, path-free subset of the project figure style
(``制图/figstyle.py`` in the analysis repository). It carries only what the
core figures need: typography, the semantic colour tokens, panel tags, sparse
ticks and the multi-format export helper. It deliberately omits the cartography
helpers of the project module because the core figures use no map baseline.

Design contract
---------------
- Typeface: Arial for all text, STIX for mathtext. Arial matches the reuse
  figures of the manuscript; mathtext glyphs use the STIX family because Arial
  has no math glyph coverage.
- Editable vector output: TrueType embedding in PDF (``pdf.fonttype = 42``) and
  live text in SVG (``svg.fonttype = 'none'``).
- Clean Nature-style spines: left and bottom only, no background grid by
  default, frameless legends.
- Forbidden characters: the figure text must not contain an em dash or a
  Unicode arrow.
"""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MultipleLocator
from matplotlib.transforms import ScaledTranslation
from pathlib import Path

# ---------------------------------------------------------------------------
# Semantic colour tokens
# ---------------------------------------------------------------------------
# Values and semantics are taken from the project figure style
# (``制图/figstyle.py``): S2 scenario, S3 scenario, independent reachability
# (exact solution), crowding loss and the fixed-sink variant. The semantic
# mapping is fixed across the whole figure set and must not be re-assigned
# between figures.
C_S2 = "#255B98"        # S2 scenario, core protection
C_S3 = "#B83E47"        # S3 scenario, physical scarcity (1 - IA), locked demand
C_ACC = "#0B8C7B"       # Independent reachability (IA), exact solution, avoidable
C_CL = "#B87324"        # Crowding loss (CL)
C_FIX = "#7D4B94"       # FIX_S3 fixed sink variant, null models
C_GREY = "#475569"      # Secondary series
C_LGREY = "#CBD5E1"     # Neutral fill and reference band

F_S2 = "#5C89BA"
F_S3 = "#D47279"
F_ACC = "#5BB8AC"
F_CL = "#DDA460"
F_FIX = "#A480B8"
F_NEUT = "#B8C2CC"

BG_S2 = "#EBF1F8"
BG_S3 = "#FAEBEB"
BG_ACC = "#E6F4F1"
BG_CL = "#FBF1E3"
BG_FIX = "#F2ECF6"
BG_BAND = "#F3F6FA"

INK = "#1E242B"
INK2 = "#2D3748"
MUTED = "#5A6778"
SPINE = "#334155"
GRID = "#E2E8F0"

HALO = dict(boxstyle="round,pad=0.14", facecolor="white", edgecolor="none", alpha=0.86)

# Figure geometry. The manuscript sets the figures at 16 cm width; the export
# canvas is 183 mm so that the scaled rendering keeps the intended proportions.
FIG_WIDTH_MM = 183.0
MAX_HEIGHT_MM = 160.0
MM_PER_IN = 25.4


def mm(value: float) -> float:
    """Millimetres to inches."""
    return value / MM_PER_IN


def figure_size(height_mm: float, scale: float = 1.0) -> tuple:
    """Figure size in inches from a millimetre width and height.

    ``scale`` shrinks the canvas and every type size by the same factor, so the
    layout stays proportional while the exported width is fitted to the target.
    """
    return (mm(FIG_WIDTH_MM) * scale, mm(height_mm) * scale)


def apply(font_size: float = 8.4, scale: float = 1.0) -> None:
    """Apply the global typography and spine configuration.

    ``scale`` multiplies every type size, marker size and line width, so that
    shrinking the canvas keeps the visual proportions unchanged.
    """
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "mathtext.fontset": "stix",
            "axes.unicode_minus": False,
            "font.size": font_size * scale,
            "axes.titlesize": 9.2 * scale,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.8 * scale,
            "axes.labelcolor": INK,
            "xtick.labelsize": 8.0 * scale,
            "ytick.labelsize": 8.0 * scale,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.fontsize": 7.6 * scale,
            "figure.titlesize": 10.4 * scale,
            "text.color": INK,
            "axes.linewidth": 0.75 * scale,
            "axes.edgecolor": SPINE,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.width": 0.75 * scale,
            "ytick.major.width": 0.75 * scale,
            "xtick.major.size": 3.0 * scale,
            "ytick.major.size": 3.0 * scale,
            "xtick.minor.visible": False,
            "ytick.minor.visible": False,
            "lines.linewidth": 1.7 * scale,
            "lines.markersize": 5.0 * scale,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": False,
            "axes.axisbelow": True,
            "legend.frameon": False,
            "legend.handlelength": 1.6,
            "legend.handletextpad": 0.45,
            "legend.columnspacing": 1.0,
            "figure.dpi": 150,
            "savefig.dpi": 400,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.02,
            "savefig.facecolor": "white",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
        }
    )


def style_ax(ax, grid: str | None = None) -> None:
    """Apply the clean left-and-bottom spine treatment."""
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(SPINE)
        ax.spines[side].set_linewidth(0.75)
    ax.grid(False)
    if grid in ("y", "both"):
        ax.grid(axis="y", which="major", ls=":", lw=0.45, color=GRID, zorder=0)
    if grid in ("x", "both"):
        ax.grid(axis="x", which="major", ls=":", lw=0.45, color=GRID, zorder=0)
    return ax


def panel_label(ax, letter: str, title: str | None = None, dx_pt: float = -11.0, dy_pt: float = 4.0) -> None:
    """Place a bold lowercase panel tag with a fixed physical offset.

    The tag is a single lowercase letter without parentheses, matching the
    manuscript house style and the project figure set.
    """
    assert "——" not in (title or ""), "forbidden em dash in panel title"
    assert "→" not in (title or ""), "forbidden arrow in panel title"
    offset = ScaledTranslation(dx_pt / 72.0, dy_pt / 72.0, ax.figure.dpi_scale_trans)
    ax.text(
        0.0,
        1.0,
        str(letter).strip().lower(),
        transform=ax.transAxes + offset,
        fontsize=10.0,
        fontweight="bold",
        color=INK,
        ha="left",
        va="bottom",
        zorder=20,
    )
    if title:
        title_x = max(dx_pt + 14.0, 0.0)
        off_t = ScaledTranslation(title_x / 72.0, (dy_pt + 0.2) / 72.0, ax.figure.dpi_scale_trans)
        ax.text(
            0.0,
            1.0,
            title,
            transform=ax.transAxes + off_t,
            fontsize=8.6,
            fontweight="bold",
            color=INK,
            ha="left",
            va="bottom",
            zorder=20,
        )


def note(ax, text: str, x: float = 0.0, y: float = 0.0, ha: str = "left", va: str = "bottom",
         size: float = 7.0, color: str = MUTED, weight: str = "normal") -> None:
    """Place a small annotation inside the axes in axes coordinates."""
    assert "——" not in text, "forbidden em dash in note"
    assert "→" not in text, "forbidden arrow in note"
    ax.text(x, y, text, transform=ax.transAxes, fontsize=size, color=color, ha=ha, va=va,
            fontweight=weight, linespacing=1.35, zorder=15)


def grid_y(ax) -> None:
    ax.grid(axis="y", which="major", ls=":", lw=0.45, color=GRID, zorder=0)


def grid_x(ax) -> None:
    ax.grid(axis="x", which="major", ls=":", lw=0.45, color=GRID, zorder=0)


def set_int_ticks(ax, axis: str = "y", step: float | None = None,
                  vmin: float | None = None, vmax: float | None = None) -> None:
    """Force a clean, sparse integer tick set on one axis."""
    if axis == "y":
        lo, hi = ax.get_ylim()
        if vmin is not None:
            lo = vmin
        if vmax is not None:
            hi = vmax
        getter, setter = ax.get_yticks, ax.set_yticks
    else:
        lo, hi = ax.get_xlim()
        if vmin is not None:
            lo = vmin
        if vmax is not None:
            hi = vmax
        getter, setter = ax.get_xticks, ax.set_xticks
    if step is None:
        step = _choose_step(lo, hi)
    start = np.ceil((lo - 1e-9) / step) * step
    ticks = np.arange(start, hi + 1e-9, step)
    setter(ticks)
    if axis == "y":
        ax.set_ylim(lo, hi)
    else:
        ax.set_xlim(lo, hi)
    return ax


def _choose_step(vmin: float, vmax: float, target: int = 4) -> float:
    span = max(float(vmax) - float(vmin), 1e-6)
    steps = (1, 2, 5, 10, 15, 20, 25, 30, 50, 100, 150, 200, 250, 500)
    best, best_score = steps[-1], 1e9
    for step in steps:
        count = span / step
        if 2.2 <= count <= 5.6:
            score = abs(count - target)
            if step in (10, 15, 20, 25, 50, 100, 200):
                score -= 0.15
            if score < best_score:
                best, best_score = step, score
    if best_score >= 1e9:
        best = min(steps, key=lambda s: abs(s - span / target))
    return best


def save_pub(fig, out_dir, stem: str) -> dict:
    """Export PDF, PNG and editable SVG, then close the figure."""
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    paths = {
        "pdf": out_dir / f"{stem}.pdf",
        "png": out_dir / f"{stem}.png",
        "svg": out_dir / f"{stem}.svg",
    }
    fig.savefig(paths["png"], dpi=400, bbox_inches="tight", facecolor="white")
    fig.savefig(paths["pdf"], bbox_inches="tight", facecolor="white")
    fig.savefig(paths["svg"], bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return paths


def tight_size_mm(fig) -> tuple:
    """Width and height of the tight bounding box of a drawn figure, in mm."""
    fig.canvas.draw()
    bbox = fig.get_tightbbox(fig.canvas.get_renderer())
    return bbox.width * MM_PER_IN, bbox.height * MM_PER_IN


def fit_to_width(fig, target_mm: float = FIG_WIDTH_MM, max_height_mm: float = MAX_HEIGHT_MM):
    """Report the scale factor that brings the exported width to the target.

    The canvas and every type size scale by the same factor, so the tight
    bounding box scales with them. The saved figure adds ``savefig.pad_inches``
    on every side, so the pad is removed from the target before fitting. The
    caller rebuilds the figure with the returned factor and re-checks, which
    converges in one or two passes.
    """
    width_mm, height_mm = tight_size_mm(fig)
    pad_mm = 2.0 * float(mpl.rcParams["savefig.pad_inches"]) * MM_PER_IN
    usable_w = target_mm - pad_mm
    usable_h = max_height_mm - pad_mm
    factor = usable_w / width_mm if width_mm > 0 else 1.0
    if height_mm * factor > usable_h:
        factor = usable_h / height_mm
    return factor, width_mm, height_mm


def check_panel_alignment(fig, groups, tolerance_pt: float = 1.5) -> dict:
    """Verify that comparable panel rectangles share a named edge.

    ``groups`` is a sequence of ``(label, axes, edge)`` tuples, where ``edge``
    is one of ``"top"``, ``"bottom"``, ``"left"`` or ``"right"``. Panels that
    sit in the same grid row must share their top and bottom edges; panels that
    sit in the same grid column must share their left and right edges. Panels
    with different grid spans legitimately differ on the other edge, so each
    edge is checked explicitly.

    Returns a report of the maximum edge spread per group. Raises
    ``RuntimeError`` when any group exceeds the tolerance, so a misaligned
    multi-panel figure cannot be exported silently.
    """
    fig.canvas.draw()
    width_in, height_in = fig.get_size_inches()
    report = {"groups": [], "tolerance_pt": tolerance_pt, "passed": True}
    for label, axes, edge in groups:
        coords = []
        for ax in axes:
            pos = ax.get_position(original=False)
            if edge == "top":
                coords.append(pos.y1 * height_in * 72.0)
            elif edge == "bottom":
                coords.append(pos.y0 * height_in * 72.0)
            elif edge == "left":
                coords.append(pos.x0 * width_in * 72.0)
            elif edge == "right":
                coords.append(pos.x1 * width_in * 72.0)
            else:
                raise ValueError(f"unknown edge {edge!r}")
        spread_pt = max(coords) - min(coords)
        ok = spread_pt <= tolerance_pt
        report["groups"].append(
            {
                "label": label,
                "edge": edge,
                "spread_pt": float(spread_pt),
                "passed": bool(ok),
            }
        )
        report["passed"] = report["passed"] and ok
    if not report["passed"]:
        detail = ", ".join(
            f"{g['label']}({g['edge']})={g['spread_pt']:.2f}pt" for g in report["groups"] if not g["passed"]
        )
        raise RuntimeError(f"panel alignment gate failed: {detail}")
    return report
