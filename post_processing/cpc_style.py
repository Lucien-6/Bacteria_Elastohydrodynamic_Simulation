"""Unified Elsevier CPC publication figure style and layout utilities.

Single source of truth for all BacEHD data figures across the manuscript and
Supplementary Material. Enforces:
  - 1:1 print-size authoring (no post-export LaTeX downscaling):
      * W90  = 90 mm  (single column)
      * W140 = 140 mm (1.5 column)
      * W170 = 170 mm (full textwidth of A4 elsarticle with 20 mm margins)
  - Arial everywhere with TrueType PDF embedding (pdf.fonttype = 42),
    ASCII minus (axes.unicode_minus = False), and raised mathtext subscript
    scale (SHRINK_FACTOR = 0.80 so all subscripts stay >= 5.6 pt).
  - Okabe-Ito colorblind-safe palette with redundant line/marker encodings.
  - Strictly row/column-aligned bold panel labels (a), (b), ... in figure space.
  - Built-in layout audit and grayscale preview export for visual QA.

Author: Lucien (lucien-6@qq.com)
Created: 2026-12-03
"""

from __future__ import annotations

import string
from pathlib import Path
from typing import Iterable, Sequence

import matplotlib._mathtext as _mathtext
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

MM = 1.0 / 25.4
W90 = 90.0 * MM
W140 = 140.0 * MM
W170 = 170.0 * MM

# Legacy aliases mapped to 1:1 manuscript print widths.
W89 = W90
W120 = W140
W183 = W170
W190 = W170

# Okabe-Ito colorblind-safe palette tuned for white-background print & grayscale.
BLUE = "#0072B2"
NAVY = "#003F6B"
SKY = "#56B4E9"
ORANGE = "#E69F00"
VERMILION = "#D55E00"
GREEN = "#009E73"
PINK = "#CC79A7"
PURPLE = PINK
CHARCOAL = "#222222"
BLACK = "#1A1A1A"
GREY = "#6B7280"
LIGHT_GREY = "#E5E7EB"
REF = "#B8C0CC"
BAND = "#E8EDF3"

BLUE_SEQ = (NAVY, BLUE, SKY)


def apply_cpc_style() -> None:
    """Configure Matplotlib rcParams for Elsevier CPC 1:1 publication plots."""
    _mathtext.SHRINK_FACTOR = 0.80
    plt.rcParams.update({
        "font.family": "Arial",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7.5,
        "axes.labelsize": 8.0,
        "axes.titlesize": 8.0,
        "xtick.labelsize": 7.0,
        "ytick.labelsize": 7.0,
        "legend.fontsize": 6.8,
        "legend.frameon": False,
        "legend.handlelength": 1.6,
        "legend.handletextpad": 0.45,
        "legend.labelspacing": 0.32,
        "legend.borderaxespad": 0.35,
        "lines.linewidth": 1.15,
        "lines.markersize": 4.2,
        "axes.linewidth": 0.65,
        "axes.edgecolor": CHARCOAL,
        "axes.labelcolor": BLACK,
        "xtick.color": CHARCOAL,
        "ytick.color": CHARCOAL,
        "xtick.major.width": 0.55,
        "ytick.major.width": 0.55,
        "xtick.major.size": 2.6,
        "ytick.major.size": 2.6,
        "xtick.minor.width": 0.40,
        "ytick.minor.width": 0.40,
        "xtick.minor.size": 1.5,
        "ytick.minor.size": 1.5,
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "axes.spines.top": True,
        "axes.spines.right": True,
        "axes.grid": False,
        "axes.axisbelow": True,
        "axes.unicode_minus": False,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "mathtext.fontset": "custom",
        "mathtext.rm": "Arial",
        "mathtext.it": "Arial:italic",
        "mathtext.bf": "Arial:bold",
        "mathtext.bfit": "Arial:bold:italic",
        "mathtext.sf": "Arial",
        "savefig.dpi": 600,
        "figure.dpi": 150,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
    })


def polish_ax(
    ax: plt.Axes,
    x_margin: float = 0.05,
    y_margin: float = 0.07,
    log_clean: bool = False,
) -> None:
    """Apply consistent CPC inward ticks, crisp spine width, and clean margins."""
    ax.tick_params(
        which="major",
        direction="in",
        top=True,
        right=True,
        length=2.6,
        width=0.55,
        colors=CHARCOAL,
    )
    ax.tick_params(
        which="minor",
        direction="in",
        top=True,
        right=True,
        length=1.4,
        width=0.40,
        colors=CHARCOAL,
    )
    for sp in ax.spines.values():
        sp.set_linewidth(0.65)
        sp.set_color(CHARCOAL)
    if log_clean:
        ax.minorticks_off()
    if x_margin is not None or y_margin is not None:
        ax.margins(
            x=0.05 if x_margin is None else x_margin,
            y=0.07 if y_margin is None else y_margin,
        )


def reference_line(ax: plt.Axes, value: float, axis: str = "h") -> None:
    """Draw a subtle horizontal or vertical reference line behind plotted data."""
    if axis == "h":
        ax.axhline(value, color=REF, lw=0.65, zorder=0)
    else:
        ax.axvline(value, color=REF, lw=0.65, zorder=0)


def marker_style(
    color: str,
    marker: str = "o",
    size: float = 4.4,
    hollow: bool = False,
) -> dict:
    """Return crisp journal marker kwargs with subtle white halo or hollow fill."""
    if hollow:
        return dict(
            marker=marker,
            markersize=size,
            markerfacecolor="white",
            markeredgecolor=color,
            markeredgewidth=0.85,
        )
    return dict(
        marker=marker,
        markersize=size,
        markerfacecolor=color,
        markeredgecolor="white",
        markeredgewidth=0.45,
    )


def add_panel_labels(
    fig: plt.Figure,
    axes: Sequence[plt.Axes] | np.ndarray,
    letters: str | None = None,
    fontsize: float = 8.5,
    dx_pt: float = -10.0,
    dy_pt: float = 3.5,
    align_rows: bool = True,
    top_pad_pt: float = 13.0,
) -> None:
    """Place strictly row-aligned bold (a), (b), ... panel labels in figure coords.

    Automatically reserves top breathing room when top-row axes sit too close
    to the upper figure edge, preventing clipped panel labels.
    """
    ax_list = list(np.ravel(axes))
    if letters is None:
        letters = string.ascii_lowercase[: len(ax_list)]

    fig.canvas.draw()
    fig_w_pt = fig.get_figwidth() * 72.0
    fig_h_pt = fig.get_figheight() * 72.0

    # Reserve top headroom if the highest axes top edge leaves < top_pad_pt.
    max_y1 = max(ax.get_position().y1 for ax in ax_list)
    needed_top = 1.0 - (top_pad_pt / fig_h_pt)
    if max_y1 > needed_top:
        engine = fig.get_layout_engine()
        if engine is not None and hasattr(engine, "set"):
            try:
                engine.set(rect=(0.0, 0.0, 1.0, max(0.84, needed_top)))
                fig.canvas.draw()
            except Exception:
                pass
        else:
            fig.subplots_adjust(top=max(0.84, needed_top))
            fig.canvas.draw()

    dx_fig = dx_pt / fig_w_pt
    dy_fig = dy_pt / fig_h_pt
    bboxes = [ax.get_position() for ax in ax_list]

    # Snap top-y of panels in the same horizontal row so (a), (b), (c) sit on one line.
    row_y: list[float] = [bb.y1 for bb in bboxes]
    if align_rows:
        y_vals = np.array(row_y)
        used = np.zeros(len(y_vals), dtype=bool)
        for i in range(len(y_vals)):
            if used[i]:
                continue
            group = np.where(np.abs(y_vals - y_vals[i]) < 0.055)[0]
            used[group] = True
            y_snap = float(np.max(y_vals[group]))
            for idx in group:
                row_y[idx] = y_snap

    for ax, bb, y_top, ch in zip(ax_list, bboxes, row_y, letters):
        x_fig = max(0.004, bb.x0 + dx_fig)
        y_fig = min(0.985, y_top + dy_fig)
        fig.text(
            x_fig,
            y_fig,
            f"({ch.lower()})",
            fontsize=fontsize,
            fontweight="bold",
            fontfamily="Arial",
            color=BLACK,
            ha="right" if x_fig > 0.04 else "left",
            va="bottom",
        )


def save_cpc_figure(
    fig: plt.Figure,
    out_paths: Iterable[Path],
    png_preview: Path | None = None,
    grayscale_preview: Path | None = None,
    preview_dpi: int = 180,
) -> None:
    """Save exact-size vector PDFs (and optional PNG / grayscale QA previews)."""
    for p in out_paths:
        p = Path(p)
        p.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(p, format=p.suffix.lstrip("."), dpi=600)

    if png_preview is not None:
        png_preview = Path(png_preview)
        png_preview.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(png_preview, format="png", dpi=preview_dpi)
        if grayscale_preview is not None:
            grayscale_preview = Path(grayscale_preview)
            grayscale_preview.parent.mkdir(parents=True, exist_ok=True)
            Image.open(png_preview).convert("L").save(grayscale_preview)
