"""Generate additional Elsevier CPC paper figures for BacEHD.

Produces five publication-ready figures at Elsevier CPC double-column width
(190 mm) using the repository's unified Arial / Okabe-Ito / inward-tick style:
  1. fig_architecture       (Sec. 3.1) — Modular software & data-flow diagram
  2. fig_parallel_and_gpu   (Sec. 5.2-5.3) — parfor strong scaling & GPU flowfield
  3. fig_app_cyanobacteria  (Sec. 6.2) — Pilus arrangement, flexibility & shear
  4. fig_app_ecoli          (Sec. 6.3) — E. coli motor swimming & XZ flow field
  5. fig_app_chlamy         (Sec. 6.4) — Chlamydomonas 3-D beat, spin & superhelix

All numerical plots read directly from verified CSV / MAT outputs; no synthetic
data are generated.

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-25
Updated: 2026-12-04 — symbols of the paper in Figs. 1, 2 and 13 (torques Gamma,
                     segment index j, moments calligraphic M, helix R_h and Lambda).
"""

from __future__ import annotations

import os
import string
import sys
from pathlib import Path

import h5py
import matplotlib._mathtext as _mathtext
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io as sio
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from mpl_toolkits.mplot3d import proj3d
from scipy.interpolate import CubicSpline


class _Arrow3D(FancyArrowPatch):
    """Crisp 2-D vector CAD arrowhead projected dynamically from 3-D endpoints."""

    def __init__(self, p0, p1, *args, **kwargs):
        super().__init__((0, 0), (0, 0), *args, **kwargs)
        self._verts3d = ([p0[0], p1[0]], [p0[1], p1[1]], [p0[2], p1[2]])

    def do_3d_projection(self, renderer=None):
        xs3d, ys3d, zs3d = self._verts3d
        xs, ys, zs = proj3d.proj_transform(xs3d, ys3d, zs3d, self.axes.M)
        self.set_positions((xs[0], ys[0]), (xs[1], ys[1]))
        return float(np.min(zs))

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cpc_style import (  # noqa: E402
    BAND,
    BLACK,
    BLUE,
    CHARCOAL,
    GREEN,
    GREY,
    LIGHT_GREY,
    MM,
    NAVY,
    ORANGE,
    PINK,
    REF,
    SKY,
    VERMILION,
    W90,
    W140,
    W170,
    add_panel_labels as cpc_panel_labels,
    apply_cpc_style,
    marker_style,
    polish_ax,
    save_cpc_figure,
)

ROOT = Path(__file__).resolve().parents[1]
CPC_DIR = ROOT / "output" / "cpc_checks"
PAPER_DIR = ROOT / "output" / "paper" / "results"
OUT_DIR = ROOT / "output" / "cpc_paper_figures"
MS_FIG = ROOT / "manuscript" / "figures"
W190 = 190.0 * MM


def apply_style() -> None:
    apply_cpc_style()


def polish(ax: plt.Axes) -> None:
    polish_ax(ax)


def add_panel_labels(axes, x_pt: float = -16.0, y_pt: float = 3.0) -> None:
    for ax, letter in zip(axes, string.ascii_lowercase):
        ax.annotate(
            f"({letter})",
            xy=(0.0, 1.0),
            xycoords="axes fraction",
            xytext=(x_pt, y_pt),
            textcoords="offset points",
            fontsize=8.5,
            fontweight="bold",
            ha="right",
            va="bottom",
            color=BLACK,
            annotation_clip=False,
        )


def _polish_svg_for_illustrator(svg_path: Path) -> None:
    """Make Matplotlib SVGs 100% clean and warning-free in Adobe Illustrator.

    Fixes two known Matplotlib-SVG + Illustrator incompatibilities:
      1. Replaces uninstalled 'STIXGeneral' references with Windows-native
         'Segoe UI Symbol' (same sans-serif weight & ~0.70 em advance for ≲).
      2. Replaces bare Unicode combining marks (U+0302, U+0303, U+0307) in
         standalone <tspan> elements with Arial's spacing equivalents
         (U+02C6 ˆ, U+02DC ˜, U+02D9 ˙) using exact arial.ttf glyph-origin
         offsets, and normalises U+00A0 non-breaking spaces to regular spaces
         while merging contiguous same-style characters into intact words.
    """
    import re
    import xml.etree.ElementTree as ET

    SVG_NS = "http://www.w3.org/2000/svg"
    XLINK_NS = "http://www.w3.org/1999/xlink"
    ET.register_namespace("", SVG_NS)
    ET.register_namespace("xlink", XLINK_NS)

    tree = ET.parse(svg_path)
    root = tree.getroot()
    t_tag = f"{{{SVG_NS}}}text"
    s_tag = f"{{{SVG_NS}}}tspan"

    # Exact arial.ttf (upm=2048) origin deltas: combining mark -> spacing mark
    comb_map = {
        "\u0302": ("\u02c6", -344.0 / 2048.0, 0.0),          # ̂ -> ˆ
        "\u0307": ("\u02d9", -339.0 / 2048.0, 0.0),          # ̇ -> ˙
        "\u0303": ("\u02dc", -916.0 / 2048.0, -328.0 / 2048.0),  # ̃ -> ˜
    }
    diacritics = {"\u02c6", "\u02d9", "\u02dc"}

    def _parse_fs(style: str) -> float:
        m = re.search(r"font-size:\s*([0-9.]+)px", style)
        return float(m.group(1)) if m else 6.1

    from matplotlib import font_manager as _fm
    from matplotlib.ft2font import FT2Font as _FT2Font

    _font_cache: dict[tuple[str, str, str], _FT2Font] = {}

    def _char_adv_px(ch: str, style: str, fs: float) -> float:
        wt = "bold" if "font-weight: 700" in style or "font-weight: bold" in style else "normal"
        sl = "italic" if "font-style: italic" in style else "normal"
        fam_m = re.search(r"font-family:\s*'([^']+)'", style)
        fam = fam_m.group(1) if fam_m else "Arial"
        key = (fam, wt, sl)
        ft = _font_cache.get(key)
        if ft is None:
            try:
                fp = _fm.findfont(_fm.FontProperties(family=fam, weight=wt, style=sl))
                ft = _FT2Font(fp)
                _font_cache[key] = ft
            except Exception:
                return 0.55 * fs
        ft.set_size(fs, 72.0)
        gid = ft.get_char_index(ord(ch))
        if gid == 0:
            return 0.55 * fs
        g = ft.load_glyph(gid)
        return g.linearHoriAdvance / 65536.0

    for text_el in root.iter(t_tag):
        # Remap any STIXGeneral on direct <text> nodes
        st_txt = text_el.get("style", "")
        if "STIXGeneral" in st_txt:
            text_el.set("style", st_txt.replace("'STIXGeneral'", "'Segoe UI Symbol'"))
        if text_el.text and "\u00a0" in text_el.text:
            text_el.text = text_el.text.replace("\u00a0", " ")

        children = list(text_el)
        if not children or not all(c.tag == s_tag for c in children):
            continue

        items: list[dict] = []
        for sp in children:
            txt = sp.text or ""
            st = sp.get("style", "")
            x = float(sp.get("x", "0"))
            y = float(sp.get("y", "0"))
            fs = _parse_fs(st)

            if "STIXGeneral" in st:
                st = st.replace("'STIXGeneral'", "'Segoe UI Symbol'")
                if "\u2272" in txt:
                    y += 0.04 * fs

            if txt in comb_map:
                rep, dx_em, dy_em = comb_map[txt]
                txt = rep
                x += dx_em * fs
                y += dy_em * fs

            txt = txt.replace("\u00a0", " ")
            adv = sum(_char_adv_px(c, st, fs) for c in txt) if txt else 0.0
            items.append({"x": x, "x_end": x + adv, "y": y, "fs": fs, "style": st, "text": txt})

        # Sort left-to-right by x so reading order matches visual layout
        items.sort(key=lambda d: (d["x"], d["y"]))

        # Merge ONLY truly contiguous same-(y, style) characters (gap within 0.09*fs)
        merged: list[dict] = []
        for it in items:
            if it["text"] == " ":
                if (
                    merged
                    and abs(merged[-1]["y"] - it["y"]) < 0.06
                    and merged[-1]["style"] == it["style"]
                    and merged[-1]["text"] not in diacritics
                    and abs(it["x"] - merged[-1]["x_end"]) < 0.12 * it["fs"]
                ):
                    merged[-1]["text"] += " "
                    merged[-1]["x_end"] = it["x_end"]
                continue

            if (
                merged
                and abs(merged[-1]["y"] - it["y"]) < 0.06
                and merged[-1]["style"] == it["style"]
                and merged[-1]["text"] not in diacritics
                and it["text"] not in diacritics
                and abs(it["x"] - merged[-1]["x_end"]) < 0.12 * it["fs"]
            ):
                merged[-1]["text"] += it["text"]
                merged[-1]["x_end"] = it["x_end"]
            else:
                if merged and merged[-1]["text"].endswith(" "):
                    merged[-1]["text"] = merged[-1]["text"].rstrip(" ")
                merged.append({
                    "x": it["x"],
                    "x_end": it["x_end"],
                    "y": it["y"],
                    "style": it["style"],
                    "text": it["text"],
                })
        if merged and merged[-1]["text"].endswith(" "):
            merged[-1]["text"] = merged[-1]["text"].rstrip(" ")

        for sp in children:
            text_el.remove(sp)
        for m in merged:
            if not m["text"]:
                continue
            sp = ET.SubElement(text_el, s_tag)
            sp.set("x", f"{m['x']:.6g}")
            sp.set("y", f"{m['y']:.6g}")
            sp.set("style", m["style"])
            sp.text = m["text"]

    tree.write(svg_path, encoding="utf-8", xml_declaration=True)


def save_all(
    fig: plt.Figure,
    name: str,
    sync_ms: bool = True,
    save_svg: bool = False,
) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    targets = [OUT_DIR / f"{name}.pdf"]
    if save_svg:
        targets.append(OUT_DIR / f"{name}.svg")
    if sync_ms:
        targets.append(MS_FIG / f"{name}.pdf")
    qa_env = os.environ.get("CPC_QA_DIR", "")
    png_p = (Path(qa_env) / f"{name}.png") if qa_env else (OUT_DIR / f"{name}.png")
    gray_p = (Path(qa_env) / f"{name}_gray.png") if qa_env else None
    save_cpc_figure(fig, targets, png_preview=png_p, grayscale_preview=gray_p)
    if save_svg:
        _polish_svg_for_illustrator(OUT_DIR / f"{name}.svg")
    plt.close(fig)
    extra = " + .svg" if save_svg else ""
    print(f"Saved {name}.pdf{extra}  size_mm={[round(v * 25.4, 1) for v in fig.get_size_inches()]}")


# ---------------------------------------------------------------------------
# Restrained CPC academic drafting palette & precision mm-coordinate helpers
# ---------------------------------------------------------------------------
_INK = "#1E293B"         # Primary structural slate-black (crisp in grayscale)
_SLATE = "#475569"       # Secondary labels, dimensions, neutral borders
_MUTED = "#64748B"       # Subtle technical annotations & extension lines
_RULE = "#CBD5E1"        # Fine panel dividers & internal hairlines
_CPC_BLUE = "#00669E"    # Deepened Okabe-Ito blue (core physics & pipeline)
_CPC_BLUE_BG = "#EEF5FB" # Subtle slate-blue container fill
_CPC_BLUE_BD = "#4A89B8" # Medium blue accent border / flow arrows
_CPC_TEAL = "#007A5E"    # Deepened Okabe-Ito green (clamped / regular / plugin)
_CPC_VERM = "#C84B11"    # Deepened Okabe-Ito vermilion (active / thermal / loop)
_CPC_VERM_BG = "#FDF4EE" # Soft warm tint for highlighted loop/callout
_CPC_AMBER = "#B86B00"   # High-contrast amber-orange for force densities
_CPC_PLUM = "#8E3B6E"    # Muted plum for axial rotlet torques (distinct in B&W)
_BG_SOFT = "#F8FAFC"     # Ultra-light architectural layer container fill


def _vec_arrow(
    ax: plt.Axes,
    p0: tuple[float, float],
    p1: tuple[float, float],
    color: str = _INK,
    lw: float = 0.9,
    ls: str = "-",
    rad: float = 0.0,
    style: str = "-|>",
    hl: float = 4.2,
    hw: float = 2.4,
    zorder: float = 5,
) -> None:
    """Crisp vector arrow in 1:1 physical mm coordinates."""
    arr = FancyArrowPatch(
        p0,
        p1,
        arrowstyle=f"{style},head_length={hl},head_width={hw}",
        connectionstyle=f"arc3,rad={rad}",
        linewidth=lw,
        linestyle=ls,
        color=color,
        shrinkA=0.0,
        shrinkB=0.0,
        zorder=zorder,
    )
    ax.add_patch(arr)


def _ortho_route(
    ax: plt.Axes,
    pts: list[tuple[float, float]],
    color: str = _SLATE,
    lw: float = 0.85,
    ls: str = "-",
    corner_r: float = 1.4,
    arrow_end: bool = True,
    arrow_start: bool = False,
    hl: float = 4.0,
    hw: float = 2.2,
    zorder: float = 4,
) -> None:
    """Draw a clean 90-degree Manhattan polyline with rounded corners & arrowhead."""
    from matplotlib.path import Path as MplPath

    if len(pts) < 2:
        return
    arr_pts = [np.asarray(p, dtype=float) for p in pts]
    # Shorten terminal segment slightly so the line stops neatly behind the arrowhead base
    end_tip = arr_pts[-1].copy()
    start_tip = arr_pts[0].copy()
    if arrow_end:
        v = arr_pts[-1] - arr_pts[-2]
        L = float(np.linalg.norm(v))
        if L > 1.2:
            arr_pts[-1] = arr_pts[-1] - (v / L) * 1.1
    if arrow_start:
        v = arr_pts[0] - arr_pts[1]
        L = float(np.linalg.norm(v))
        if L > 1.2:
            arr_pts[0] = arr_pts[0] - (v / L) * 1.1

    verts = [arr_pts[0]]
    codes = [MplPath.MOVETO]
    for i in range(1, len(arr_pts) - 1):
        p_prev, p_cur, p_next = arr_pts[i - 1], arr_pts[i], arr_pts[i + 1]
        v1 = p_cur - p_prev
        v2 = p_next - p_cur
        l1, l2 = float(np.linalg.norm(v1)), float(np.linalg.norm(v2))
        r = min(corner_r, 0.45 * l1, 0.45 * l2)
        if r > 0.15:
            q1 = p_cur - (v1 / l1) * r
            q2 = p_cur + (v2 / l2) * r
            verts.extend([q1, p_cur, q2])
            codes.extend([MplPath.LINETO, MplPath.CURVE3, MplPath.CURVE3])
        else:
            verts.append(p_cur)
            codes.append(MplPath.LINETO)
    verts.append(arr_pts[-1])
    codes.append(MplPath.LINETO)

    path_patch = mpatches.PathPatch(
        MplPath(verts, codes),
        facecolor="none",
        edgecolor=color,
        linewidth=lw,
        linestyle=ls,
        capstyle="butt",
        zorder=zorder,
    )
    ax.add_patch(path_patch)

    if arrow_end:
        v = end_tip - np.asarray(pts[-2], dtype=float)
        L = float(np.linalg.norm(v))
        if L > 0:
            base = end_tip - (v / L) * min(2.0, 0.5 * L)
            _vec_arrow(ax, tuple(base), tuple(end_tip), color=color, lw=lw, ls="-", hl=hl, hw=hw, zorder=zorder + 0.2)
    if arrow_start:
        v = start_tip - np.asarray(pts[1], dtype=float)
        L = float(np.linalg.norm(v))
        if L > 0:
            base = start_tip - (v / L) * min(2.0, 0.5 * L)
            _vec_arrow(ax, tuple(base), tuple(start_tip), color=color, lw=lw, ls="-", hl=hl, hw=hw, zorder=zorder + 0.2)


def _draw_shaded_capsule(
    ax: plt.Axes,
    cx: float,
    cy: float,
    hl: float,
    R: float,
    outline_lw: float = 0.95,
    show_ribs: bool = True,
    show_nodes: bool = True,
    zbase: float = 2.0,
) -> None:
    """Draw a vector 3-D-shaded capsule with optional latitude ribs and MRS nodes."""
    th_l = np.linspace(np.pi / 2, 3 * np.pi / 2, 48)
    th_r = np.linspace(-np.pi / 2, np.pi / 2, 48)
    cap_x = np.concatenate([cx - hl + R * np.cos(th_l), cx + hl + R * np.cos(th_r)])
    cap_y = np.concatenate([cy + R * np.sin(th_l), cy + R * np.sin(th_r)])
    clip_poly = mpatches.Polygon(
        np.column_stack([cap_x, cap_y]),
        closed=True,
        facecolor="none",
        edgecolor="none",
        zorder=zbase,
    )
    ax.add_patch(clip_poly)

    # Pure-vector cylindrical-lighting bands clipped to the capsule silhouette
    n_bands = 28
    ys = np.linspace(cy - R - 0.1, cy + R + 0.1, n_bands + 1)
    # Highlight centered around +0.36 R (upper-front lighting)
    c_top = np.array([0.84, 0.90, 0.94])
    c_hi = np.array([0.97, 0.99, 1.00])
    c_mid = np.array([0.86, 0.92, 0.96])
    c_bot = np.array([0.68, 0.78, 0.85])
    for i in range(n_bands):
        ym = 0.5 * (ys[i] + ys[i + 1])
        u = (ym - cy) / R  # [-1, 1]
        if u >= 0.36:
            t = min(1.0, (u - 0.36) / 0.64)
            rgb = (1.0 - t) * c_hi + t * c_top
        elif u >= -0.15:
            t = (0.36 - u) / 0.51
            rgb = (1.0 - t) * c_hi + t * c_mid
        else:
            t = min(1.0, (-0.15 - u) / 0.85)
            rgb = (1.0 - t) * c_mid + t * c_bot
        rect = mpatches.Rectangle(
            (cx - hl - R - 0.2, ys[i]),
            2 * (hl + R) + 0.4,
            ys[i + 1] - ys[i] + 0.04,
            facecolor=tuple(rgb),
            edgecolor="none",
            zorder=zbase + 0.1,
        )
        rect.set_clip_path(clip_poly)
        ax.add_patch(rect)

    # Subtle 3-D elliptical surface latitude ribs
    if show_ribs:
        phi = np.linspace(-np.pi / 2, np.pi / 2, 36)
        for rx_pos in (cx - hl, cx - 0.35 * hl, cx + 0.35 * hl, cx + hl):
            ax.plot(
                rx_pos + 0.22 * R * np.cos(phi),
                cy + R * np.sin(phi),
                color="#7B9BB3",
                lw=0.42,
                alpha=0.55,
                zorder=zbase + 0.3,
            )

    # Crisp outer silhouette
    ax.plot(
        np.append(cap_x, cap_x[0]),
        np.append(cap_y, cap_y[0]),
        color=_INK,
        lw=outline_lw,
        zorder=zbase + 0.6,
    )

    # 3-D-projected MRS surface collocation nodes
    if show_nodes:
        # Rim nodes + front-facing 3-D rings for realistic depth
        s_l = np.linspace(np.pi / 2 + 0.26, 3 * np.pi / 2 - 0.26, 5)
        s_r = np.linspace(-np.pi / 2 + 0.26, np.pi / 2 - 0.26, 5)
        ring_xs = np.linspace(cx - hl, cx + hl, 5)
        px = list(cx - hl + R * np.cos(s_l)) + list(cx + hl + R * np.cos(s_r))
        py = list(cy + R * np.sin(s_l)) + list(cy + R * np.sin(s_r))
        for rxp in ring_xs:
            px.extend([rxp, rxp])
            py.extend([cy + R, cy - R])
        # Front-surface projected nodes
        for rxp in (cx - hl, cx - 0.35 * hl, cx + 0.35 * hl, cx + hl):
            for ang in (-0.52, 0.52):
                px.append(rxp + 0.22 * R * np.cos(ang))
                py.append(cy + R * np.sin(ang))
        # Left & right cap interior front nodes
        px.extend([cx - hl - 0.45 * R, cx - hl - 0.45 * R, cx + hl + 0.45 * R, cx + hl + 0.45 * R])
        py.extend([cy + 0.42 * R, cy - 0.42 * R, cy + 0.42 * R, cy - 0.42 * R])
        ax.scatter(
            px,
            py,
            s=8.0,
            color=_CPC_BLUE,
            edgecolors="white",
            linewidths=0.35,
            zorder=zbase + 0.9,
        )


def _draw_clamp_hatch(ax: plt.Axes, x: float, y: float, width: float = 5.4, zorder: float = 6) -> None:
    """Draw a clean mechanical-engineering hatched clamp wall symbol."""
    x0, x1 = x - 0.5 * width, x + 0.5 * width
    ax.plot([x0, x1], [y, y], color=_INK, lw=1.25, zorder=zorder)
    for hx in np.linspace(x0 + 0.4, x1 - 0.5, 5):
        ax.plot([hx, hx - 0.9], [y, y - 1.2], color=_SLATE, lw=0.55, zorder=zorder)


# ---------------------------------------------------------------------------
# Figure 2 (Sec. 3.1): Modular Software Architecture & Data-Flow Diagram (170 mm)
# ---------------------------------------------------------------------------
def _draw_stage_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    subtitle: str,
    edge: str = _SLATE,
    face: str = "white",
    hdr_face: str = "#EDF2F7",
    hdr_color: str = _INK,
    lw: float = 0.85,
) -> float:
    """Draw a clean CPC layered module box with a restrained light header band."""
    outer = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.0,rounding_size=1.3",
        linewidth=lw,
        edgecolor=edge,
        facecolor=face,
        zorder=2,
    )
    ax.add_patch(outer)
    hdr_h = 8.9
    hdr_clip = mpatches.FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.3",
        facecolor="none", edgecolor="none",
    )
    ax.add_patch(hdr_clip)
    hdr = mpatches.Rectangle(
        (x, y + h - hdr_h),
        w,
        hdr_h,
        facecolor=hdr_face,
        edgecolor="none",
        zorder=2.2,
    )
    hdr.set_clip_path(hdr_clip)
    ax.add_patch(hdr)
    ax.plot([x, x + w], [y + h - hdr_h, y + h - hdr_h], color=edge, lw=0.55, alpha=0.65, zorder=2.4)
    ax.text(
        x + 1.6,
        y + h - 3.1,
        title,
        ha="left",
        va="center",
        fontsize=6.65,
        fontweight="bold",
        color=hdr_color,
        zorder=3,
    )
    ax.text(
        x + 1.6,
        y + h - 6.6,
        subtitle,
        ha="left",
        va="center",
        fontsize=6.0,
        fontfamily="Arial",
        color=_MUTED,
        zorder=3,
    )
    return y + h - hdr_h


def _draw_eco_card(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    lines: list[str],
    accent: str,
) -> None:
    """Draw a restrained white ecosystem module card with a crisp left accent rule."""
    box = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.0,rounding_size=1.2",
        linewidth=0.75,
        edgecolor="#94A3B8",
        facecolor="white",
        zorder=2,
    )
    ax.add_patch(box)
    clip = mpatches.FancyBboxPatch(
        (x, y), w, h, boxstyle="round,pad=0.0,rounding_size=1.2",
        facecolor="none", edgecolor="none",
    )
    ax.add_patch(clip)
    bar = mpatches.Rectangle((x, y), 1.6, h, facecolor=accent, edgecolor="none", zorder=2.5)
    bar.set_clip_path(clip)
    ax.add_patch(bar)
    ax.text(
        x + 3.4,
        y + h - 3.5,
        title,
        ha="left",
        va="center",
        fontsize=6.85,
        fontweight="bold",
        color=accent,
        zorder=3,
    )
    body_top = y + h - 7.7
    for i, ln in enumerate(lines):
        ax.text(
            x + 3.4,
            body_top - i * 4.05,
            ln,
            ha="left",
            va="center",
            fontsize=6.15,
            color=_INK,
            zorder=3,
        )


def fig_architecture() -> None:
    """Main Fig. 2 — CPC layered software architecture & orthogonal data-flow (170 mm)."""
    apply_style()
    W_MM, H_MM = 170.0, 108.0
    fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, W_MM)
    ax.set_ylim(0.0, H_MM)
    ax.set_aspect("equal")
    ax.axis("off")

    # =====================================================================
    # TOP BAND: Species-Agnostic Four-Stage Core Pipeline Container
    # =====================================================================
    core_y0 = 38.2
    core_box = FancyBboxPatch(
        (1.0, core_y0),
        168.0,
        68.4,
        boxstyle="round,pad=0.0,rounding_size=1.8",
        linewidth=0.70,
        linestyle="--",
        edgecolor="#94A3B8",
        facecolor=_BG_SOFT,
        zorder=1,
    )
    ax.add_patch(core_box)
    ax.text(
        3.5,
        103.6,
        "Core Simulation Pipeline",
        ha="left",
        va="center",
        fontsize=7.5,
        fontweight="bold",
        color=_INK,
        zorder=3,
    )
    ax.text(
        39.5,
        103.6,
        "(species-agnostic, base MATLAB R2022a+; bundled MIT S2 Sampling Toolbox)",
        ha="left",
        va="center",
        fontsize=6.2,
        color=_MUTED,
        zorder=3,
    )

    y_st, h_st = 41.2, 48.6

    # --- Stage 1: Config & Validation ---
    s1_x, s1_w = 2.4, 31.5
    s1_b = _draw_stage_box(
        ax, s1_x, y_st, s1_w, h_st,
        "1. Config & Pre-flight", "src/config/",
        edge=_SLATE, face="white", hdr_face="#EDF2F7", hdr_color=_INK,
    )
    for i, txt in enumerate([
        "configs/*.json / inline cfg",
        "load_sim_config.m",
        "validate_simulation_params.m",
    ]):
        ax.text(s1_x + 1.3, s1_b - 4.0 - i * 4.5, txt, ha="left", va="center", fontsize=6.05, color=_INK, zorder=3)
    ax.plot([s1_x + 1.3, s1_x + s1_w - 1.3], [s1_b - 16.5, s1_b - 16.5], color=_RULE, lw=0.55, zorder=3)
    for i, txt in enumerate([
        "• Parametric / custom mode",
        "• Clamped & motor root BCs",
        "• Active drive & bg flow",
        "• Tier-1 / Tier-2 Brownian",
    ]):
        ax.text(s1_x + 1.3, s1_b - 20.5 - i * 4.5, txt, ha="left", va="center", fontsize=6.05, color=_SLATE, zorder=3)

    # --- Stage 2: Geometry & Body Precomputation ---
    s2_x, s2_w = 39.4, 31.2
    s2_b = _draw_stage_box(
        ax, s2_x, y_st, s2_w, h_st,
        "2. Geometry & Precomp", "src/config/, geometry/, core/",
        edge=_SLATE, face="white", hdr_face="#EDF2F7", hdr_color=_INK,
    )
    for i, txt in enumerate([
        "init_coupled_params.m",
        "Capsule (S2 Riesz cache)",
        "Custom equal-chord rods",
    ]):
        ax.text(s2_x + 1.3, s2_b - 4.0 - i * 4.5, txt, ha="left", va="center", fontsize=6.05, color=_INK, zorder=3)
    ax.plot([s2_x + 1.3, s2_x + s2_w - 1.3], [s2_b - 16.5, s2_b - 16.5], color=_RULE, lw=0.55, zorder=3)
    for i, txt in enumerate([
        "build_body_precomp.m",
        "• One-time body-frame",
        r"  Cholesky($\mathbf{M}_{\mathrm{BB}}^{\mathrm{loc}}$) & $\mathbf{L}_{\mathrm{bare}}^{\mathrm{loc}}$",
        r"• Initial state $\mathbf{Z}_0$ & rest modes",
    ]):
        ax.text(s2_x + 1.3, s2_b - 20.5 - i * 4.5, txt, ha="left", va="center", fontsize=6.05, color=_SLATE, zorder=3)

    # --- Stage 3: Coupled EHD & Brownian Solver (visual centerpiece) ---
    s3_x, s3_w = 80.6, 51.4
    s3_b = _draw_stage_box(
        ax, s3_x, y_st, s3_w, h_st,
        "3. Coupled EHD & Brownian Solver", "run_simulation(_HPC_Linux).m (core/physics/math)",
        edge=_CPC_BLUE, face=_CPC_BLUE_BG, hdr_face="#DDECF8", hdr_color="#004C78", lw=1.15,
    )
    # Nested sub-module 3a: Stiff ode15s Accelerated Kernel
    sub_x, sub_w = s3_x + 1.5, s3_w - 3.0
    box_3a = FancyBboxPatch(
        (sub_x, 65.4), sub_w, 13.9,
        boxstyle="round,pad=0.0,rounding_size=1.0",
        linewidth=0.70, edgecolor=_CPC_BLUE_BD, facecolor="white", zorder=2.6,
    )
    ax.add_patch(box_3a)
    ax.text(sub_x + 1.4, 77.0, "Stiff ode15s Accelerated Kernel", ha="left", va="center",
            fontsize=6.4, fontweight="bold", color=_CPC_BLUE, zorder=3)
    ax.text(sub_x + 1.4, 72.7, r"• Block Schur RHS + RSS/Rotlet ($\beta\,=\,\mathrm{√}2$)",
            ha="left", va="center", fontsize=6.0, color=_INK, zorder=3)
    ax.text(sub_x + 1.4, 68.5, "• 3-colour LaggedJacobian + in-call motor solve",
            ha="left", va="center", fontsize=6.0, color=_INK, zorder=3)

    # Nested sub-module 3b: Two-Tier Brownian Sampler
    box_3b = FancyBboxPatch(
        (sub_x, 48.2), sub_w, 13.9,
        boxstyle="round,pad=0.0,rounding_size=1.0",
        linewidth=0.70, edgecolor="#D98B66", facecolor="white", zorder=2.6,
    )
    ax.add_patch(box_3b)
    ax.text(sub_x + 1.4, 59.8, "Two-Tier Brownian Sampler", ha="left", va="center",
            fontsize=6.4, fontweight="bold", color=_CPC_VERM, zorder=3)
    ax.text(sub_x + 1.4, 55.5, "• Tier 1: 6-DOF constant body force (Itô drift)",
            ha="left", va="center", fontsize=6.0, color=_INK, zorder=3)
    ax.text(sub_x + 1.4, 51.3,
            r"• Tier 2: joint probe ($\mathbf{f}_{\mathrm{th}},\,\mathbf{F}_{\mathrm{pili}},\,\mathbf{m}_{\mathrm{pili}}$) + drift fix",
            ha="left", va="center", fontsize=6.0, color=_INK, zorder=3)

    # Clean vertical bidirectional coupling arrow between 3a and 3b
    _vec_arrow(ax, (s3_x + s3_w * 0.5, 62.3), (s3_x + s3_w * 0.5, 65.2),
               color=_SLATE, lw=0.80, style="<|-|>", hl=3.0, hw=1.8, zorder=3.5)

    # Online runtime diagnostic guard strip inside Stage 3 (src/core/, src/physics/)
    guard_box = FancyBboxPatch(
        (sub_x, 42.6), sub_w, 4.3,
        boxstyle="round,pad=0.0,rounding_size=0.8",
        linewidth=0.55, edgecolor=_CPC_BLUE_BD, facecolor="#F5FAFE", zorder=2.6,
    )
    ax.add_patch(guard_box)
    ax.text(
        s3_x + 0.5 * s3_w, 44.75,
        "Guards: residual, rcond, reciprocity, rel_asym",
        ha="center", va="center", fontsize=6.0, color="#004C78", zorder=3,
    )

    # --- Stage 4: Outputs, Visualisation & Post-processing ---
    s4_x, s4_w = 138.0, 29.6
    s4_b = _draw_stage_box(
        ax, s4_x, y_st, s4_w, h_st,
        "4. Output & Post-proc", "src/visualization/",
        edge=_SLATE, face="white", hdr_face="#EDF2F7", hdr_color=_INK,
    )
    for i, txt in enumerate([
        "• .mat, .csv, .json, .log",
        "• Summary PDF/PNG/HTML",
        "• 4-panel MP4 / AVI",
        "• 6-panel GPU + Threads",
        "  flow field (online/offline)",
    ]):
        ax.text(s4_x + 1.4, s4_b - 3.7 - i * 4.05, txt, ha="left", va="center", fontsize=6.0, color=_INK, zorder=3)
    ax.plot([s4_x + 1.4, s4_x + s4_w - 1.4], [s4_b - 22.8, s4_b - 22.8], color=_RULE, lw=0.55, zorder=3)
    ax.text(s4_x + 1.4, s4_b - 26.0, "post_processing/", ha="left", va="center",
            fontsize=6.05, fontweight="bold", color=_SLATE, zorder=3)
    for i, txt in enumerate([
        "• postprocess_cases.m",
        "  (MSD / MSAD Excel)",
        "• render_*_from_results.m",
    ]):
        ax.text(s4_x + 1.4, s4_b - 29.8 - i * 3.85, txt, ha="left", va="center", fontsize=6.0, color=_SLATE, zorder=3)

    # --- Main Left-to-Right Core Data-Flow Arrows ---
    y_flow = y_st + h_st * 0.50
    for xa, xb, tok in [
        (s1_x + s1_w + 0.3, s2_x - 0.3, "cfg"),
        (s2_x + s2_w + 0.3, s3_x - 0.3, "params"),
        (s3_x + s3_w + 0.3, s4_x - 0.3, r"$\mathbf{Z}(t)$"),
    ]:
        _vec_arrow(ax, (xa, y_flow), (xb, y_flow), color=_INK, lw=1.05, hl=4.2, hw=2.4, zorder=5)
        ax.text(0.5 * (xa + xb), y_flow + 2.2, tok, ha="center", va="bottom",
                fontsize=6.2, color=_INK, fontweight="bold", zorder=5)
    # Secondary tokens beneath 2 -> 3 arrow (initial state Z_0 + body_precomp)
    x_23 = 0.5 * (s2_x + s2_w + s3_x)
    ax.text(x_23, y_flow - 2.2, r"$\mathbf{Z}_0$", ha="center", va="top",
            fontsize=6.1, color=_INK, zorder=5)
    ax.text(x_23, y_flow - 6.0, "precomp", ha="center", va="top",
            fontsize=6.0, color=_CPC_BLUE, zorder=5)

    # --- REAL Unobstructed Rectangular Event & Restart Feedback Loop Above Stage 3 ---
    loop_y = 94.6
    _ortho_route(
        ax,
        [(s3_x + s3_w - 7.8, y_st + h_st), (s3_x + s3_w - 7.8, loop_y),
         (s3_x + 7.8, loop_y), (s3_x + 7.8, y_st + h_st)],
        color=_CPC_VERM,
        lw=1.0,
        corner_r=1.5,
        arrow_end=True,
        hl=4.0,
        hw=2.2,
        zorder=5,
    )
    # Split bold prefix & regular specification aligned cleanly on shared typographic baseline
    x_loop_split = 93.4
    ax.text(
        x_loop_split,
        loop_y + 2.3,
        "Event & restart loop: ",
        ha="right",
        va="baseline",
        fontsize=6.2,
        color=_CPC_VERM,
        fontweight="bold",
        zorder=6,
    )
    ax.text(
        x_loop_split,
        loop_y + 2.3,
        r"adaptive_basis_check (SO(3)) & $\mathrm{\Delta} t_B$ restarts",
        ha="left",
        va="baseline",
        fontsize=6.2,
        color=_CPC_VERM,
        zorder=6,
    )

    # =====================================================================
    # BOTTOM BAND: 3 Pluggable Species, HPC Batch & Verification Modules
    # =====================================================================
    y_eco, h_eco = 8.0, 21.0
    _draw_eco_card(
        ax, 1.0, y_eco, 53.6, h_eco,
        "Pluggable Species (chlamydomonas/)",
        [
            r"Inverse → fit: dual-$k$ $1\omega + 2\omega$ gait drive",
            "Zero-twist 3-D OOP drive & SO(3) metrics",
            "Attached via active_moment.type = 'custom'",
        ],
        accent=_CPC_TEAL,
    )
    _draw_eco_card(
        ax, 58.2, y_eco, 53.6, h_eco,
        "Batch & HPC Drivers (batch_sweep/)",
        [
            "batch_repeat_brownian(_HPC_Linux).m",
            "batch_run_from_json.m & batch_sweep_*.m",
            "Auto-sized parfor (1 BLAS/worker, Slurm)",
        ],
        accent=_CPC_BLUE,
    )
    _draw_eco_card(
        ax, 115.4, y_eco, 53.6, h_eco,
        "Verification & Paper Suite",
        [
            "validation/run_cpc_tests.m (21 ~54 s + 4 ext.)",
            "reproduce_paper.m (root), paper/ & thermal/",
            "Benchmarks & post_processing/plot_*.py",
        ],
        accent=_INK,
    )

    # --- Clean 90-degree Orthogonal Routing Bus Between Bottom Layer and Core ---
    # 1. chlamydomonas/ injects custom active_moment handle into Stage 1 cfg -> full pipeline
    _ortho_route(
        ax,
        [(18.0, y_eco + h_eco), (18.0, y_st)],
        color=_CPC_TEAL, lw=0.80, ls="--", corner_r=1.2, arrow_end=True, zorder=4,
    )
    ax.text(19.2, 33.6, "custom handle", ha="left", va="center", fontsize=6.0, color=_CPC_TEAL, zorder=5)

    # 2. batch_sweep/ orchestrates the FULL Core Simulation Pipeline (run_simulation via parfor)
    _ortho_route(
        ax,
        [(85.0, y_eco + h_eco), (85.0, core_y0)],
        color=_CPC_BLUE, lw=0.80, ls="--", corner_r=1.2, arrow_end=True, zorder=4,
    )
    ax.text(86.4, 33.6, "parfor (full pipeline)", ha="left", va="center", fontsize=6.0, color=_CPC_BLUE, zorder=5)

    # 3. validation/ & reproduce_paper.m drive solver/unit tests & audit Stage 4 outputs
    _ortho_route(
        ax,
        [(136.5, y_eco + h_eco), (136.5, 32.4), (124.2, 32.4), (124.2, y_st)],
        color=_SLATE, lw=0.80, ls="--", corner_r=1.2, arrow_end=True, zorder=4,
    )
    ax.text(125.5, 35.0, "test runs", ha="left", va="center", fontsize=6.0, color=_SLATE, zorder=5)
    _ortho_route(
        ax,
        [(152.5, y_eco + h_eco), (152.5, y_st)],
        color=_SLATE, lw=0.80, ls="--", corner_r=1.2, arrow_end=False, arrow_start=True, zorder=4,
    )
    ax.text(153.7, 33.6, "audit & plots", ha="left", va="center", fontsize=6.0, color=_SLATE, zorder=5)

    # =====================================================================
    # BOTTOM LEGEND STRIP (CPC explicit arrow semantics)
    # =====================================================================
    y_leg = 2.9
    _vec_arrow(ax, (1.2, y_leg), (7.2, y_leg), color=_INK, lw=1.0, hl=3.6, hw=2.0, zorder=5)
    ax.text(8.4, y_leg, "Core execution & data flow", ha="left", va="center", fontsize=6.05, color=_SLATE)

    _vec_arrow(ax, (45.2, y_leg), (51.2, y_leg), color=_SLATE, lw=0.85, ls="--", hl=3.6, hw=2.0, zorder=5)
    ax.text(52.4, y_leg, "Pluggable interface / orchestration", ha="left", va="center", fontsize=6.05, color=_SLATE)

    _ortho_route(
        ax,
        [(104.2, y_leg - 0.7), (104.2, y_leg + 0.9), (98.2, y_leg + 0.9), (98.2, y_leg - 0.9)],
        color=_CPC_VERM, lw=0.90, corner_r=0.55, arrow_end=True, hl=3.0, hw=1.7, zorder=5,
    )
    ax.text(105.5, y_leg, "Event / Brownian restart loop", ha="left", va="center", fontsize=6.05, color=_CPC_VERM)

    ax.text(169.0, y_leg, "Optional: PCT, GPU, Python 3", ha="right", va="center",
            fontsize=6.0, fontstyle="italic", color=_MUTED)

    save_all(fig, "fig_architecture", save_svg=True)


# ---------------------------------------------------------------------------
# Figure 1 (Sec. 2): Physical Model, Discretisation & Two-Tier Brownian (170 mm)
# ---------------------------------------------------------------------------
def _draw_3d_triad(
    ax: plt.Axes,
    origin: np.ndarray,
    t_vec: np.ndarray,
    n_vec: np.ndarray,
    b_vec: np.ndarray,
    scale: float,
    cols: tuple[str, str, str],
    lw: float = 0.95,
    zorder: float = 6,
) -> None:
    """Draw a 3-D perspective orthonormal frame (d1, d2, d3) at origin."""
    for vec, col in zip((t_vec, n_vec, b_vec), cols):
        tip = origin + scale * vec
        _vec_arrow(ax, tuple(origin), tuple(tip), color=col, lw=lw, hl=3.4, hw=2.0, zorder=zorder)


def fig_physical_model() -> None:
    """Main Fig. 1 — Three-panel physical model & discretisation schematic (170 mm)."""
    apply_style()
    W_MM, H_MM = 170.0, 88.0
    fig = plt.figure(figsize=(W_MM * MM, H_MM * MM))
    ax = fig.add_axes([0.0, 0.0, 1.0, 1.0])
    ax.set_xlim(0.0, W_MM)
    ax.set_ylim(0.0, H_MM)
    ax.set_aspect("equal")
    ax.axis("off")

    # Clean unboxed journal panel dividers (pure white canvas — no UI cards)
    for xv in (78.0, 122.6):
        ax.plot([xv, xv], [2.5, 82.0], color=_RULE, lw=0.60, zorder=1)

    # Row-aligned bold panel letters (8.5 pt matching Figs. 3-13) & pure bold Arial titles
    panel_headers = [
        (1.0, "a", "Coupled MRS / RSS / Rotlet model"),
        (79.8, "b", "Kirchhoff rod & SO(3) basis"),
        (124.4, "c", "Two-tier Brownian forcing"),
    ]
    for px, let, title in panel_headers:
        ax.text(px, 86.2, f"({let})", ha="left", va="top", fontsize=8.5, fontweight="bold", color=_INK)
        ax.text(px + 6.2, 85.9, title, ha="left", va="top", fontsize=7.2, fontweight="bold", color=_SLATE)

    # =====================================================================
    # PANEL (a): 3-D Shaded MRS Capsule + Clamped & Motor RSS Appendages
    # =====================================================================
    cx, cy = 23.0, 42.5
    hl, R = 8.0, 5.9
    _draw_shaded_capsule(ax, cx, cy, hl, R, outline_lw=0.95, show_ribs=True, show_nodes=True, zbase=2.0)

    # Regularised MRS blob highlight on lower-left cap node (crisp vector leader)
    bx, by = cx - hl - R * np.cos(0.62), cy - R * np.sin(0.62)
    blob = mpatches.Circle(
        (bx, by), 2.5, facecolor=SKY, alpha=0.24, edgecolor=_CPC_BLUE, lw=0.75, ls="--", zorder=3.5,
    )
    ax.add_patch(blob)
    _vec_arrow(ax, (8.2, 24.4), (bx - 0.8, by - 2.6), color=_CPC_BLUE, lw=0.75, hl=3.4, hw=1.9, zorder=6)
    ax.text(1.4, 23.4, r"MRS blob $\varepsilon_{\mathrm{body}}$", ha="left", va="top",
            fontsize=6.35, color=_CPC_BLUE, zorder=6)

    # Body COM, quaternion, translation V & rotation Omega
    ax.scatter([cx], [cy], s=18, color=_INK, zorder=6)
    ax.text(cx + 1.3, cy - 0.1, r"$\mathbf{X}_{\mathrm{cm}},\,\mathbf{q}$",
            ha="left", va="center", fontsize=6.5, color=_INK, zorder=6)
    _vec_arrow(ax, (cx - 0.8, cy + 1.0), (cx - 7.4, cy + 10.8), color=_INK, lw=1.05, hl=4.2, hw=2.4, zorder=6)
    ax.text(cx - 8.0, cy + 11.4, r"$\mathbf{V}$", ha="right", va="bottom",
            fontsize=7.0, color=_INK, zorder=6)
    # Curved angular-velocity arc around V/body axis
    om_arc = FancyArrowPatch(
        (cx - 6.3, cy + 6.9), (cx - 2.3, cy + 8.8),
        connectionstyle="arc3,rad=0.55",
        arrowstyle="-|>,head_length=3.2,head_width=1.8",
        color=_SLATE, lw=0.80, zorder=6,
    )
    ax.add_patch(om_arc)
    ax.text(cx - 1.7, cy + 9.2, r"$\mathbf{\Omega}$", ha="left", va="bottom",
            fontsize=7.0, color=_SLATE, zorder=6)

    # Background flow streamlines (top-left)
    for y_bg in (73.8, 70.0, 66.2):
        _vec_arrow(ax, (2.0, y_bg), (15.0, y_bg), color=_CPC_BLUE_BD, lw=0.80, hl=3.6, hw=2.0, zorder=4)
    ax.text(8.5, 75.2, r"$\mathbf{u}_{\mathrm{bg}}(\mathbf{x})$", ha="center", va="bottom",
            fontsize=6.8, color=_CPC_BLUE, zorder=5)

    # Gravity arrow (left margin)
    _vec_arrow(ax, (4.8, 58.8), (4.8, 48.4), color=_SLATE, lw=0.95, hl=4.0, hw=2.2, zorder=5)
    ax.text(4.8, 47.0, r"$-E_g\hat{\mathbf{g}}$", ha="center", va="top", fontsize=6.7, color=_SLATE)

    # Engineering dimension lines for 2 L_0
    x_left, x_right = cx - hl - R, cx + hl + R
    y_dim = 31.6
    ax.plot([x_left, x_left], [cy - 0.3, y_dim - 1.0], color=_MUTED, lw=0.45, ls=":", zorder=2)
    ax.plot([x_right, x_right], [cy - 0.3, y_dim - 1.0], color=_MUTED, lw=0.45, ls=":", zorder=2)
    _vec_arrow(ax, (x_left, y_dim), (x_right, y_dim), color=_MUTED, lw=0.65, style="<|-|>", hl=3.0, hw=1.6, zorder=4)
    ax.text(cx, y_dim, r" $2L_0$ ", ha="center", va="center", fontsize=6.4, color=_INK,
            bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none"), zorder=5)
    ax.text(cx, y_dim - 2.4, r"($N_{\mathrm{body}}$ MRS nodes)", ha="center", va="top",
            fontsize=6.1, color=_SLATE)

    # --- Upper Appendage: Clamped Passive/Active Pilus ---
    rx_cl, ry_cl = cx + 2.4, cy + R + 0.2
    _draw_clamp_hatch(ax, rx_cl, ry_cl, width=5.2, zorder=5.5)
    s_f2 = np.linspace(0.0, 1.0, 6)
    x_f2 = rx_cl + 0.4 + 14.0 * (s_f2 ** 1.35)
    y_f2 = ry_cl + 1.4 + 21.8 * s_f2
    ax.plot(x_f2, y_f2, color=_CPC_TEAL, lw=1.65, zorder=4.5)
    ax.scatter(x_f2, y_f2, s=13, color="white", edgecolors=_CPC_TEAL, linewidths=0.85, zorder=5.5)
    ax.text(rx_cl + 5.8, ry_cl + 5.9, "clamped\n" + r"$(\theta_1,\phi_1,\psi_1)$",
            ha="left", va="center", fontsize=6.35, color=_CPC_TEAL, linespacing=1.20)

    # --- Right-Pole Appendage: free_torsion Motor Flagellum (RSS + Rotlet) ---
    dis_vis = 4.2
    x_root = x_right + dis_vis
    s_f1 = np.linspace(0.0, 1.0, 7)
    x_f1 = x_root + 31.0 * s_f1
    y_f1 = cy + 3.7 * np.sin(2.05 * np.pi * s_f1) * (s_f1 ** 0.75)

    # Clean root gap dis bracket
    ax.plot([x_right, x_right], [cy - 1.5, cy - 7.5], color=_MUTED, lw=0.5, ls=":")
    ax.plot([x_root, x_root], [cy - 1.5, cy - 7.5], color=_MUTED, lw=0.5, ls=":")
    _vec_arrow(ax, (x_right, cy - 6.4), (x_root, cy - 6.4), color=_INK, lw=0.65, style="<|-|>", hl=2.6, hw=1.5, zorder=5)
    ax.text(0.5 * (x_right + x_root), cy - 8.1, r"$\mathrm{dis}$", ha="center", va="top",
            fontsize=6.35, color=_INK)

    # Rotary motor torque ring around root
    mot_arc = FancyArrowPatch(
        (x_root - 0.2, cy + 3.3), (x_root - 0.2, cy - 3.3),
        connectionstyle="arc3,rad=0.62",
        arrowstyle="-|>,head_length=3.6,head_width=2.1",
        color=_CPC_VERM, lw=1.05, zorder=6,
    )
    ax.add_patch(mot_arc)
    ax.text(x_root + 3.0, cy - 14.5,
            "free_torsion motor\n" + r"$\mathrm{\Gamma}_{\mathrm{eff}}(\omega_{\mathrm{rel}})$",
            ha="center", va="top", fontsize=6.25, color=_CPC_VERM, linespacing=1.20)

    # Highlighted translucent regularisation sleeve around segment j (nodes 3 -> 4)
    p3, p4 = np.array([x_f1[3], y_f1[3]]), np.array([x_f1[4], y_f1[4]])
    seg_v = p4 - p3
    seg_u = seg_v / np.linalg.norm(seg_v)
    seg_n = np.array([-seg_u[1], seg_u[0]])
    r_sl = 1.45
    sleeve = mpatches.Polygon(
        [p3 + r_sl * seg_n, p4 + r_sl * seg_n, p4 - r_sl * seg_n, p3 - r_sl * seg_n],
        closed=True, facecolor=SKY, alpha=0.22, edgecolor=_CPC_BLUE_BD, lw=0.55, ls=":", zorder=3.8,
    )
    ax.add_patch(sleeve)

    # RSS straight segments & nodes
    ax.plot(x_f1, y_f1, color=_CPC_BLUE, lw=1.65, zorder=4.5)
    ax.scatter(x_f1, y_f1, s=13, color="white", edgecolors=_CPC_BLUE, linewidths=0.85, zorder=5.5)

    # Piecewise-linear nodal force densities f_0, f_1 on segment j with connecting envelope
    f_tips = []
    for idx_f, flab, fh in ((3, r"$\mathbf{f}_0$", 8.0), (4, r"$\mathbf{f}_1$", 6.2)):
        tip = (x_f1[idx_f] + 1.0, y_f1[idx_f] + fh)
        f_tips.append(tip)
        _vec_arrow(ax, (x_f1[idx_f], y_f1[idx_f]), tip, color=_CPC_AMBER, lw=0.95, hl=3.6, hw=2.0, zorder=6)
        ax.text(tip[0] + 0.3, tip[1] + 0.9, flab, ha="center", va="bottom",
                fontsize=6.6, color=_CPC_AMBER)
    ax.plot([f_tips[0][0], f_tips[1][0]], [f_tips[0][1], f_tips[1][1]],
            color=_CPC_AMBER, lw=0.65, ls="--", alpha=0.8, zorder=5.5)

    # Axial rotlet torque density ring on segment 4 -> 5
    mx5, my5 = 0.5 * (x_f1[4] + x_f1[5]), 0.5 * (y_f1[4] + y_f1[5])
    rot_arc = FancyArrowPatch(
        (mx5 - 0.6, my5 - 2.5), (mx5 + 1.2, my5 + 2.5),
        connectionstyle="arc3,rad=0.72",
        arrowstyle="-|>,head_length=3.3,head_width=1.9",
        color=_CPC_PLUM, lw=0.95, zorder=6.2,
    )
    ax.add_patch(rot_arc)
    ax.text(mx5 + 1.4, my5 - 4.4, r"Rotlet $m_j\mathbf{d}_{3,j}$",
            ha="center", va="top", fontsize=6.3, color=_CPC_PLUM)

    ax.text(63.2, 23.0, r"RSS ($\varepsilon_{\mathrm{pili}}\,=\,\mathrm{√}2\,r_{\mathrm{pili}}$)",
            ha="center", va="top", fontsize=6.35, color=_CPC_BLUE)

    # Non-local hydrodynamic coupling arc in open upper-right region of Panel (a)
    coupl_arc = FancyArrowPatch(
        (x_f2[3] + 1.8, y_f2[3] - 1.2), (x_f1[2] - 0.5, y_f1[2] + 3.2),
        connectionstyle="arc3,rad=-0.28",
        arrowstyle="<|-|>,head_length=3.4,head_width=1.9",
        color=_MUTED, lw=0.75, ls="--", zorder=3.5,
    )
    ax.add_patch(coupl_arc)
    ax.text(60.2, 65.5,
            "Non-local coupling\n" + r"$\mathbf{M}_{ij},\,\mathbf{C}_{\mathrm{fwd/rev}},\,\mathbf{M}_{\mathrm{twist}}$",
            ha="center", va="center", fontsize=6.3, color=_SLATE, linespacing=1.26)

    # Clean unboxed minimal governing-system strip at bottom of Panel (a)
    ax.plot([2.2, 75.8], [12.4, 12.4], color=_RULE, lw=0.55, zorder=2)
    ax.text(
        39.0, 7.0,
        r"$\mathbf{L}\dot{\mathbf{z}} = \mathbf{R}$,  $\mathbf{L} = -\mathbf{B}\mathbf{A}\mathbf{Q}$"
        + "  |  "
        + r"$\mathbf{W}_f\mathbf{C}_{\mathrm{forward}} = \mathbf{C}_{\mathrm{reverse}}^{\mathsf{T}}\mathbf{W}_m$",
        ha="center", va="center", fontsize=6.25, color=_INK, zorder=5,
    )

    # =====================================================================
    # PANEL (b): 3-D Kirchhoff Stencil & Adaptive SO(3) Basis Switch
    # =====================================================================
    # --- Top Half: 3-D perspective segment & nodal SVD triads ---
    p_im1 = np.array([82.8, 52.8])
    p_i = np.array([99.5, 62.0])
    p_ip1 = np.array([117.5, 63.5])
    ax.plot([p_im1[0], p_i[0], p_ip1[0]], [p_im1[1], p_i[1], p_ip1[1]],
            color=_CPC_BLUE, lw=2.0, solid_capstyle="round", zorder=3.5)
    ax.scatter(
        [p_im1[0], p_i[0], p_ip1[0]],
        [p_im1[1], p_i[1], p_ip1[1]],
        s=[20, 32, 20],
        color=["white", _CPC_VERM, "white"],
        edgecolors=[_CPC_BLUE, _INK, _CPC_BLUE],
        linewidths=0.9,
        zorder=5.5,
    )
    ax.text(p_im1[0] - 0.6, p_im1[1] + 2.3, r"$\mathbf{x}_{i-1}$", ha="center", va="bottom", fontsize=6.5, color=_INK)
    ax.text(p_i[0] + 1.9, p_i[1] - 2.6, r"node $i$", ha="left", va="top",
            fontsize=6.5, color=_CPC_VERM)
    ax.text(p_ip1[0] - 0.4, p_ip1[1] - 2.7, r"$\mathbf{x}_{i+1}$", ha="center", va="top", fontsize=6.5, color=_INK)

    # Segment length bracket Delta s_k below segment i-1
    v_s1 = p_i - p_im1
    u_s1 = v_s1 / np.linalg.norm(v_s1)
    n_s1 = np.array([u_s1[1], -u_s1[0]])  # outward downward normal
    b0 = p_im1 + 4.8 * n_s1
    b1 = p_i + 4.8 * n_s1
    ax.plot([p_im1[0] + 1.2 * n_s1[0], b0[0] + 0.8 * n_s1[0]],
            [p_im1[1] + 1.2 * n_s1[1], b0[1] + 0.8 * n_s1[1]], color=_MUTED, lw=0.45, ls=":")
    ax.plot([p_i[0] + 1.2 * n_s1[0], b1[0] + 0.8 * n_s1[0]],
            [p_i[1] + 1.2 * n_s1[1], b1[1] + 0.8 * n_s1[1]], color=_MUTED, lw=0.45, ls=":")
    _vec_arrow(ax, tuple(b0), tuple(b1), color=_MUTED, lw=0.6, style="<|-|>", hl=2.6, hw=1.5, zorder=4)
    bm = 0.5 * (b0 + b1) + 2.6 * n_s1
    ax.text(bm[0] + 1.0, bm[1], r"$\mathrm{\Delta} s_k$", ha="center", va="center", fontsize=6.4, color=_SLATE)

    # True 3-D perspective triads (d3 tangent, d1 normal, d2 oblique out-of-plane)
    def seg_triad_vecs(pa: np.ndarray, pb: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        t = pb - pa
        t = t / np.linalg.norm(t)
        n = np.array([-t[1], t[0]])
        b = np.array([-0.55, -0.45])  # clean foreshortened 3-D depth axis
        return t, n, b

    m1 = 0.5 * (p_im1 + p_i)
    m2 = 0.5 * (p_i + p_ip1)
    t1, n1, b1v = seg_triad_vecs(p_im1, p_i)
    t2, n2, b2v = seg_triad_vecs(p_i, p_ip1)
    tn, nn, bnv = seg_triad_vecs(p_im1, p_ip1)

    _draw_3d_triad(ax, m1, t1, n1, b1v, 5.8, (_CPC_BLUE, _CPC_TEAL, _MUTED), lw=0.90, zorder=6)
    _draw_3d_triad(ax, m2, t2, n2, b2v, 5.8, (_CPC_BLUE, _CPC_TEAL, _MUTED), lw=0.90, zorder=6)
    _draw_3d_triad(ax, p_i, tn, nn, bnv, 7.0, (_CPC_VERM, _CPC_VERM, "#D98B66"), lw=1.05, zorder=6.5)

    ax.text(m1[0] - 4.8, m1[1] + 6.4, r"seg $i\!-\!1$" + "\n" + r"$\mathbf{d}_{\alpha,i-1}$",
            ha="center", va="bottom", fontsize=6.2, color=_CPC_BLUE, linespacing=1.18)
    ax.text(m2[0] + 6.5, m2[1] + 4.4, r"seg $i$" + "\n" + r"$\mathbf{d}_{\alpha,i}$",
            ha="center", va="bottom", fontsize=6.2, color=_CPC_BLUE, linespacing=1.18)
    ax.text(p_i[0] - 1.6, p_i[1] + 9.4, r"SVD mean $\mathbf{d}_\alpha^{(i)}$",
            ha="center", va="bottom", fontsize=6.5, color=_CPC_VERM)

    # Concise unboxed central-difference relation (pure Arial · & upright Delta)
    ax.text(
        100.3, 42.2,
        r"$\kappa_1 = \mathbf{d}_3^{(i)}\mathrm{·}(\mathbf{d}_{2,i} - \mathbf{d}_{2,i-1}) / \mathrm{\Delta} s_k$"
        + "\n" + r"Collocated $O(\mathrm{\Delta} s_k^2)$ interior stencil",
        ha="center", va="center", fontsize=6.25, color=_INK, linespacing=1.35,
    )

    # Subtle horizontal separator inside Panel (b)
    ax.plot([80.0, 120.8], [35.6, 35.6], color=_RULE, lw=0.55, ls="--", zorder=2)

    # --- Bottom Half: 3-D Polar Exclusion Cone & Adaptive SO(3) Basis Switch ---
    ax.text(100.3, 33.6, "Adaptive SO(3) basis switch (det = +1)",
            ha="center", va="top", fontsize=6.5, fontweight="bold", color=_INK)

    # Left: 3-D wireframe polar exclusion cone
    ox, oy = 89.2, 10.8
    cone_h = 12.2
    cone_rx, cone_ry = 4.3, 1.25
    ax.fill(
        [ox, ox - cone_rx, ox + cone_rx],
        [oy, oy + cone_h, oy + cone_h],
        facecolor=_CPC_VERM, alpha=0.13, edgecolor="none", zorder=2,
    )
    ax.plot([ox, ox - cone_rx], [oy, oy + cone_h], color=_CPC_VERM, lw=0.70, zorder=3)
    ax.plot([ox, ox + cone_rx], [oy, oy + cone_h], color=_CPC_VERM, lw=0.70, zorder=3)
    # 3-D elliptical rim (solid front, dashed back)
    phi_f = np.linspace(np.pi, 2 * np.pi, 32)
    phi_b = np.linspace(0, np.pi, 32)
    ax.plot(ox + cone_rx * np.cos(phi_f), oy + cone_h + cone_ry * np.sin(phi_f),
            color=_CPC_VERM, lw=0.70, zorder=4)
    ax.plot(ox + cone_rx * np.cos(phi_b), oy + cone_h + cone_ry * np.sin(phi_b),
            color=_CPC_VERM, lw=0.55, ls="--", alpha=0.7, zorder=2.5)
    # Pole axis e_z and vector inside cone
    _vec_arrow(ax, (ox, oy), (ox, oy + cone_h + 3.0), color=_MUTED, lw=0.75, ls="--", hl=3.2, hw=1.8, zorder=3.5)
    ax.text(ox - 1.2, oy + cone_h + 2.6, r"$\hat{\mathbf{e}}_z$", ha="right", va="center", fontsize=6.2, color=_MUTED)
    _vec_arrow(ax, (ox, oy), (ox + 2.4, oy + 11.1), color=_CPC_VERM, lw=1.15, hl=3.8, hw=2.1, zorder=5)
    ax.text(ox, 8.6, r"$\theta_j < \theta_{\mathrm{sw}}$" + "\n(near pole)",
            ha="center", va="top", fontsize=6.15, color=_CPC_VERM, linespacing=1.15)

    # Center: SO(3) rotation arrow
    _vec_arrow(ax, (95.6, 18.0), (104.6, 18.0), color=_CPC_BLUE, lw=1.05, rad=-0.22, hl=4.0, hw=2.2, zorder=5)
    ax.text(100.1, 20.9, r"$\mathbf{R}_{\mathrm{basis}}$", ha="center", va="bottom",
            fontsize=6.6, color=_CPC_BLUE)

    # Right: Rotated regular frame (theta'_j ~ pi/2)
    nx, ny = 110.2, 10.8
    _vec_arrow(ax, (nx, ny), (nx, ny + cone_h + 2.5), color=_MUTED, lw=0.75, ls="--", hl=3.2, hw=1.8, zorder=3.5)
    ax.text(nx - 1.2, ny + cone_h + 2.2, r"$\hat{\mathbf{e}}\mathrm{′}_z$", ha="right", va="center", fontsize=6.2, color=_MUTED)
    ax.plot([nx, nx + 9.8], [ny, ny], color=_RULE, lw=0.65, ls=":", zorder=2)
    _vec_arrow(ax, (nx, ny), (nx + 9.0, ny + 2.5), color=_CPC_TEAL, lw=1.15, hl=3.8, hw=2.1, zorder=5)
    # Right-angle cue near equator
    ang_arc = FancyArrowPatch(
        (nx, ny + 3.8), (nx + 3.7, ny + 1.0),
        connectionstyle="arc3,rad=-0.35", arrowstyle="-", color=_CPC_TEAL, lw=0.60, zorder=4,
    )
    ax.add_patch(ang_arc)
    ax.text(nx + 4.0, 8.6, r"$\theta\mathrm{′}_j \approx \pi/2$" + "\n(regular)",
            ha="center", va="top", fontsize=6.15, color=_CPC_TEAL, linespacing=1.15)

    # =====================================================================
    # PANEL (c): Two-Tier Brownian Dynamics (clean accent bars, no UI cards)
    # =====================================================================
    # --- Top: Tier 1 — Body 6-DOF Constant Force ---
    ax.plot([124.8, 124.8], [46.0, 78.6], color=_CPC_BLUE, lw=2.0, solid_capstyle="butt", zorder=4)
    ax.text(127.0, 78.7, "Tier 1: Body 6-DOF force", ha="left", va="top",
            fontsize=6.7, fontweight="bold", color=_CPC_BLUE)

    mx1, my1 = 134.8, 66.2
    _draw_shaded_capsule(ax, mx1, my1, 3.5, 2.4, outline_lw=0.75, show_ribs=False, show_nodes=False, zbase=2.5)
    s_m1 = np.linspace(0.0, 1.0, 16)
    ax.plot(mx1 + 6.1 + 19.5 * s_m1, my1 + 1.1 * np.sin(np.pi * s_m1),
            color=_CPC_BLUE, lw=1.35, zorder=4)
    _vec_arrow(ax, (mx1, my1), (mx1 - 4.6, my1 + 6.6), color=_CPC_VERM, lw=1.05, hl=3.8, hw=2.1, zorder=6)
    ax.text(mx1 - 2.4, my1 + 7.0, r"$\mathbf{f}_{\mathrm{th}}$", ha="left", va="bottom",
            fontsize=6.7, color=_CPC_VERM)
    t1_arc = FancyArrowPatch(
        (mx1 - 3.4, my1 + 2.9), (mx1 - 0.5, my1 + 4.6),
        connectionstyle="arc3,rad=0.55",
        arrowstyle="-|>,head_length=2.8,head_width=1.6",
        color=_CPC_VERM, lw=0.75, zorder=6,
    )
    ax.add_patch(t1_arc)

    ax.text(
        127.0, 56.8,
        r"$\mathbf{f}_{\mathrm{th}} = \mathbf{M}_{\mathrm{eff}}^{-1}\delta\mathbf{U}/\mathrm{\Delta} t_B$ (const. on $\mathrm{\Delta} t_B$)",
        ha="left", va="center", fontsize=6.1, color=_INK,
    )
    ax.text(
        127.0, 52.3,
        "Smooth root (no kink)",
        ha="left", va="center", fontsize=6.1, color=_SLATE,
    )
    ax.text(
        127.0, 47.8,
        "Implicit Itô drift (exact for rigid bodies)",
        ha="left", va="center", fontsize=6.1, color=_SLATE,
    )

    # Subtle horizontal separator inside Panel (c)
    ax.plot([124.4, 168.8], [43.2, 43.2], color=_RULE, lw=0.55, ls="--", zorder=2)

    # --- Bottom: Tier 2 — Joint Body + Slow Bending Modes ---
    ax.plot([124.8, 124.8], [3.5, 40.4], color=_CPC_VERM, lw=2.0, solid_capstyle="butt", zorder=4)
    ax.text(127.0, 38.6, "Tier 2: Body + slow modes", ha="left", va="baseline",
            fontsize=6.7, fontweight="bold", color=_CPC_VERM)
    ax.text(157.8, 38.6, r"($a_1,\dots,a_n$)", ha="left", va="baseline",
            fontsize=6.1, color=_CPC_VERM)

    mx2, my2 = 133.8, 28.4
    _draw_shaded_capsule(ax, mx2, my2, 3.1, 2.1, outline_lw=0.75, show_ribs=False, show_nodes=False, zbase=2.5)
    s_m2 = np.linspace(0.0, 1.0, 24)
    xp2 = mx2 + 5.4 + 23.2 * s_m2
    yp2 = my2 + 3.6 * np.sin(1.30 * np.pi * s_m2) * (s_m2 ** 0.85)
    # Dashed rest-state straight reference line
    ax.plot([xp2[0], xp2[-1]], [my2, my2], color=_MUTED, lw=0.55, ls=":", zorder=2.5)
    ax.plot(xp2, yp2, color=_CPC_BLUE, lw=1.45, zorder=4)
    # Co-rotating centreline force density arrows
    for ii, dy_f in ((5, 5.2), (15, -5.0), (21, 5.2)):
        _vec_arrow(ax, (xp2[ii], yp2[ii]), (xp2[ii] - 0.5, yp2[ii] + dy_f),
                   color=_CPC_AMBER, lw=0.90, hl=3.3, hw=1.8, zorder=5.5)
    ax.text(xp2[21] - 0.3, yp2[21] + 5.7, r"$\mathbf{F}_{\mathrm{pili}}$", ha="center", va="bottom",
            fontsize=6.45, color=_CPC_AMBER)
    # Balancing axial torque density ring (clear of force arrows)
    t2_arc = FancyArrowPatch(
        (xp2[10] - 0.4, yp2[10] - 2.1), (xp2[10] + 0.9, yp2[10] + 2.1),
        connectionstyle="arc3,rad=0.75",
        arrowstyle="-|>,head_length=2.8,head_width=1.6",
        color=_CPC_PLUM, lw=0.85, zorder=6,
    )
    ax.add_patch(t2_arc)
    ax.text(xp2[10] + 0.3, yp2[10] + 3.0, r"$\mathbf{m}_{\mathrm{pili}}$", ha="center", va="bottom",
            fontsize=6.45, color=_CPC_PLUM)

    ax.text(
        127.0, 16.9,
        r"Constrained probe ($\mathbf{A}_{\mathrm{hold}}^{\mathsf{T}}\dot{\mathbf{x}} = \mathbf{0}$)",
        ha="left", va="center", fontsize=6.1, color=_INK,
    )
    ax.text(
        127.0, 12.3,
        r"Co-rotating $\mathbf{F}_{\mathrm{pili}},\,\mathbf{m}_{\mathrm{pili}}$; drift fix $-\tilde{k}_B T\mathbf{c}$",
        ha="left", va="center", fontsize=6.1, color=_INK,
    )
    # Render Window line with Windows-native Segoe UI Symbol (fallback DejaVu Sans) for ≲
    # so neither PDF nor SVG depends on uninstalled STIXGeneral.
    sym_font = ["Segoe UI Symbol", "DejaVu Sans"]
    y_win = 6.9
    ax.text(127.0, y_win, r"Window: $\tau_{\mathrm{det}}$", ha="left", va="baseline", fontsize=6.1, color=_SLATE)
    ax.text(140.4, y_win - 0.1, "\u2272", ha="center", va="baseline", fontsize=6.1, fontfamily=sym_font, color=_SLATE)
    ax.text(142.0, y_win, r"$\mathrm{\Delta} t_B$", ha="left", va="baseline", fontsize=6.1, color=_SLATE)
    ax.text(146.4, y_win - 0.1, "\u2272", ha="center", va="baseline", fontsize=6.1, fontfamily=sym_font, color=_SLATE)
    ax.text(147.9, y_win, r"$\tau_{\mathrm{slow}}/4$", ha="left", va="baseline", fontsize=6.1, color=_SLATE)

    save_all(fig, "fig_physical_model", save_svg=True)


# ---------------------------------------------------------------------------
# Figure 9: Multi-worker parfor Strong Scaling & GPU Flow-Field (190 mm)
# ---------------------------------------------------------------------------
def fig_parallel_and_gpu() -> None:
    par = pd.read_csv(CPC_DIR / "parallel_scaling_benchmark.csv")
    flw = pd.read_csv(CPC_DIR / "flowfield_gpu_benchmark.csv")

    p1t = par[par["blas_threads_per_worker"] == 1].sort_values("n_workers")
    pdef = par[par["mode"] == "serial_default_blas"].iloc[0]

    apply_cpc_style()
    fig, axes = plt.subplots(
        1, 3, figsize=(W170, 62 * MM), layout="constrained",
        gridspec_kw={"width_ratios": [1.05, 0.95, 1.15]},
    )

    # (a) parfor strong scaling speedup
    ax = axes[0]
    w = p1t["n_workers"].to_numpy(dtype=float)
    sp = p1t["speedup_vs_1w1t"].to_numpy(dtype=float)
    ax.plot(w, w, color=GREY, ls="--", lw=0.85, label="Ideal linear")
    ax.plot(w, sp, color=BLUE, lw=1.2, label="parfor (1 BLAS/worker)", **marker_style(BLUE, "o", size=4.6))
    ax.plot(
        [1.0], [float(pdef["speedup_vs_1w1t"])], lw=0,
        label="Serial (24 BLAS threads)", **marker_style(ORANGE, "s", size=4.8),
    )
    ann_pos = {2: (2, -9, "center", "top"), 4: (7, -7, "left", "top"), 8: (0, 5, "center", "bottom"), 16: (-3, 5, "right", "bottom")}
    for xi, yi in zip(w, sp):
        xi_i = int(round(xi))
        if xi_i in ann_pos:
            dx_pt, dy_pt, ha_a, va_a = ann_pos[xi_i]
            ax.annotate(
                f"{yi:.2f}x", xy=(xi, yi), xytext=(dx_pt, dy_pt),
                textcoords="offset points", ha=ha_a, va=va_a,
                fontsize=6.3, color=NAVY, fontweight="bold",
            )
    ax.set_xlabel("Number of parfor workers")
    ax.set_ylabel("Speedup vs 1 worker (1 BLAS)")
    ax.set_xticks([1, 2, 4, 8, 16])
    ax.set_xlim(0.2, 17.4)
    ax.set_ylim(-1.1, 17.5)
    ax.legend(loc="upper left", fontsize=6.2, handlelength=1.4)
    polish_ax(ax)

    # (b) Parallel efficiency (%)
    ax = axes[1]
    eff = p1t["efficiency_pct"].to_numpy(dtype=float)
    xpos = np.arange(len(w))
    bars = ax.bar(xpos, eff, width=0.56, color=SKY, edgecolor=NAVY, linewidth=0.55)
    ax.axhline(100.0, color=GREY, ls="--", lw=0.65, zorder=0)
    for b, ev in zip(bars, eff):
        ax.annotate(
            f"{ev:.1f}%", xy=(b.get_x() + b.get_width() / 2, ev),
            xytext=(0, 2.5), textcoords="offset points",
            ha="center", va="bottom", fontsize=6.3, color=CHARCOAL,
        )
    ax.set_xticks(xpos)
    ax.set_xticklabels([f"{int(x)}" for x in w])
    ax.set_xlabel("Number of parfor workers")
    ax.set_ylabel("Parallel efficiency (%)")
    ax.set_ylim(0, 118)
    polish_ax(ax)

    # (c) 12-frame E. coli 3-plane flow-field reconstruction stacked wall time
    ax = axes[2]
    xf = np.arange(len(flw))
    f_t = flw["force_s"].to_numpy(dtype=float)
    v_t = flw["velocity_s"].to_numpy(dtype=float)
    s_t = flw["streamlines_s"].to_numpy(dtype=float)
    tot = flw["total_s"].to_numpy(dtype=float)
    sp_f = flw["speedup_vs_serial"].to_numpy(dtype=float)

    bw = 0.50
    ax.bar(xf, f_t, width=bw, color=GREEN, edgecolor=CHARCOAL, lw=0.4, label="Force extraction")
    ax.bar(xf, v_t, width=bw, bottom=f_t, color=BLUE, edgecolor=CHARCOAL, lw=0.4, label="3-plane velocity")
    ax.bar(xf, s_t, width=bw, bottom=f_t + v_t, color=ORANGE, edgecolor=CHARCOAL, lw=0.4, label="2-D streamlines")
    for idx, (tv, sv) in enumerate(zip(tot, sp_f)):
        txt = f"{tv:.2f} s" if idx == 0 else f"{tv:.2f} s\n({sv:.2f}x)"
        ax.annotate(
            txt, xy=(idx, tv), xytext=(0, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=6.3, color=CHARCOAL,
        )
    ax.set_xticks(xf)
    ax.set_xticklabels(["CPU\nserial", "CPU\nThreads (8)", "GPU FP64 +\nThreads (8)"], fontsize=6.4)
    ax.set_ylabel("Wall-clock time, 12 frames (s)")
    ax.set_ylim(0, tot.max() * 1.35)
    ax.legend(loc="upper right", fontsize=6.2, handlelength=1.1)
    gpu_err = float(flw.loc[flw["mode"] == "gpu_plus_threadpool", "fp64_rel_err"].iloc[0])
    ax.text(
        0.96, 0.65, f"GPU vs CPU FP64:\nmax rel err {gpu_err:.1e}",
        transform=ax.transAxes, ha="right", va="top",
        fontsize=6.0, color=GREY,
    )
    polish_ax(ax)

    cpc_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    save_all(fig, "fig_parallel_and_gpu")


# ---------------------------------------------------------------------------
# Main Fig. 11: Application 1 — Cyanobacterial Pili Sedimentation, Shear & Thermal (170 mm)
# ---------------------------------------------------------------------------
def fig_app_cyanobacteria() -> None:
    arr = pd.read_csv(PAPER_DIR / "sed_arrangement_length.csv")
    flx = pd.read_csv(PAPER_DIR / "sed_flexibility.csv")
    shr = pd.read_csv(PAPER_DIR / "sed_shear.csv")
    th_csv = CPC_DIR / "cyano_thermal_sed_comparison.csv"
    has_thermal = th_csv.is_file()

    apply_cpc_style()
    if has_thermal:
        fig, ax_grid = plt.subplots(2, 2, figsize=(W170, 110 * MM), layout="constrained")
        axes = list(ax_grid.ravel())
    else:
        fig, ax_row = plt.subplots(1, 3, figsize=(W170, 62 * MM), layout="constrained")
        axes = list(ax_row)

    # (a) Arrangement & pilus length drag reduction
    ax = axes[0]
    arr_styles = [
        ("mono", "1 polar", BLUE, "o", "-"),
        ("amphi", "2 polar", SKY, "s", "-"),
        ("lat2", "2 lateral", GREEN, "^", "-"),
        ("lat4", "4 lateral", ORANGE, "D", "-"),
        ("hemi4", "4 asymmetric", VERMILION, "v", "--"),
        ("peri8", "8 around caps", PINK, "P", "-"),
    ]
    ax.axhline(1.0, color=REF, ls="--", lw=0.65, zorder=0)
    for key, lbl, col, mk, ls in arr_styles:
        sub = arr[arr["arrangement"] == key].sort_values("length_um")
        if len(sub) > 0:
            ax.plot(
                sub["length_um"], sub["V_over_no_filament"],
                color=col, ls=ls, lw=1.1, label=lbl,
                **marker_style(col, mk, size=4.4),
            )
    ax.set_xlabel("Pilus length (µm)")
    ax.set_ylabel(r"$V_{\mathrm{sink}}\,/\,V_{\mathrm{bare}}$")
    ax.set_xlim(0.5, 10.6)
    ax.set_ylim(0.14, 1.07)
    ax.legend(loc="lower left", ncol=2, columnspacing=0.8, handlelength=1.4, fontsize=6.2)
    polish_ax(ax)

    # (b) Flexibility-induced sedimentation speedup (5 um pili)
    ax = axes[1]
    ax.axhline(1.0, color=REF, ls="--", lw=0.65, zorder=0)
    for key, lbl, col, mk, ls in [
        ("hemi4", "4 asymmetric (5 µm)", VERMILION, "o", "-"),
        ("lat2", "2 lateral (5 µm)", GREEN, "s", "--"),
    ]:
        sub = flx[flx["arrangement"] == key].sort_values("E_Pa")
        ax.plot(
            sub["E_Pa"], sub["V_over_default_E"],
            color=col, ls=ls, lw=1.15, label=lbl,
            **marker_style(col, mk, size=4.6),
        )
    ax.axvline(3.279e8, color=GREY, ls=":", lw=0.8, zorder=0)
    ax.text(3.279e8 * 0.70, 1.54, "Default\n328 MPa", ha="right", va="top", fontsize=6.4, color=GREY)
    ax.set_xscale("log")
    ax.set_xlabel("Young's modulus $E$ (Pa)")
    ax.set_ylabel(r"$V_{\mathrm{sink}}\,/\,V_{\mathrm{sink}}(E_{\mathrm{def}})$")
    ax.set_ylim(0.94, 1.68)
    ax.legend(loc="center left", bbox_to_anchor=(0.01, 0.26), fontsize=6.4, handlelength=1.5)
    polish_ax(ax, log_clean=True)

    # (c) Finite-thickness shear-flow sedimentation (H = 100 um)
    ax = axes[2]
    for key, lbl, col, mk, ls in [
        ("none", "Bare capsule", GREY, "s", "--"),
        ("mono", "1 polar pilus", BLUE, "o", "-"),
        ("hemi4", "4 asymmetric pili", VERMILION, "^", "-."),
    ]:
        sub = shr[shr["arrangement"] == key].sort_values("shear_rate_1_s")
        ax.plot(
            sub["shear_rate_1_s"], sub["V_sink_um_s"],
            color=col, ls=ls, lw=1.15, label=lbl,
            **marker_style(col, mk, size=4.6),
        )
    ax.set_xscale("log")
    ax.set_xlabel("Shear rate (s$^{-1}$)")
    ax.set_ylabel(r"Mean $V_{\mathrm{sink}}$ (µm s$^{-1}$)")
    ax.set_ylim(0.058, 0.174)
    ax.legend(loc="lower left", fontsize=6.4, handlelength=1.5)
    ax.text(
        0.96, 0.94, r"$H = 100$ µm; $\Delta X / \Delta X_{\mathrm{fluid}} \in [1.00, 1.08]$",
        transform=ax.transAxes, ha="right", va="top", fontsize=6.3, color=GREY,
    )
    polish_ax(ax, log_clean=True)

    # (d) Coupled thermal sedimentation (4 asymmetric 3 um pili, 293.15 K, T = 10 s)
    if has_thermal:
        th = pd.read_csv(th_csv)
        ax = axes[3]
        t_det = th[th["mode"] == "deterministic"].sort_values("t_s")
        t_bdy = th[th["mode"] == "tier1_body"].sort_values("t_s")
        t_ful = th[th["mode"] == "tier2_full"].sort_values("t_s")

        ax.plot(t_det["t_s"], t_det["chord_mean"], color=GREY, lw=1.0, ls=":", label="Deterministic ($T = 0$)")
        ax.plot(t_bdy["t_s"], t_bdy["chord_mean"], color=ORANGE, lw=1.1, ls="--", label="Tier 1: body noise only")
        ax.fill_between(t_ful["t_s"], t_ful["chord_min"], t_ful["chord_mean"], color=BLUE, alpha=0.18, lw=0)
        ax.plot(t_ful["t_s"], t_ful["chord_mean"], color=BLUE, lw=1.15, label="Tier 2: body + pilus modes (mean)")
        ax.plot(t_ful["t_s"], t_ful["chord_min"], color=NAVY, lw=0.72, ls="-", alpha=0.65, label="Tier 2: min across 4 pili")
        ax.set_xlabel("Time $t$ (s)")
        ax.set_ylabel(r"Pilus end-to-end ratio $c_{\mathrm{chord}}/L$")
        ax.set_xlim(0.0, 10.0)
        ax.set_ylim(0.49, 1.04)
        ax.legend(loc="lower left", fontsize=6.0, handlelength=1.4, borderaxespad=0.22)
        note = r"4 pili ($3$ µm), $293.15$ K"
        e_csv = CPC_DIR / "cyano_thermal_energy_summary.csv"
        if e_csv.is_file():
            tw = float(pd.read_csv(e_csv)["twist_energy_max_kT"].iloc[0])
            mant, expo = f"{tw:.1e}".split("e")
            note += "\n" + rf"twist energy $\leq {mant}\times 10^{{{int(expo)}}}\,k_B T$"
        ax.text(0.96, 0.06, note, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=6.1, color=GREY)
        polish_ax(ax)

    cpc_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    save_all(fig, "fig_app_cyanobacteria")


# ---------------------------------------------------------------------------
# Main Fig. 12: Application 2 — E. coli Single-Flagellum Motor Swimmer (170 mm)
# ---------------------------------------------------------------------------
def fig_app_ecoli() -> None:
    mat = sio.loadmat(CPC_DIR / "app_ecoli_chlamy_plotdata.mat", squeeze_me=True, struct_as_record=False)
    ec = mat["ec"]
    t = np.asarray(ec.t, dtype=float)
    X = np.asarray(ec.X_um, dtype=float)

    apply_cpc_style()
    fig, axes = plt.subplots(
        1, 2, figsize=(W170, 62 * MM), layout="constrained",
        gridspec_kw={"width_ratios": [1.0, 1.65]},
    )

    ax = axes[0]
    ax.plot(t, X[:, 0], color=BLUE, lw=1.25, label=r"$X$ (17.24 µm s$^{-1}$)")
    ax.plot(t, X[:, 1], color=VERMILION, lw=1.1, label=r"$Y$")
    ax.plot(t, X[:, 2], color=GREEN, lw=1.1, ls="--", label=r"$Z$")
    ax.set_xlabel("Time $t$ (s)")
    ax.set_ylabel("Displacement (µm)")
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(-0.6, 19.2)
    ax.legend(loc="upper left", fontsize=6.6, handlelength=1.6)
    polish_ax(ax)

    ax = axes[1]
    hv = np.asarray(ec.xz_h, dtype=float)
    vv = np.asarray(ec.xz_v, dtype=float)
    Umag = np.asarray(ec.xz_Umag, dtype=float)
    cm = np.asarray(ec.Xcm_fin_um, dtype=float)
    h_rel = hv - cm[0]
    v_rel = vv - cm[2]
    valid = Umag[np.isfinite(Umag)]
    vmax = float(np.percentile(valid, 99.0))
    im = ax.pcolormesh(
        h_rel, v_rel, Umag, cmap="cividis", vmin=0.0, vmax=vmax,
        shading="auto", rasterized=True,
    )
    sx = np.asarray(ec.xz_sx, dtype=float) - cm[0]
    sy = np.asarray(ec.xz_sy, dtype=float) - cm[2]
    ax.plot(sx, sy, color="white", lw=0.45, alpha=0.80, zorder=3)
    av = np.asarray(ec.xz_av, dtype=float)
    af = np.asarray(ec.xz_af, dtype=int) - 1
    if av.ndim == 2 and af.ndim == 2 and len(af) > 0:
        av_s = np.column_stack([av[:, 0] - cm[0], av[:, 1] - cm[2]])
        ax.add_collection(PolyCollection(av_s[af], facecolor="white", edgecolor="none", alpha=0.85, zorder=3.5))
    cap_h = np.asarray(ec.xz_cap_h, dtype=float) - cm[0]
    cap_v = np.asarray(ec.xz_cap_v, dtype=float) - cm[2]
    ax.fill(cap_h, cap_v, facecolor="#E5E7EB", edgecolor=BLACK, lw=0.75, zorder=4)
    flg = np.asarray(ec.flag_um, dtype=float)
    ax.plot(flg[:, 0] - cm[0], flg[:, 2] - cm[2], color="#FF5A1F", lw=1.25, zorder=5)

    ax.set_aspect("equal", adjustable="box")
    ax.set_xlim(-16.0, 8.0)
    ax.set_ylim(-7.0, 7.0)
    ax.set_xlabel(r"$X$ (µm)")
    ax.set_ylabel(r"$Z$ (µm)")
    cbar = fig.colorbar(im, ax=ax, fraction=0.048, pad=0.025)
    cbar.set_label(r"$|u|$ (µm s$^{-1}$)", fontsize=7.5)
    cbar.ax.tick_params(labelsize=6.6, length=2.2, width=0.5)
    polish_ax(ax, x_margin=0.0, y_margin=0.0)

    cpc_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    save_all(fig, "fig_app_ecoli")


def _quat_to_rotmat(q: np.ndarray) -> np.ndarray:
    """Convert scalar-first unit quaternion [q0, q1, q2, q3] to 3x3 rotation matrix."""
    q0, q1, q2, q3 = q / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (q2 * q2 + q3 * q3), 2 * (q1 * q2 - q0 * q3), 2 * (q1 * q3 + q0 * q2)],
        [2 * (q1 * q2 + q0 * q3), 1 - 2 * (q1 * q1 + q3 * q3), 2 * (q2 * q3 - q0 * q1)],
        [2 * (q1 * q3 - q0 * q2), 2 * (q2 * q3 + q0 * q1), 1 - 2 * (q1 * q1 + q2 * q2)],
    ], dtype=float)


def _smooth_single_beat_orbit(
    tip_3xn: np.ndarray,
    dt_s: float = 0.001,
    f_beat_hz: float = 57.8,
    i_start: int = 480,
    n_out: int = 240,
) -> np.ndarray:
    """Interpolate an exact single-period (1/f_beat) closed 3-D tip orbit via cubic spline."""
    win = slice(max(0, i_start - 6), min(tip_3xn.shape[1], i_start + 32))
    t_win = np.arange(win.start, win.stop, dtype=float) * dt_s
    pts_win = tip_3xn[:, win].T  # (n, 3)
    t0 = i_start * dt_s
    t_period = 1.0 / f_beat_hz
    t_fine = np.linspace(t0, t0 + t_period, n_out)
    out = np.column_stack([CubicSpline(t_win, pts_win[:, j])(t_fine) for j in range(3)])
    # Smoothly blend tiny numerical end-mismatch (<0.1 um) for exact periodic closure
    w = np.linspace(0.0, 1.0, n_out)[:, None]
    out = out - w * (out[-1:] - out[0:1])
    return out


def _draw_chlamy_body_3d(
    ax,
    center: np.ndarray,
    R_body: np.ndarray,
    a_x: float = 5.0,
    a_yz: float = 4.0,
    axis_scale: tuple[float, float, float] = (1.0, 1.0, 1.0),
    n_u: int = 34,
    n_v: int = 22,
    alpha: float = 0.44,
    clip_on: bool = True,
) -> None:
    """Draw the smooth, mesh-free translucent forest-green Chlamydomonas spheroid
    matching ``src/visualization/render_motion_animation.m`` (clean body, no patches/CM)."""
    body_rgb = (0.20, 0.65, 0.33)
    sx, sy, sz = axis_scale

    u = np.linspace(0.0, 2.0 * np.pi, n_u)
    v = np.linspace(0.0, np.pi, n_v)
    lx = a_x * np.outer(np.cos(u), np.sin(v))
    ly = a_yz * np.outer(np.sin(u), np.sin(v))
    lz = a_yz * np.outer(np.ones_like(u), np.cos(v))
    pts = np.stack([lx, ly, lz], axis=-1) @ R_body.T
    surf_body = ax.plot_surface(
        center[0] + pts[..., 0] * sx,
        center[1] + pts[..., 1] * sy,
        center[2] + pts[..., 2] * sz,
        color=body_rgb, edgecolor="none", linewidth=0.0,
        alpha=alpha, rstride=1, cstride=1, shade=True, antialiased=True, zorder=4,
    )
    surf_body.set_clip_on(clip_on)


def _style_matlab_3d(ax) -> None:
    """Apply crisp white MATLAB-style 3-D grid box with inward ticks & transparent panes."""
    ax.grid(True)
    for axis_3d in (ax.xaxis, ax.yaxis, ax.zaxis):
        axis_3d._axinfo["grid"]["color"] = (0.85, 0.85, 0.85, 0.85)
        axis_3d._axinfo["grid"]["linewidth"] = 0.45
        axis_3d._axinfo["tick"]["outward_factor"] = 0.0
        axis_3d._axinfo["tick"]["inward_factor"] = 0.14
    for pane in (ax.xaxis.pane, ax.yaxis.pane, ax.zaxis.pane):
        pane.set_facecolor((1.0, 1.0, 1.0, 0.0))
        pane.set_edgecolor("#B8B8B8")
        pane.set_linewidth(0.55)


def _load_chlamy_gait_comparison(n_phase: int = 7) -> dict:
    """Load cell 1p00 A measured gait and register planar symmetric closed-loop simulation."""
    import sys as _sys

    chlamy_plot_dir = str(ROOT / "chlamydomonas" / "plotting")
    if chlamy_plot_dir not in _sys.path:
        _sys.path.insert(0, chlamy_plot_dir)
    import plot_gait_comparison_sym50 as cmp
    import plot_measured_gait_1p00A as meas

    sim_path = ROOT / "output" / "Chlamy-Planar-Phase" / "dphi-00" / "simulation_results.mat"
    x_m, y_m, phi_m, s_m, phase_m, meta = meas.load_gait(meas.MAT)
    pool = meas.first_beat(phase_m)
    _, frames = meas.phase_samples(phase_m, n_phase=n_phase, pool=pool)
    frames = [int(i) for i in frames]
    phi_grid = cmp.sample_angle(phi_m, s_m, cmp.S_GRID)

    curves, time = cmp.load_simulation(sim_path)
    phase_s = np.mod(time * cmp.F_SIM_HZ, 1.0)
    t_cut = max(float(time[-1]) - 3.0 / cmp.F_SIM_HZ, 0.5 * float(time[-1]))
    late_mask = time >= t_cut

    choice = None
    for curve in curves:
        alpha_grid = cmp.sample_angle(curve["alpha"], curve["s_frac"], cmp.S_GRID)
        fit = cmp.register(phi_grid, phase_m, alpha_grid, phase_s, late_mask)
        fit["alpha_grid"] = alpha_grid
        fit["curve"] = curve
        if choice is None or fit["rms_rad"] < choice["rms_rad"]:
            choice = fit

    mirror = choice["mirror"]
    lag = 0.0 if min(choice["lag"], 1.0 - choice["lag"]) < 0.01 else choice["lag"]
    sim_phase = np.mod(phase_s[late_mask] - lag, 1.0)
    source = mirror * choice["alpha_grid"][:, late_mask]
    predicted = cmp.periodic_interp(sim_phase, source, phase_m)
    residual = np.angle(np.exp(1j * (phi_grid - predicted)))
    offset = float(np.angle(np.mean(np.exp(1j * residual))))
    error = np.angle(np.exp(1j * (residual - offset)))
    rms_deg = float(np.rad2deg(np.sqrt(np.mean(error ** 2))))

    curve = choice["curve"]
    x_r, y_r = cmp.place(curve["x"], curve["y"], mirror, offset)
    x_meas = x_m - x_m[0]
    y_meas = y_m - y_m[0]

    x_match = cmp.periodic_interp(sim_phase, x_r[:, late_mask], phase_m)
    y_match = cmp.periodic_interp(sim_phase, y_r[:, late_mask], phase_m)
    rms_um = cmp.shape_rms(x_meas, y_meas, x_match, y_match)

    meas_curves = []
    sim_curves = []
    phases_out = []
    for fr in frames:
        ph = float(phase_m[fr])
        phases_out.append(ph)
        meas_curves.append((x_meas[:, fr], y_meas[:, fr]))
        xs = cmp.periodic_interp(sim_phase, x_r[:, late_mask], np.array([ph]))[:, 0]
        ys = cmp.periodic_interp(sim_phase, y_r[:, late_mask], np.array([ph]))[:, 0]
        sim_curves.append((xs, ys))

    frame_set = set(frames)
    grey_frames = [int(i) for i in pool if int(i) not in frame_set]
    meas_grey = [(x_meas[:, fr], y_meas[:, fr]) for fr in grey_frames]
    sim_grey = []
    for fr in grey_frames:
        ph = float(phase_m[fr])
        xs = cmp.periodic_interp(sim_phase, x_r[:, late_mask], np.array([ph]))[:, 0]
        ys = cmp.periodic_interp(sim_phase, y_r[:, late_mask], np.array([ph]))[:, 0]
        sim_grey.append((xs, ys))

    return {
        "phases": phases_out,
        "meas": meas_curves,
        "sim": sim_curves,
        "meas_grey": meas_grey,
        "sim_grey": sim_grey,
        "rms_um": rms_um,
        "rms_deg": rms_deg,
        "f_Hz": float(meta["f_Hz"]),
    }


# ---------------------------------------------------------------------------
# SI Fig. S7: Chlamydomonas Chiral 3-D Spin Linear Superposition (140 mm)
# ---------------------------------------------------------------------------
def fig_si_chlamy_spin() -> None:
    mat = sio.loadmat(CPC_DIR / "app_ecoli_chlamy_plotdata.mat", squeeze_me=True, struct_as_record=False)
    ch = mat["ch"]
    oop = pd.read_csv(ROOT / "output" / "chlamy_oop" / "oop_summary.csv")

    apply_cpc_style()
    fig, ax = plt.subplots(figsize=(W140, 82 * MM))
    ax.axhspan(1.0, 2.0, color="#E6F4EC", zorder=0, label="Live-cell band (1–2 Hz)")
    sweep = oop[oop["tag"].isin(["OOP0", "OOP05", "OOP10", "OOP15", "OOP20"])].sort_values("r_perp")
    ctrl_rev = oop[oop["tag"] == "OOP10M"].iloc[0]
    ctrl_flat = oop[oop["tag"] == "OOP10F"].iloc[0]
    ctrl_sym = oop[oop["tag"] == "OOP10S"].iloc[0]
    ax.plot(
        sweep["r_perp"], np.abs(sweep["spin_Hz"]),
        color=BLUE, lw=1.25, label="Tilt 17° + OOP [+1, −1]",
        **marker_style(BLUE, "o", size=5.0),
    )
    ax.plot([float(ctrl_rev["r_perp"])], [abs(float(ctrl_rev["spin_Hz"]))], lw=0,
            label="Reversed [−1, +1]", **marker_style(ORANGE, "v", size=5.4))
    ax.plot([float(ctrl_flat["r_perp"])], [abs(float(ctrl_flat["spin_Hz"]))], lw=0,
            label="Zero tilt + OOP", **marker_style(GREY, "s", size=4.8))
    ax.plot([float(ctrl_sym["r_perp"])], [abs(float(ctrl_sym["spin_Hz"]))], lw=0,
            label="Same-sign [+1, +1]", **marker_style(PINK, "D", size=4.6))
    spin_abs = abs(float(np.asarray(ch.spin_Hz)))
    ax.plot([0.25], [spin_abs], lw=0, label="HELIX3D_2S (2.0 s)", **marker_style(VERMILION, "*", size=8.4))

    ax.annotate(
        "Linear superposition within 0.7%\n"
        r"($0.686 + 0.195 = 0.881$ vs $0.875$ Hz)",
        xy=(0.10, 0.875), xytext=(0.125, 0.42),
        fontsize=6.5, color=CHARCOAL, ha="left", va="center",
        arrowprops=dict(arrowstyle="->", color=CHARCOAL, lw=0.75, shrinkA=2, shrinkB=4),
    )
    ax.set_xlabel(r"Out-of-plane ratio $r_\perp$")
    ax.set_ylabel(r"Axial spin rate $|f_{\mathrm{spin}}|$ (Hz)")
    ax.set_xlim(-0.015, 0.275)
    ax.set_ylim(0.0, 1.92)
    ax.legend(loc="upper left", ncol=2, fontsize=6.5, handlelength=1.4, columnspacing=1.0, borderaxespad=0.35)
    polish_ax(ax)
    fig.subplots_adjust(left=0.11, right=0.97, bottom=0.14, top=0.95)
    save_all(fig, "fig_si_chlamy_spin")


# ---------------------------------------------------------------------------
# Main Fig. 13: Application 3 — Chlamydomonas 3-D Helical Swimmer (170 mm)
#   (a) Measured 7-phase planar gait (cell 1p00 A, Qin et al. / Gutierrez et al.)
#   (b) Closed-loop simulated 7-phase planar gait (matching phases, RMS = 0.95 um)
#   (c) 3-D body-frame non-planar breaststroke + smooth 1-beat tip orbits
#   (d) 2.0 s 3-D superhelical trajectory + XY floor projection + CAD labels
# ---------------------------------------------------------------------------
def fig_app_chlamy() -> None:
    mat = sio.loadmat(CPC_DIR / "app_ecoli_chlamy_plotdata.mat", squeeze_me=True, struct_as_record=False)
    ch = mat["ch"]
    gait = _load_chlamy_gait_comparison(n_phase=7)

    f1 = np.asarray(ch.f1_sn, dtype=float)
    f2 = np.asarray(ch.f2_sn, dtype=float)
    tip1 = np.asarray(ch.tip1, dtype=float)
    tip2 = np.asarray(ch.tip2, dtype=float)

    # Load full 2.0 s 3-D Chlamydomonas simulation for authentic multi-time models
    h5_path = ROOT / "output" / "Chlamy-3D-Helix-2s" / "simulation_results.mat"
    with h5py.File(h5_path, "r") as hf:
        t_sim = np.array(hf["results/t"], dtype=float).ravel()
        X_tr = np.array(hf["results/X_cm_um"], dtype=float)
        q_tr = np.array(hf["results/q"], dtype=float)
        if X_tr.shape[0] == 3:
            X_tr = X_tr.T
        if q_tr.shape[0] == 4:
            q_tr = q_tr.T
        refs = hf["results/X_pili_um"]
        pili_tr = [np.array(hf[refs[0, k]], dtype=float) for k in range(refs.size)]

    # Official animation flagellar colours (render_motion_animation.m)
    col_f1 = (0.20, 0.40, 0.80)   # Pilus 1 blue
    col_f2 = (0.85, 0.33, 0.10)   # Pilus 2 vermilion-orange
    col_traj = "#8E2A6E"          # Distinct plum-magenta 3-D trajectory
    col_proj = "#B7A6B2"          # Subtle muted plum-grey XY floor projection
    col_axis = "#7A8694"          # Neutral slate dash-dot fitted helix axis

    apply_cpc_style()
    fig = plt.figure(figsize=(W170, 122 * MM))
    # Top row: (a) Measured, (b) Simulation, and (c) 3-D breaststroke
    ax_m = fig.add_axes([0.068, 0.556, 0.228, 0.382])
    ax_s = fig.add_axes([0.312, 0.556, 0.228, 0.382], sharey=ax_m)
    ax1 = fig.add_axes([0.538, 0.518, 0.452, 0.455], projection="3d")
    # Bottom row: (d) full-width +33% elongated 3-D superhelix shifted +1.0 cm rightward
    ax2 = fig.add_axes([-0.136, 0.012, 1.30, 0.525], projection="3d")
    ax2.set_facecolor("none")

    # (a) & (b): Side-by-side 7-phase Measured vs Simulation planar gait (redundant colour + dash)
    phase_cols = [
        "#000000",  # 0.00 black
        "#0072B2",  # 0.10 Okabe-Ito blue
        "#009E73",  # 0.29 Okabe-Ito green
        "#5E2A84",  # 0.38 deep purple
        "#B35C00",  # 0.57 dark amber
        "#9A2B0F",  # 0.67 brick red
        "#A6367A",  # 0.86 magenta
    ]
    phase_ls = [
        "-",
        (0, (4.2, 1.3)),
        (0, (2.2, 0.95)),
        (0, (5.0, 1.15, 1.05, 1.15)),
        (0, (1.15, 0.75)),
        (0, (3.2, 1.0, 1.0, 1.0, 1.0, 1.0)),
        (0, (2.8, 1.1)),
    ]

    def _draw_gait_panel(ax, grey_list, col_list, title_txt, letter_txt, letter_dx: float = 0.0):
        for gx, gy in grey_list:
            ax.plot(gx, gy, color="#DCDCDC", lw=0.45, solid_capstyle="round", zorder=1)
        for c, ls, (px, py) in zip(phase_cols, phase_ls, col_list):
            ax.plot(px, py, color="white", ls=ls, lw=1.65, solid_capstyle="round", zorder=2)
            ax.plot(px, py, color=c, ls=ls, lw=0.95, solid_capstyle="round", zorder=3)
        ax.plot(0.0, 0.0, ls="none", marker="o", color=BLACK, ms=2.4, mew=0.0, zorder=5)
        ax.set_xlim(-1.0, 11.4)
        ax.set_ylim(-8.1, 7.2)
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel(r"$x$ (µm)")
        ax.set_xticks([0, 4, 8])
        ax.set_yticks([-8, -4, 0, 4])
        polish_ax(ax)
        ax.annotate(
            letter_txt, xy=(0.0, 1.0), xycoords="axes fraction",
            xytext=(letter_dx, 3.0), textcoords="offset points",
            fontsize=8.5, fontweight="bold", fontfamily="Arial", color=BLACK,
            ha="left", va="bottom", annotation_clip=False,
        )
        ax.annotate(
            title_txt, xy=(1.0, 1.0), xycoords="axes fraction",
            xytext=(0, 3.0), textcoords="offset points",
            fontsize=6.8, fontfamily="Arial", color=CHARCOAL, ha="right", va="bottom",
            annotation_clip=False,
        )

    _draw_gait_panel(ax_m, gait["meas_grey"], gait["meas"], "Measured", "(a)", letter_dx=-14.0)
    _draw_gait_panel(ax_s, gait["sim_grey"], gait["sim"], "Simulation", "(b)", letter_dx=0.0)
    ax_m.set_ylabel(r"$y$ (µm)")
    ax_s.tick_params(axis="y", labelleft=False)
    ax_s.text(
        0.04, 0.035,
        f"RMS = {gait['rms_um']:.2f} µm",
        transform=ax_s.transAxes, ha="left", va="bottom", fontsize=5.6, color=CHARCOAL,
    )

    # Vertical Beat phase legend tucked cleanly inside lower-left white space of panel (a)
    leg_ph = [
        Line2D([0], [0], color=c, ls=ls, lw=0.95, label=f"{ph:.2f}")
        for c, ls, ph in zip(phase_cols, phase_ls, gait["phases"])
    ]
    leg_ph.append(Line2D([0], [0], color="#CCCCCC", lw=0.85, label="Other"))
    leg_a = ax_m.legend(
        handles=leg_ph,
        title="Beat phase",
        title_fontsize=5.2,
        loc="lower left",
        bbox_to_anchor=(0.02, 0.015),
        ncol=1,
        fontsize=5.0,
        handlelength=1.20,
        handletextpad=0.30,
        labelspacing=0.14,
        borderpad=0.20,
        borderaxespad=0.0,
        frameon=False,
    )
    leg_a._legend_box.align = "left"

    # (c) 3-D body-frame non-planar breaststroke matching bacteria_3d_motion.mp4 (clean body)
    _draw_chlamy_body_3d(ax1, np.zeros(3), np.eye(3), a_x=5.0, a_yz=4.0, alpha=0.42)
    nsnap = f1.shape[2]
    cm_f1 = LinearSegmentedColormap.from_list("f1_blue", ["#B3C8EB", col_f1])
    cm_f2 = LinearSegmentedColormap.from_list("f2_oran", ["#F3C1A8", col_f2])
    s_frac = np.linspace(0.0, 1.0, nsnap)
    for j in range(nsnap):
        ax1.plot(f1[:, 0, j], f1[:, 1, j], f1[:, 2, j], color=cm_f1(s_frac[j]), lw=0.95, zorder=5)
        ax1.plot(f2[:, 0, j], f2[:, 1, j], f2[:, 2, j], color=cm_f2(s_frac[j]), lw=0.95, zorder=5)

    # Smooth exact-1-beat 3-D tip orbits (thin & continuous, zero overlap knot)
    orb1 = _smooth_single_beat_orbit(tip1, dt_s=0.001, f_beat_hz=57.8, i_start=480, n_out=240)
    orb2 = _smooth_single_beat_orbit(tip2, dt_s=0.001, f_beat_hz=57.8, i_start=480, n_out=240)
    ax1.plot(orb1[:, 0], orb1[:, 1], orb1[:, 2], color="#183A7A", lw=0.72, ls=(0, (3.2, 1.8)), zorder=6)
    ax1.plot(orb2[:, 0], orb2[:, 1], orb2[:, 2], color="#9B2D05", lw=0.72, ls=(0, (3.2, 1.8)), zorder=6)

    ax1.set_xlim(-6.2, 12.8)
    ax1.set_ylim(-12.2, 12.2)
    ax1.set_zlim(-6.5, 6.5)
    ax1.set_xticks([-5, 0, 5, 10])
    ax1.set_yticks([-10, -5, 0, 5, 10])
    ax1.set_zticks([-5, 0, 5])
    ax1.set_xlabel(r"$x$ (µm)", fontsize=6.6, labelpad=-11.2)
    ax1.set_ylabel(r"$y$ (µm)", fontsize=6.6, labelpad=-11.2)
    ax1.set_zlabel(r"$z$ (µm)", fontsize=6.6, labelpad=-9.8)
    ax1.tick_params(axis="x", labelsize=5.9, pad=-5.4)
    ax1.tick_params(axis="y", labelsize=5.9, pad=-5.4)
    ax1.tick_params(axis="z", labelsize=5.9, pad=-3.8)
    ax1.set_box_aspect((1.22, 1.48, 0.86), zoom=1.14)
    ax1.view_init(elev=22, azim=-48)
    _style_matlab_3d(ax1)
    leg_c3d = [
        Line2D([0], [0], color=col_f1, lw=1.0, label="Flagellum 1"),
        Line2D([0], [0], color=col_f2, lw=1.0, label="Flagellum 2"),
        Line2D([0], [0], color=CHARCOAL, lw=0.72, ls=(0, (3.2, 1.8)), label="3-D tip orbit"),
    ]
    ax1.legend(handles=leg_c3d, loc="upper left", bbox_to_anchor=(0.01, 0.965), fontsize=5.8, handlelength=1.35, labelspacing=0.24)

    # (c) Enlarged full-width MATLAB-style 3-D superhelical trajectory with XY projection & CAD dimensioning
    A_fit = np.column_stack([np.ones_like(t_sim), t_sim])
    coef_ax, _, _, _ = np.linalg.lstsq(A_fit, X_tr, rcond=None)
    p0_ax, v_ax = coef_ax[0], coef_ax[1]
    X_ax = p0_ax + np.outer(t_sim, v_ax)

    xlim = (-8.0, 168.0)
    ylim = (-15.0, 3.0)
    zlim = (-3.5, 22.0)
    z_floor = zlim[0]

    # 2-D projection of the 3-D helical trajectory onto the bottom XY plane (Z = z_floor)
    ax2.plot(
        X_tr[:, 0], X_tr[:, 1], np.full(len(X_tr), z_floor),
        color=col_proj, lw=0.95, ls="-", alpha=0.90, zorder=1, clip_on=False,
    )
    # Subtle drop-lines at start and end linking 3-D curve to XY floor projection
    for idx_end in (0, len(X_tr) - 1):
        ax2.plot(
            [X_tr[idx_end, 0], X_tr[idx_end, 0]],
            [X_tr[idx_end, 1], X_tr[idx_end, 1]],
            [z_floor, X_tr[idx_end, 2]],
            color=col_proj, lw=0.55, ls=":", alpha=0.80, zorder=1, clip_on=False,
        )

    # Fitted helix central axis and 3-D centre-of-mass trajectory (trajectory above flagella so it is never occluded)
    ax2.plot(X_ax[:, 0], X_ax[:, 1], X_ax[:, 2], color=col_axis, lw=0.78, ls="-.", zorder=2, clip_on=False)
    ax2.plot(X_tr[:, 0], X_tr[:, 1], X_tr[:, 2], color=col_traj, lw=1.22, alpha=1.0, zorder=9, clip_on=False)

    # Horizontally elongated 3-D box (+33% visual width vs prior version, filling full 170 mm width)
    box_asp = (5.20, 1.04, 1.16)
    span = np.array([xlim[1] - xlim[0], ylim[1] - ylim[0], zlim[1] - zlim[0]])
    px_per_um = np.array(box_asp) / span
    # True isotropic (conformal) visual scale preserving exact 1:1 body-to-flagellum geometry & pose
    cell_visual_scale = 0.65 * (px_per_um[0] / px_per_um)

    # 5 authentic Chlamydomonas models with fine flagella (lw=0.60, no white halo, beneath trajectory)
    snap_times = [0.0, 0.5, 1.0, 1.5, 2.0]
    label_offsets = [
        (0.0, -2.0, -3.1),
        (1.8, -2.0, -4.1),
        (0.0, -2.0, -3.2),
        (0.0, -2.0, -3.2),
        (1.0, -2.0, -3.3),
    ]
    flag_cols = (col_f1, col_f2)
    for tv, off in zip(snap_times, label_offsets):
        idx = int(np.argmin(np.abs(t_sim - tv)))
        cm_i = X_tr[idx]
        R_i = _quat_to_rotmat(q_tr[idx])
        _draw_chlamy_body_3d(
            ax2, cm_i, R_i, a_x=5.0, a_yz=4.0,
            axis_scale=tuple(cell_visual_scale), alpha=0.34, clip_on=False,
        )
        for p_arr, fcol in zip(pili_tr, flag_cols):
            pts_k = p_arr[idx].T
            rel_k = (pts_k - cm_i) * cell_visual_scale
            ax2.plot(
                cm_i[0] + rel_k[:, 0],
                cm_i[1] + rel_k[:, 1],
                cm_i[2] + rel_k[:, 2],
                color=fcol, lw=0.60, zorder=6, clip_on=False,
            )
        ax2.text(
            cm_i[0] + off[0], cm_i[1] + off[1], cm_i[2] + off[2],
            rf"$t={tv:.1f}$ s",
            fontsize=6.3, color=CHARCOAL, fontweight="normal", ha="center", va="top", zorder=12,
        )

    # Rigorous ISO/ASME CAD-style dimensioning for pitch P and helix radius R
    rz = (X_tr - X_ax)[:, 2]
    rz_s = np.convolve(rz, np.ones(19) / 19.0, mode="same")
    pk1 = 100 + int(np.argmax(rz_s[100:1100]))
    pk2 = 1100 + int(np.argmax(rz_s[1100:1900]))
    p1, p2 = X_tr[pk1], X_tr[pk2]
    ax_p1 = X_ax[pk1]

    # (i) Pitch P: thin solid extension lines with origin gap + overshoot, sleek filled double CAD arrow
    z_gap = 0.75
    z_dim = 4.6
    z_over = 0.85
    q1 = p1 + np.array([0.0, 0.0, z_dim])
    q2 = p2 + np.array([0.0, 0.0, z_dim])
    for pa, qa in ((p1, q1), (p2, q2)):
        ax2.plot(
            [pa[0], qa[0]], [pa[1], qa[1]], [pa[2] + z_gap, qa[2] + z_over],
            color=CHARCOAL, lw=0.52, ls="-", zorder=7, clip_on=False,
        )
    arr_P = _Arrow3D(
        q1, q2,
        arrowstyle="<|-|>,head_length=4.2,head_width=1.45",
        lw=0.72, color=CHARCOAL, mutation_scale=1.0, shrinkA=0.0, shrinkB=0.0, zorder=9,
    )
    arr_P.set_clip_on(False)
    ax2.add_artist(arr_P)
    q_mid = 0.5 * (q1 + q2)
    ax2.text(
        q_mid[0], q_mid[1], q_mid[2] + 0.85,
        rf"$\Lambda = {float(np.asarray(ch.pitch_um)):.1f}$ µm (LH)",
        fontsize=6.6, color=CHARCOAL, fontweight="normal", ha="center", va="bottom", zorder=12,
    )

    # (ii) Radius R: CAD parallel extension lines + compact exterior inward-pointing sharp arrows
    dx_ext = -8.2
    dx_gap = -1.0
    dx_over = -1.4
    for base_pt in (ax_p1, p1):
        ax2.plot(
            [base_pt[0] + dx_gap, base_pt[0] + dx_ext + dx_over],
            [base_pt[1], base_pt[1]],
            [base_pt[2], base_pt[2]],
            color=VERMILION, lw=0.52, ls="-", zorder=8, clip_on=False,
        )
    r_top = np.array([p1[0] + dx_ext, p1[1], p1[2]])
    r_bot = np.array([p1[0] + dx_ext, ax_p1[1], ax_p1[2]])
    ax2.plot([r_bot[0], r_top[0]], [r_bot[1], r_top[1]], [r_bot[2], r_top[2]], color=VERMILION, lw=0.65, zorder=8, clip_on=False)
    arr_R_top = _Arrow3D(
        r_top + np.array([0.0, 0.0, 2.3]), r_top,
        arrowstyle="-|>,head_length=3.4,head_width=1.25",
        lw=0.68, color=VERMILION, mutation_scale=1.0, shrinkA=0.0, shrinkB=0.0, zorder=9,
    )
    arr_R_bot = _Arrow3D(
        r_bot - np.array([0.0, 0.0, 2.0]), r_bot,
        arrowstyle="-|>,head_length=3.4,head_width=1.25",
        lw=0.68, color=VERMILION, mutation_scale=1.0, shrinkA=0.0, shrinkB=0.0, zorder=9,
    )
    for a_r in (arr_R_top, arr_R_bot):
        a_r.set_clip_on(False)
        ax2.add_artist(a_r)
    ax2.text(
        r_top[0] - 2.0, r_top[1], r_top[2] + 2.6,
        rf"$R_{{\mathrm{{h}}}} = {float(np.asarray(ch.radius_um)):.2f}$ µm",
        fontsize=6.5, color=VERMILION, fontweight="normal", ha="right", va="bottom", zorder=12,
    )

    # Legend placed in the clean open upper-right space above the 3-D box
    leg_c = [
        Line2D([0], [0], color=col_traj, lw=1.22, label="3-D trajectory"),
        Line2D([0], [0], color=col_axis, lw=0.82, ls="-.", label="Helix axis"),
        Line2D([0], [0], color=col_proj, lw=0.95, ls="-", label=r"$XY$ projection"),
    ]
    ax2.legend(
        handles=leg_c,
        loc="upper right",
        bbox_transform=fig.transFigure,
        bbox_to_anchor=(0.921, 0.478),
        ncol=1,
        fontsize=6.1,
        handlelength=1.50,
        handletextpad=0.42,
        labelspacing=0.26,
        borderaxespad=0.0,
    )

    ax2.set_xlim(*xlim)
    ax2.set_ylim(*ylim)
    ax2.set_zlim(*zlim)
    ax2.set_xticks([0, 40, 80, 120, 160])
    ax2.set_yticks([-10, -5, 0])
    ax2.set_zticks([0, 10, 20])
    ax2.set_xlabel(r"$X$ (µm)", fontsize=7.0, labelpad=-10.2)
    ax2.set_ylabel(r"$Y$ (µm)", fontsize=7.0, labelpad=-14.0)
    ax2.set_zlabel(r"$Z$ (µm)", fontsize=7.0, labelpad=-14.5)
    ax2.tick_params(axis="x", labelsize=6.2, pad=-5.6)
    ax2.tick_params(axis="y", labelsize=6.2, pad=-5.8)
    ax2.tick_params(axis="z", labelsize=6.2, pad=-4.6)
    ax2.set_box_aspect(box_asp, zoom=1.96)
    ax2.view_init(elev=22, azim=-62)
    _style_matlab_3d(ax2)
    # Place Y and Z axis titles snugly beside their tick labels (~half prior distance)
    ax2.yaxis._axinfo["label"]["space_factor"] = 0.56
    ax2.zaxis._axinfo["label"]["space_factor"] = 0.56

    # Strictly aligned (c), (d) panel labels matching (a), (b) baseline
    fig.text(0.548, 0.973, "(c)", fontsize=8.5, fontweight="bold", fontfamily="Arial", color=BLACK, ha="left", va="top")
    fig.text(0.025, 0.486, "(d)", fontsize=8.5, fontweight="bold", fontfamily="Arial", color=BLACK, ha="left", va="top")
    save_all(fig, "fig_app_chlamy")


def main() -> None:
    import sys

    targets = set(sys.argv[1:])
    dispatch = {
        "physical_model": fig_physical_model,
        "architecture": fig_architecture,
        "parallel_and_gpu": fig_parallel_and_gpu,
        "app_cyanobacteria": fig_app_cyanobacteria,
        "app_ecoli": fig_app_ecoli,
        "app_chlamy": fig_app_chlamy,
        "si_chlamy_spin": fig_si_chlamy_spin,
    }
    if targets:
        for name in sys.argv[1:]:
            dispatch[name]()
    else:
        # Fig. 1 (fig_physical_model.pdf) is authored externally in AxGlyph
        # (Fig. 1.agx); skip it in default batch runs so reproduce_paper never
        # overwrites the manually refined vector schematic.
        for name, fn in dispatch.items():
            if name == "physical_model":
                continue
            fn()


if __name__ == "__main__":
    main()
