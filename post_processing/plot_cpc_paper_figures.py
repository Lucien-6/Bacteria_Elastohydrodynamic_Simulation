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


def save_all(fig: plt.Figure, name: str, sync_ms: bool = True) -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    targets = [OUT_DIR / f"{name}.pdf"]
    if sync_ms:
        targets.append(MS_FIG / f"{name}.pdf")
    qa_env = os.environ.get("CPC_QA_DIR", "")
    png_p = (Path(qa_env) / f"{name}.png") if qa_env else (OUT_DIR / f"{name}.png")
    gray_p = (Path(qa_env) / f"{name}_gray.png") if qa_env else None
    save_cpc_figure(fig, targets, png_preview=png_p, grayscale_preview=gray_p)
    plt.close(fig)
    print(f"Saved {name}.pdf  size_mm={[round(v * 25.4, 1) for v in fig.get_size_inches()]}")


# ---------------------------------------------------------------------------
# Figure 1: Modular Software Architecture & Data-Flow Diagram (190 mm)
# ---------------------------------------------------------------------------
def draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    title: str,
    body: str,
    edge: str,
    face: str,
    title_bg: str | None = None,
) -> None:
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle="round,pad=0.008,rounding_size=0.015",
        linewidth=0.85,
        edgecolor=edge,
        facecolor=face,
        zorder=2,
    )
    ax.add_patch(patch)
    if title_bg is not None:
        hdr_h = 0.058
        hdr = FancyBboxPatch(
            (x, y + h - hdr_h),
            w,
            hdr_h,
            boxstyle="round,pad=0.008,rounding_size=0.015",
            linewidth=0.0,
            facecolor=title_bg,
            zorder=2.5,
        )
        ax.add_patch(hdr)
        ax.text(
            x + w / 2,
            y + h - hdr_h / 2 + 0.001,
            title,
            ha="center",
            va="center",
            fontsize=7.0,
            fontweight="bold",
            color="white",
            zorder=4,
        )
        ax.text(
            x + w / 2,
            y + (h - hdr_h) / 2,
            body,
            ha="center",
            va="center",
            fontsize=6.1,
            color=BLACK,
            linespacing=1.28,
            zorder=4,
        )
    else:
        ax.text(
            x + w / 2,
            y + h * 0.78,
            title,
            ha="center",
            va="center",
            fontsize=6.5,
            fontweight="bold",
            color=edge,
            zorder=4,
        )
        ax.text(
            x + w / 2,
            y + h * 0.36,
            body,
            ha="center",
            va="center",
            fontsize=5.4,
            color=BLACK,
            linespacing=1.22,
            zorder=4,
        )


def draw_arrow(
    ax: plt.Axes,
    p0: tuple[float, float],
    p1: tuple[float, float],
    color: str = GREY,
    ls: str = "-",
    rad: float = 0.0,
) -> None:
    arr = FancyArrowPatch(
        p0,
        p1,
        arrowstyle="-|>,head_length=4.5,head_width=2.6",
        connectionstyle=f"arc3,rad={rad}",
        linewidth=0.85,
        linestyle=ls,
        color=color,
        zorder=3,
    )
    ax.add_patch(arr)


def fig_architecture() -> None:
    apply_style()
    fig, ax = plt.subplots(figsize=(W190, 96 * MM))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Main 4-stage pipeline across the top/middle band
    # Column 1: Configuration & Validation
    draw_box(
        ax,
        0.015,
        0.46,
        0.205,
        0.48,
        "1. Config & Pre-flight",
        "configs/*.json or inline cfg\n"
        "load_sim_config.m\n"
        "validate_simulation_params.m\n"
        "────────────────────\n"
        "• Parametric or custom mode\n"
        "• Root BC: clamped / motor\n"
        "• Active moment / bg flow\n"
        "• Brownian & pili_thermal",
        edge=BLUE,
        face="#F2F8FC",
        title_bg=BLUE,
    )

    # Column 2: Geometry & Rigid-Body Precomputation
    draw_box(
        ax,
        0.255,
        0.46,
        0.215,
        0.48,
        "2. Geometry & Precomp",
        "init_coupled_params.m\n"
        "capsule_ / custom_body_building\n"
        "canonical_pili_centerline.m\n"
        "────────────────────\n"
        "• S2 Riesz cap mesh cache\n"
        "• Equal-chord PCHIP rods\n"
        "• build_body_precomp.m:\n"
        "  Cholesky(M_BB^loc) once",
        edge=GREEN,
        face="#F1FAF7",
        title_bg=GREEN,
    )

    # Column 3: Core EHD + Brownian Solver Engine
    draw_box(
        ax,
        0.505,
        0.46,
        0.255,
        0.48,
        "3. Coupled EHD & Brownian Core",
        "run_simulation.m  (ode15s BDF/NDF)\n"
        "──────────────────────────\n"
        "• build_coupled_lin_sys.m:\n"
        "  Body-frame Block Schur + weighted\n"
        "  reciprocal MRS / RSS / Rotlet (β=√2)\n"
        "• ode_coupled_rhs & 3-colour Jacobian\n"
        "  + LaggedJacobian + in-call motor solve\n"
        "• Body 6-DOF or slow-mode pili thermal\n"
        "  (brown_pili_tau + held-load drift)",
        edge=VERMILION,
        face="#FFF6F2",
        title_bg=VERMILION,
    )

    # Column 4: Diagnostics, Outputs & Post-Processing
    draw_box(
        ax,
        0.795,
        0.46,
        0.190,
        0.48,
        "4. Diagnostics & Output",
        "check_linear_solve / rcond\n"
        "──────────────────\n"
        "• simulation_results.mat\n"
        "• timeseries.csv & log\n"
        "• config.json + RNG seed\n"
        "• Vector PDF / 600 dpi PNG\n"
        "• 4-panel MP4/AVI movie\n"
        "• GPU + Threads flow field",
        edge=ORANGE,
        face="#FFFBF0",
        title_bg="#C98700",
    )

    # Main horizontal arrows
    draw_arrow(ax, (0.228, 0.70), (0.247, 0.70), color=BLACK)
    draw_arrow(ax, (0.478, 0.70), (0.497, 0.70), color=BLACK)
    draw_arrow(ax, (0.768, 0.70), (0.787, 0.70), color=BLACK)

    # Adaptive basis & Brownian restart feedback loop inside/above Stage 3
    ax.text(
        0.632,
        0.972,
        "Event loop: adaptive_basis_check (SO(3) singularity guard)  &  Brownian interval restarts",
        ha="center",
        va="center",
        fontsize=6.1,
        fontstyle="italic",
        color=VERMILION,
    )

    # Bottom row: 3 Pluggable Ecosystem Modules
    draw_box(
        ax,
        0.015,
        0.05,
        0.295,
        0.30,
        "Pluggable Species (chlamydomonas/)",
        "chlamy_inverse_moment -> chlamy_fit_moment\n"
        "(dual-k 1ω+2ω measured-gait active drive)\n"
        "chlamy_make_perp_envelope (zero-twist 3-D OOP)\n"
        "Plugged via active_moment='custom'; SO(3) metrics",
        edge=PINK,
        face="#FCF4F9",
    )

    draw_box(
        ax,
        0.345,
        0.05,
        0.310,
        0.30,
        "Batch & HPC Drivers (batch_sweep/)",
        "batch_repeat_brownian(_HPC_Linux).m\n"
        "batch_run_from_json.m  |  postprocess_cases.m\n"
        "Auto-sized parfor (1 BLAS/worker, Slurm TMPDIR)\n"
        "Reproducible RNG seeds & DataQueue heartbeats",
        edge=BLUE,
        face="#F4F8FB",
    )

    draw_box(
        ax,
        0.690,
        0.05,
        0.295,
        0.30,
        "Verification & Benchmarks (validation/)",
        "validation/run_cpc_tests.m\n"
        "(21 built-in, ~36 s; 4 external, ~6 min)\n"
        "helix, cantilever, elastica, whirling & reciprocity\n"
        "cpc_performance_benchmark (Schur + 3-colour Jac)\n"
        "cpc_parallel_and_flowfield_benchmark (parfor/GPU)",
        edge=GREEN,
        face="#F3FAF7",
    )

    # Dashed connector arrows between bottom ecosystem and main pipeline
    draw_arrow(ax, (0.16, 0.36), (0.56, 0.452), color=PINK, ls="--", rad=-0.08)
    draw_arrow(ax, (0.50, 0.36), (0.61, 0.452), color=BLUE, ls="--")
    draw_arrow(ax, (0.82, 0.36), (0.68, 0.452), color=GREEN, ls="--", rad=0.08)

    fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.01)
    save_all(fig, "fig_architecture")


# ---------------------------------------------------------------------------
# Figure 1 (Sec. 2): Physical Model, Discretisation & Two-Tier Brownian Schematic
# ---------------------------------------------------------------------------
def _draw_panel_card(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    label: str,
    title: str,
    edge: str = "#B8C4CE",
    face: str = "#FAFCFE",
) -> None:
    box = FancyBboxPatch(
        (x, y), w, h,
        boxstyle="round,pad=0.004,rounding_size=0.012",
        linewidth=0.75, edgecolor=edge, facecolor=face, zorder=1,
    )
    ax.add_patch(box)
    ax.text(
        x + 0.010, y + h - 0.022, f"({label}) {title}",
        ha="left", va="top", fontsize=7.0, fontweight="bold", color=BLACK, zorder=5,
    )


def fig_physical_model() -> None:
    """Three-panel physical model & discretisation schematic (190 mm, Sec. 2)."""
    apply_style()
    w_mm, h_mm = 190.0, 84.0
    asp = w_mm / h_mm  # ~2.262: multiply dy by asp for visually isotropic circles/normals
    fig, ax = plt.subplots(figsize=(w_mm * MM, h_mm * MM))
    ax.set_xlim(0.0, 1.0)
    ax.set_ylim(0.0, 1.0)
    ax.axis("off")

    # Three panel frames across the canvas
    _draw_panel_card(ax, 0.008, 0.025, 0.435, 0.945, "a", "Coupled MRS / RSS / Rotlet Discretisation")
    _draw_panel_card(ax, 0.455, 0.025, 0.265, 0.945, "b", "2nd-Order Interior Stencil & Basis")
    _draw_panel_card(ax, 0.732, 0.025, 0.260, 0.945, "c", "Two-Tier Brownian")

    # =====================================================================
    # PANEL (a): Rigid MRS capsule + clamped & motor-driven RSS appendages
    # =====================================================================
    cx, cy = 0.148, 0.485
    hl = 0.056
    rx_cap = 0.042
    ry_cap = rx_cap * asp  # visually true semicircular end-caps
    th_l = np.linspace(np.pi / 2, 3 * np.pi / 2, 40)
    th_r = np.linspace(-np.pi / 2, np.pi / 2, 40)
    cap_x = np.concatenate([cx - hl + rx_cap * np.cos(th_l), cx + hl + rx_cap * np.cos(th_r)])
    cap_y = np.concatenate([cy + ry_cap * np.sin(th_l), cy + ry_cap * np.sin(th_r)])
    ax.fill(cap_x, cap_y, facecolor="#DDF1EA", edgecolor=GREEN, lw=1.05, zorder=2)

    # Surface MRS collocation points on capsule perimeter + interior projected grid
    s_ang_l = np.linspace(np.pi / 2 + 0.20, 3 * np.pi / 2 - 0.20, 6)
    s_ang_r = np.linspace(-np.pi / 2 + 0.20, np.pi / 2 - 0.20, 6)
    ring_x = np.linspace(cx - hl, cx + hl, 5)
    pts_x = np.concatenate([
        cx - hl + rx_cap * np.cos(s_ang_l),
        cx + hl + rx_cap * np.cos(s_ang_r),
        ring_x, ring_x,
        np.array([cx - hl, cx + hl, cx - hl, cx + hl]),
    ])
    pts_y = np.concatenate([
        cy + ry_cap * np.sin(s_ang_l),
        cy + ry_cap * np.sin(s_ang_r),
        np.full_like(ring_x, cy + ry_cap), np.full_like(ring_x, cy - ry_cap),
        np.array([cy + 0.040, cy + 0.040, cy - 0.040, cy - 0.040]),
    ])
    ax.scatter(pts_x, pts_y, s=7.5, color=BLUE, zorder=4, edgecolors="white", linewidths=0.25)

    # Highlight one visually circular MRS blob radius eps_body (bottom-left of capsule)
    bx_blob, by_blob = cx - hl - rx_cap * 0.72, cy - ry_cap * 0.68
    r_blob_x = 0.014
    blob_c = mpatches.Ellipse((bx_blob, by_blob), 2 * r_blob_x, 2 * r_blob_x * asp,
                              facecolor=SKY, alpha=0.28, edgecolor=BLUE, lw=0.75, ls="--", zorder=3)
    ax.add_patch(blob_c)
    ax.annotate(
        r"MRS blob $\varepsilon_{\mathrm{body}}$",
        xy=(bx_blob - 0.008, by_blob - 0.025),
        xytext=(0.022, 0.235),
        fontsize=5.5, color=BLUE,
        arrowprops=dict(arrowstyle="->", color=BLUE, lw=0.65),
        zorder=6,
    )

    # Body COM, quaternion, velocity & angular velocity
    ax.scatter([cx], [cy], s=18, color=BLACK, zorder=5)
    ax.text(cx + 0.002, cy - 0.020, r"$\mathbf{X}_{\mathrm{cm}}, \mathbf{q}$",
            ha="center", va="top", fontsize=5.7, color=BLACK, zorder=6)
    draw_arrow(ax, (cx - 0.004, cy + 0.012), (cx - 0.048, cy + 0.125), color=BLACK)
    ax.text(cx - 0.052, cy + 0.132, r"$\mathbf{V},\boldsymbol{\Omega}$",
            ha="right", va="bottom", fontsize=5.7, color=BLACK, zorder=6)

    # Gravity arrow cleanly placed in open left space above capsule
    draw_arrow(ax, (0.036, 0.730), (0.036, 0.615), color=GREY)
    ax.text(0.036, 0.600, r"$-E_g\hat{\mathbf{g}}$", ha="center", va="top", fontsize=5.6, color=GREY)

    # Background flow arrows (top-left)
    for y_bg in (0.855, 0.805):
        draw_arrow(ax, (0.022, y_bg), (0.102, y_bg), color=SKY)
    ax.text(0.062, 0.870, r"$\mathbf{u}_{\mathrm{bg}}(\mathbf{x})$",
            ha="center", va="bottom", fontsize=5.7, color=BLUE)

    # Dimension brace for 2 L_0
    y_dim = cy - ry_cap - 0.045
    ax.annotate("", xy=(cx - hl - rx_cap, y_dim), xytext=(cx + hl + rx_cap, y_dim),
                arrowprops=dict(arrowstyle="<->", color=GREY, lw=0.6))
    ax.text(cx, y_dim - 0.016, r"$2L_0$ ($N_{\mathrm{body}}$ MRS points)", ha="center", va="top",
            fontsize=5.3, color=GREY)

    # --- Appendage 1 (Right pole): free_torsion rotary motor flagellum ---
    x_pole = cx + hl + rx_cap
    dis_vis = 0.022
    s_f1 = np.linspace(0.0, 1.0, 7)
    x_f1 = x_pole + dis_vis + 0.155 * s_f1
    y_f1 = cy + 0.044 * np.sin(2.1 * np.pi * s_f1) * (s_f1 ** 0.75)

    # Gap dis bracket
    ax.plot([x_pole, x_pole], [cy - 0.025, cy - 0.060], color=GREY, lw=0.5, ls=":")
    ax.plot([x_pole + dis_vis, x_pole + dis_vis], [cy - 0.025, cy - 0.060], color=GREY, lw=0.5, ls=":")
    ax.annotate("", xy=(x_pole, cy - 0.052), xytext=(x_pole + dis_vis, cy - 0.052),
                arrowprops=dict(arrowstyle="<->", color=BLACK, lw=0.55))
    ax.text(x_pole + 0.5 * dis_vis, cy - 0.068, r"$\mathrm{dis}$", ha="center", va="top",
            fontsize=5.3, color=BLACK)

    # Motor torque ring at root
    mot_arc = FancyArrowPatch(
        (x_pole + dis_vis - 0.002, cy + 0.036), (x_pole + dis_vis - 0.002, cy - 0.036),
        connectionstyle="arc3,rad=0.65", arrowstyle="-|>,head_length=3.5,head_width=2.2",
        color=VERMILION, lw=0.95, zorder=6,
    )
    ax.add_patch(mot_arc)
    ax.text(x_pole + dis_vis + 0.024, cy - 0.135,
            "free_torsion motor\n" + r"$\Gamma_{\mathrm{eff}}(\omega_{\mathrm{rel}})$",
            ha="center", va="top", fontsize=5.3, color=VERMILION, linespacing=1.15)

    # RSS segments + nodes + linear force density + axial rotlet
    ax.plot(x_f1, y_f1, color=BLUE, lw=1.6, zorder=4)
    ax.scatter(x_f1, y_f1, s=11, color="white", edgecolors=BLUE, linewidths=0.8, zorder=5)
    for idx_f, flab in ((3, r"$\mathbf{f}_0$"), (4, r"$\mathbf{f}_1$")):
        draw_arrow(ax, (x_f1[idx_f], y_f1[idx_f]), (x_f1[idx_f] + 0.007, y_f1[idx_f] + 0.072), color=ORANGE)
        ax.text(x_f1[idx_f] + 0.008, y_f1[idx_f] + 0.080, flab, ha="center", va="bottom",
                fontsize=5.5, color="#B87400")
    mx5, my5 = 0.5 * (x_f1[4] + x_f1[5]), 0.5 * (y_f1[4] + y_f1[5])
    rot_arc = FancyArrowPatch(
        (mx5 - 0.004, my5 - 0.024), (mx5 + 0.008, my5 + 0.024),
        connectionstyle="arc3,rad=0.75", arrowstyle="-|>,head_length=3.2,head_width=2.0",
        color=PINK, lw=0.85, zorder=6,
    )
    ax.add_patch(rot_arc)
    ax.text(mx5 + 0.010, my5 - 0.048, r"Rotlet $m_j\mathbf{d}_{3,j}$",
            ha="center", va="top", fontsize=5.3, color=PINK)
    ax.text(0.352, 0.245,
            r"RSS segments ($\varepsilon_{\mathrm{pili}} = \sqrt{2}\,r_{\mathrm{pili}}$)",
            ha="center", va="top", fontsize=5.35, color=BLUE)

    # --- Appendage 2 (Upper side): clamped passive/active pilus ---
    s_f2 = np.linspace(0.0, 1.0, 6)
    x_f2 = cx + 0.016 + 0.078 * (s_f2 ** 1.35)
    y_f2 = cy + ry_cap + 0.018 + 0.235 * s_f2
    ax.plot([cx - 0.002, cx + 0.034], [cy + ry_cap + 0.016, cy + ry_cap + 0.016], color=BLACK, lw=1.4, zorder=5)
    ax.plot(x_f2, y_f2, color=GREEN, lw=1.5, zorder=4)
    ax.scatter(x_f2, y_f2, s=10, color="white", edgecolors=GREEN, linewidths=0.8, zorder=5)
    ax.text(cx + 0.056, cy + ry_cap + 0.052, "clamped\n" + r"($\theta_1,\phi_1,\psi_1$)",
            ha="left", va="center", fontsize=5.3, color=GREEN, linespacing=1.12)

    # Non-local hydrodynamic coupling dashed arc
    coupl_arc = FancyArrowPatch(
        (x_f2[3] + 0.012, y_f2[3] - 0.012), (x_f1[2] - 0.004, y_f1[2] + 0.035),
        connectionstyle="arc3,rad=-0.26",
        arrowstyle="<->,head_length=3.5,head_width=2.0",
        color=GREY, lw=0.75, ls="--", zorder=3,
    )
    ax.add_patch(coupl_arc)
    ax.text(0.340, 0.760, "Non-local\n" + r"$\mathbf{M}_{\mathrm{BB}},\mathbf{M}_{\mathrm{BP}},\mathbf{M}_{\mathrm{PB}},\mathbf{M}_{\mathrm{PP}}$"
            + "\n" + r"$+\,\mathbf{C}_{\mathrm{fwd/rev}},\,\mathbf{M}_{\mathrm{twist}}$",
            ha="center", va="center", fontsize=5.15, color=GREY, linespacing=1.18)

    # Bottom summary strip in panel (a)
    ax.text(0.225, 0.088,
            r"Global system: $\mathbf{L}\dot{\mathbf{z}} = \mathbf{R}$,  $\mathbf{L} = -\mathbf{B}\mathbf{A}\mathbf{Q}$"
            + "\n" + r"$\mathbf{W}_f\mathbf{C}_{\mathrm{fwd}} = \mathbf{C}_{\mathrm{rev}}^{\mathsf{T}}\mathbf{W}_m$,  "
            + r"$\boldsymbol{\Gamma} = \sum \mathbf{r}_i\!\times\!\mathbf{f}_i + \sum L_j m_j\mathbf{d}_{3,j}$",
            ha="center", va="center", fontsize=5.3, color=BLACK,
            bbox=dict(boxstyle="round,pad=0.3", fc="#EEF5FA", ec="#B8C4CE", lw=0.55),
            zorder=5)

    # =====================================================================
    # PANEL (b): Node-collocated 2nd-order SVD Kirchhoff stencil + SO(3) basis
    # =====================================================================
    p_im1 = np.array([0.482, 0.560])
    p_i   = np.array([0.585, 0.675])
    p_ip1 = np.array([0.696, 0.715])
    ax.plot([p_im1[0], p_i[0], p_ip1[0]], [p_im1[1], p_i[1], p_ip1[1]],
            color=BLUE, lw=2.0, zorder=3)
    ax.scatter([p_im1[0], p_i[0], p_ip1[0]], [p_im1[1], p_i[1], p_ip1[1]],
               s=[18, 28, 18], color=["white", VERMILION, "white"],
               edgecolors=[BLUE, BLACK, BLUE], linewidths=0.85, zorder=5)

    ax.text(p_im1[0] + 0.005, p_im1[1] - 0.032, r"$\mathbf{x}_{i-1}$", ha="center", va="top", fontsize=5.6)
    ax.text(p_i[0] + 0.008, p_i[1] - 0.032, r"node $i$", ha="left", va="top", fontsize=5.7, fontweight="bold", color=VERMILION)
    ax.text(p_ip1[0] - 0.008, p_ip1[1] - 0.028, r"$\mathbf{x}_{i+1}$", ha="center", va="top", fontsize=5.6)

    # Compute visually orthogonal tangent/normal unit vectors in physical (mm) aspect ratio
    def iso_frame(pa: np.ndarray, pb: np.ndarray, L_x: float) -> tuple[np.ndarray, np.ndarray]:
        dv_phys = np.array([(pb[0] - pa[0]) * asp, pb[1] - pa[1]])
        t_phys = dv_phys / np.linalg.norm(dv_phys)
        n_phys = np.array([-t_phys[1], t_phys[0]])
        t_ax = np.array([t_phys[0] / asp, t_phys[1]]) * (L_x * asp)
        n_ax = np.array([n_phys[0] / asp, n_phys[1]]) * (L_x * asp)
        return t_ax, n_ax

    m1 = 0.5 * (p_im1 + p_i)
    m2 = 0.5 * (p_i + p_ip1)
    t1_v, n1_v = iso_frame(p_im1, p_i, 0.026)
    t2_v, n2_v = iso_frame(p_i, p_ip1, 0.026)

    draw_arrow(ax, tuple(m1), tuple(m1 + t1_v), color=BLUE)
    draw_arrow(ax, tuple(m1), tuple(m1 + n1_v), color=GREEN)
    ax.text(m1[0] - 0.032, m1[1] + 0.055, r"seg $i\!-\!1$" + "\n" + r"$\mathbf{d}_{\alpha,i-1}$",
            ha="center", va="bottom", fontsize=5.1, color=BLUE, linespacing=1.1)

    draw_arrow(ax, tuple(m2), tuple(m2 + t2_v), color=BLUE)
    draw_arrow(ax, tuple(m2), tuple(m2 + n2_v), color=GREEN)
    ax.text(m2[0] + 0.012, m2[1] + 0.062, r"seg $i$: $\mathbf{d}_{\alpha,i}$",
            ha="center", va="bottom", fontsize=5.1, color=BLUE)

    # Nodal SVD polar-mean frame at node i (bisector in physical aspect ratio)
    tn_v, nn_v = iso_frame(p_im1, p_ip1, 0.031)
    draw_arrow(ax, tuple(p_i), tuple(p_i + tn_v), color=VERMILION)
    draw_arrow(ax, tuple(p_i), tuple(p_i + nn_v), color=VERMILION)
    ax.text(p_i[0] - 0.026, p_i[1] + 0.075, r"SVD mean $\mathbf{d}_\alpha^{(i)}$",
            ha="center", va="bottom", fontsize=5.4, fontweight="bold", color=VERMILION)

    # Central-difference curvature formula box
    ax.text(0.587, 0.435,
            r"Collocated $O(\Delta s_k^2)$ curvature:" + "\n"
            + r"$\kappa_1 = \mathbf{d}_3^{(i)}\!\cdot\!(\mathbf{d}_{2,i}-\mathbf{d}_{2,i-1})/\Delta s_k$" + "\n"
            + r"$\mathbf{R}_{\mathrm{rod}} = \mathcal{M}_{\mathrm{el}}(\boldsymbol{\kappa}-\boldsymbol{\kappa}_0) - \mathcal{M}_{\mathrm{act}}$",
            ha="center", va="center", fontsize=5.15, color=BLACK, linespacing=1.28,
            bbox=dict(boxstyle="round,pad=0.30", fc="#FFF7F2", ec="#E4B399", lw=0.6),
            zorder=5)

    # Bottom sub-diagram: Adaptive SO(3) basis switch
    ax.plot([0.470, 0.705], [0.322, 0.322], color="#D0DAE2", lw=0.6, ls="--", zorder=2)
    ax.text(0.587, 0.295, r"Adaptive $\mathrm{SO}(3)$ basis switch ($\det=+1$)",
            ha="center", va="center", fontsize=5.5, fontweight="bold", color=BLACK)

    ox, oy = 0.515, 0.112
    draw_arrow(ax, (ox, oy), (ox, oy + 0.138), color=GREY)
    ax.fill([ox, ox - 0.024, ox + 0.024], [oy, oy + 0.128, oy + 0.128],
            color=VERMILION, alpha=0.16, edgecolor=VERMILION, lw=0.55, ls=":")
    draw_arrow(ax, (ox, oy), (ox + 0.015, oy + 0.120), color=VERMILION)
    ax.text(ox, oy - 0.016, r"$\theta_j < \theta_{\mathrm{sw}}$" + "\n(near pole)", ha="center", va="top",
            fontsize=5.0, color=VERMILION, linespacing=1.08)

    draw_arrow(ax, (0.552, 0.178), (0.618, 0.178), color=BLUE, rad=-0.18)
    ax.text(0.585, 0.210, r"$\mathbf{R}_{\mathrm{local}}$", ha="center", va="bottom",
            fontsize=5.4, color=BLUE, fontweight="bold")

    nx, ny = 0.655, 0.112
    draw_arrow(ax, (nx, ny), (nx, ny + 0.138), color=GREY)
    draw_arrow(ax, (nx, ny), (nx + 0.046, ny + 0.056), color=GREEN)
    ax.text(nx + 0.005, ny - 0.016, r"$\theta'_j \approx \pi/2$" + "\n(regular)", ha="center", va="top",
            fontsize=5.0, color=GREEN, linespacing=1.08)

    # =====================================================================
    # PANEL (c): Two-tier Brownian dynamics
    # =====================================================================
    t1_box = FancyBboxPatch(
        (0.746, 0.520), 0.232, 0.375,
        boxstyle="round,pad=0.004,rounding_size=0.010",
        lw=0.65, edgecolor=BLUE, facecolor="#F2F8FC", zorder=2,
    )
    ax.add_patch(t1_box)
    ax.text(0.862, 0.878, "Tier 1: Body 6-DOF Force Realisation",
            ha="center", va="top", fontsize=5.7, fontweight="bold", color=BLUE, zorder=5)

    mx1, my1 = 0.802, 0.768
    mhl, mrx = 0.024, 0.014
    mry = mrx * asp
    mcx = np.concatenate([mx1 - mhl + mrx * np.cos(th_l), mx1 + mhl + mrx * np.cos(th_r)])
    mcy = np.concatenate([my1 + mry * np.sin(th_l), my1 + mry * np.sin(th_r)])
    ax.fill(mcx, mcy, facecolor="#DDF1EA", edgecolor=GREEN, lw=0.8, zorder=3)
    s_m1 = np.linspace(0, 1, 15)
    ax.plot(mx1 + mhl + mrx + 0.080 * s_m1, my1 + 0.016 * np.sin(np.pi * s_m1),
            color=BLUE, lw=1.15, zorder=4)
    draw_arrow(ax, (mx1, my1), (mx1 - 0.032, my1 + 0.062), color=VERMILION)
    ax.text(mx1 - 0.006, my1 + 0.058, r"$\mathbf{f}_{\mathrm{th}}$", ha="center", va="bottom",
            fontsize=5.6, color=VERMILION, fontweight="bold")
    ax.text(0.862, 0.622,
            r"$\mathbf{f}_{\mathrm{th}} = \mathbf{M}_{\mathrm{eff}}^{-1}\,\delta\mathbf{U}/\Delta t_B$" + "\n"
            + r"held constant over $[t_n, t_n\!+\!\Delta t_B]$" + "\n"
            + "• Continuous root (no kink)\n"
            + "• Implicit Itô drift (rigid bodies)",
            ha="center", va="center", fontsize=5.05, color=BLACK, linespacing=1.24, zorder=5)

    t2_box = FancyBboxPatch(
        (0.746, 0.048), 0.232, 0.445,
        boxstyle="round,pad=0.004,rounding_size=0.010",
        lw=0.65, edgecolor=VERMILION, facecolor="#FFF7F2", zorder=2,
    )
    ax.add_patch(t2_box)
    ax.text(0.862, 0.476, r"Tier 2: Body + Slow Modes ($a_1,\dots,a_n$)",
            ha="center", va="top", fontsize=5.7, fontweight="bold", color=VERMILION, zorder=5)

    mx2, my2 = 0.788, 0.352
    mhl2, mrx2 = 0.018, 0.011
    mry2 = mrx2 * asp
    mcx2 = np.concatenate([mx2 - mhl2 + mrx2 * np.cos(th_l), mx2 + mhl2 + mrx2 * np.cos(th_r)])
    mcy2 = np.concatenate([my2 + mry2 * np.sin(th_l), my2 + mry2 * np.sin(th_r)])
    ax.fill(mcx2, mcy2, facecolor="#DDF1EA", edgecolor=GREEN, lw=0.75, zorder=3)
    s_m2 = np.linspace(0, 1, 20)
    xp2 = mx2 + mhl2 + mrx2 + 0.005 + 0.125 * s_m2
    yp2 = my2 + 0.040 * np.sin(1.25 * np.pi * s_m2) * (s_m2 ** 0.85)
    ax.plot(xp2, yp2, color=BLUE, lw=1.35, zorder=4)
    for ii, dy_f in ((5, 0.058), (11, -0.058), (16, 0.058)):
        draw_arrow(ax, (xp2[ii], yp2[ii]), (xp2[ii] - 0.005, yp2[ii] + dy_f), color=ORANGE)
    ax.text(xp2[16] - 0.004, yp2[16] + 0.064, r"$\mathbf{F}_{\mathrm{pili}}$", ha="center", va="bottom",
            fontsize=5.4, color="#B87400", fontweight="bold")
    t2_arc = FancyArrowPatch(
        (xp2[8] - 0.003, yp2[8] - 0.022), (xp2[8] + 0.006, yp2[8] + 0.022),
        connectionstyle="arc3,rad=0.75", arrowstyle="-|>,head_length=2.8,head_width=1.8",
        color=PINK, lw=0.85, zorder=5,
    )
    ax.add_patch(t2_arc)
    ax.text(xp2[8] + 0.014, yp2[8] - 0.032, r"$\mathbf{m}_{\mathrm{pili}}$",
            ha="left", va="top", fontsize=5.4, color=PINK, fontweight="bold")

    ax.text(0.862, 0.172,
            r"Constrained probe ($\mathbf{A}_{\mathrm{hold}}^{\mathsf{T}}\dot{\mathbf{x}}=0$):" + "\n"
            + r"$\mathbf{F}_{\mathrm{pili}} = \mathbf{P}_{\mathrm{load}}[\mathbf{f}_{\mathrm{th}};\mathbf{g}]$, "
            + r"$\mathbf{m}_{\mathrm{pili}} = \mathbf{P}_m[\mathbf{f}_{\mathrm{th}};\mathbf{g}]$" + "\n"
            + "• Held-load drift fix " + r"$-\tilde{k}_B T\mathbf{c}$" + "\n"
            + "• Restores slow-mode equipartition\n"
            + "• Window: " + r"$\tau_{\mathrm{det}} \lesssim \Delta t_B \lesssim \tau_{\mathrm{slow}}/4$",
            ha="center", va="center", fontsize=4.95, color=BLACK, linespacing=1.22, zorder=5)

    fig.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
    save_all(fig, "fig_physical_model")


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
        (0.0, -2.0, -3.2),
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
        for fn in dispatch.values():
            fn()


if __name__ == "__main__":
    main()
