"""Generate additional Elsevier CPC paper figures for BacEHD.

Produces five publication-ready figures at Elsevier CPC double-column width
(190 mm) using the repository's unified Arial / Okabe-Ito / inward-tick style:
  1. fig_parallel_and_gpu   (Sec. 5.2-5.3) — parfor strong scaling & GPU flowfield
  2. fig_app_cyanobacteria  (Sec. 6.2) — Pilus arrangement, flexibility & shear
  3. fig_app_ecoli          (Sec. 6.3) — E. coli motor swimming & XZ flow field
  4. fig_app_chlamy         (Sec. 6.4) — Chlamydomonas 3-D beat, spin & superhelix
  5. fig_si_chlamy_spin     (Fig. S7) — chiral three-dimensional spin superposition

All numerical plots read directly from verified CSV / MAT outputs; no synthetic
data are generated.

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-25
Updated: 2026-12-04 — symbols of the paper in Figs. 1, 2 and 13 (torques Gamma,
                     segment index j, moments calligraphic M, helix R_h and Lambda).
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import h5py
import matplotlib._mathtext as _mathtext
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io as sio
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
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


def save_all(
    fig: plt.Figure,
    name: str,
    sync_ms: bool = True,
) -> None:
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
# New Main Fig. 6: Combined Operator, End-to-End, parfor, & GPU Scaling (170 mm)
# ---------------------------------------------------------------------------
def fig_performance_combined() -> None:
    ops = pd.read_csv(CPC_DIR / "performance_benchmark_operators.csv")
    e2e = pd.read_csv(CPC_DIR / "performance_benchmark_e2e.csv")
    par = pd.read_csv(CPC_DIR / "parallel_scaling_benchmark.csv")
    flw = pd.read_csv(CPC_DIR / "flowfield_gpu_benchmark.csv")

    p1t = par[par["blas_threads_per_worker"] == 1].sort_values("n_workers")
    pdef = par[par["mode"] == "serial_default_blas"].iloc[0]

    apply_cpc_style()
    fig, ax_grid = plt.subplots(
        2, 2, figsize=(W170, 112 * MM), layout="constrained",
    )
    ax_a, ax_b = ax_grid[0, 0], ax_grid[0, 1]
    ax_c, ax_d = ax_grid[1, 0], ax_grid[1, 1]

    # (a) Single-call RHS (Block Schur) and Jacobian (3-colour) speedups
    xpos = np.arange(len(ops))
    w = 0.36
    short_labels = [
        f"M={int(r.M_pili)}\nN={int(r.N_body_actual)}" for _, r in ops.iterrows()
    ]
    b1 = ax_a.bar(
        xpos - w / 2, ops["rhs_speedup"], width=w,
        color=BLUE, edgecolor=CHARCOAL, linewidth=0.4, label="RHS (Block Schur)",
    )
    b2 = ax_a.bar(
        xpos + w / 2, ops["jac_speedup"], width=w,
        color=ORANGE, edgecolor=CHARCOAL, linewidth=0.4, label="Jacobian (3-colour)",
    )
    ax_a.axhline(1.0, color=GREY, lw=0.6, ls="--", zorder=0)
    ax_a.set_yscale("log")
    ax_a.set_xticks(xpos)
    ax_a.set_xticklabels(short_labels, fontsize=6.4)
    ax_a.set_ylabel("Speedup vs legacy dense + FD")
    ax_a.set_ylim(0.8, max(float(ops["jac_speedup"].max()) * 3.0, 150.0))
    ax_a.legend(loc="upper left", fontsize=6.2, handlelength=1.2)
    for bar_i, bar in enumerate(list(b1) + list(b2)):
        h = bar.get_height()
        dx_pt = -1.8 if bar_i < len(b1) else 1.8
        ax_a.annotate(
            f"{h:.0f}x" if h >= 10 else f"{h:.1f}x",
            xy=(bar.get_x() + bar.get_width() / 2, h),
            xytext=(dx_pt, 2.5),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6.1,
            color=CHARCOAL,
        )
    polish_ax(ax_a, log_clean=True)

    # (b) End-to-end ODE integration wall-clock times & speedups
    xe = np.arange(len(e2e))
    w_e = 0.33
    off_e = 0.19
    e_labels = ["Det. settling\n(1 pilus, 0.5 s)", "Brownian\n(1 pilus, 0.2 s)"]
    if len(e2e) != 2:
        e_labels = [str(x) for x in e2e["case_id"]]
    ax_b.bar(
        xe - off_e, e2e["wall_legacy_s"], width=w_e,
        color=REF, edgecolor=CHARCOAL, linewidth=0.4, label="Legacy (dense + FD)",
    )
    ax_b.bar(
        xe + off_e, e2e["wall_v10_s"], width=w_e,
        color=BLUE, edgecolor=CHARCOAL, linewidth=0.4, label="BacEHD (Schur + 3-colour)",
    )
    ax_b.set_xticks(xe)
    ax_b.set_xticklabels(e_labels, fontsize=6.6)
    ax_b.set_xlim(-0.52, len(e2e) - 0.38)
    ax_b.set_ylabel("Wall-clock time (s)")
    ax_b.set_ylim(0, float(e2e["wall_legacy_s"].max()) * 1.28)
    ax_b.legend(loc="upper left", fontsize=6.2, handlelength=1.2)
    for idx, (_, row) in enumerate(e2e.iterrows()):
        ax_b.annotate(
            f"{row.speedup:.1f}x\ndiff {row.end_pos_rel_diff:.1e}",
            xy=(idx + off_e, row.wall_v10_s),
            xytext=(3, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6.1,
            color=CHARCOAL,
        )
    polish_ax(ax_b)

    # (c) Multi-worker parfor strong scaling speedup (with parallel efficiency annotated)
    w_par = p1t["n_workers"].to_numpy(dtype=float)
    sp_par = p1t["speedup_vs_1w1t"].to_numpy(dtype=float)
    eff_par = p1t["efficiency_pct"].to_numpy(dtype=float)
    ax_c.plot(w_par, w_par, color=GREY, ls="--", lw=0.85, label="Ideal linear")
    ax_c.plot(
        w_par, sp_par, color=BLUE, lw=1.2,
        label="parfor (1 BLAS/worker)", **marker_style(BLUE, "o", size=4.6),
    )
    sp_serial24 = float(pdef["speedup_vs_1w1t"])
    ax_c.plot(
        [1.0], [sp_serial24], lw=0,
        label="Serial (24 BLAS threads)", **marker_style(ORANGE, "s", size=4.8),
    )
    ax_c.annotate(
        f"{sp_serial24:.2f}x", xy=(1.0, sp_serial24), xytext=(-1, 5),
        textcoords="offset points", ha="left", va="bottom",
        fontsize=6.0, color=ORANGE, fontweight="bold",
    )
    ann_cfg = {
        2: (5, -2, "left", "top"),
        4: (5, -2, "left", "top"),
        8: (4, -3, "left", "top"),
        16: (-4, 5, "right", "bottom"),
    }
    for xi, yi, ev in zip(w_par, sp_par, eff_par):
        xi_i = int(round(xi))
        if xi_i in ann_cfg:
            dx_pt, dy_pt, ha_a, va_a = ann_cfg[xi_i]
            ax_c.annotate(
                f"{yi:.2f}x ({ev:.0f}%)", xy=(xi, yi), xytext=(dx_pt, dy_pt),
                textcoords="offset points", ha=ha_a, va=va_a,
                fontsize=6.1, color=NAVY, fontweight="bold",
            )
    ax_c.set_xlabel("Number of parfor workers")
    ax_c.set_ylabel("Speedup vs 1 worker (1 BLAS)")
    ax_c.set_xticks([1, 2, 4, 8, 16])
    ax_c.set_xlim(0.2, 17.6)
    ax_c.set_ylim(-0.8, 17.5)
    ax_c.legend(loc="upper left", fontsize=6.1, handlelength=1.4)
    polish_ax(ax_c)

    # (d) 12-frame E. coli 3-plane flow-field reconstruction stacked wall time
    xf = np.arange(len(flw))
    f_t = flw["force_s"].to_numpy(dtype=float)
    v_t = flw["velocity_s"].to_numpy(dtype=float)
    s_t = flw["streamlines_s"].to_numpy(dtype=float)
    tot = flw["total_s"].to_numpy(dtype=float)
    sp_f = flw["speedup_vs_serial"].to_numpy(dtype=float)

    bw = 0.48
    ax_d.bar(xf, f_t, width=bw, color=GREEN, edgecolor=CHARCOAL, lw=0.4, label="Force extraction")
    ax_d.bar(xf, v_t, width=bw, bottom=f_t, color=BLUE, edgecolor=CHARCOAL, lw=0.4, label="3-plane velocity")
    ax_d.bar(xf, s_t, width=bw, bottom=f_t + v_t, color=ORANGE, edgecolor=CHARCOAL, lw=0.4, label="2-D streamlines")
    for idx, (tv, sv) in enumerate(zip(tot, sp_f)):
        txt = f"{tv:.2f} s" if idx == 0 else f"{tv:.2f} s\n({sv:.2f}x)"
        ax_d.annotate(
            txt, xy=(idx, tv), xytext=(0, 3), textcoords="offset points",
            ha="center", va="bottom", fontsize=6.2, color=CHARCOAL,
        )
    ax_d.set_xticks(xf)
    ax_d.set_xticklabels(["CPU\nserial", "CPU\nThreads (8)", "GPU FP64 +\nThreads (8)"], fontsize=6.4)
    ax_d.set_ylabel("Wall-clock time, 12 frames (s)")
    ax_d.set_ylim(0, tot.max() * 1.35)
    ax_d.legend(loc="upper right", fontsize=6.1, handlelength=1.1)
    gpu_err = float(flw.loc[flw["mode"] == "gpu_plus_threadpool", "fp64_rel_err"].iloc[0])
    ax_d.text(
        0.96, 0.65, f"GPU vs CPU FP64:\nmax rel err {gpu_err:.1e}",
        transform=ax_d.transAxes, ha="right", va="top",
        fontsize=6.0, color=GREY,
    )
    polish_ax(ax_d)

    cpc_panel_labels(fig, axes=[ax_a, ax_b, ax_c, ax_d], dx_pt=-10.0, dy_pt=3.0)
    save_all(fig, "fig_performance_combined")


# ---------------------------------------------------------------------------
# Main Fig. 8: Application 1 — Cyanobacterial Pili Sedimentation, Shear & Thermal (170 mm)
# ---------------------------------------------------------------------------
def _draw_pili_arrangement_strip(ax_strip: list, arr_styles: list) -> None:
    """Draw five 3-D orthographic vector capsule+pili conformation icons."""
    # Camera looking mostly from -y with gentle +x and +z elevation so +/-x, +/-y, +/-z
    # are all clearly separated with zero collinear overlap.
    cam = np.array([0.28, -0.84, 0.46], dtype=float)
    cam /= np.linalg.norm(cam)
    up = np.array([0.0, 0.0, 1.0], dtype=float)
    s_right = np.cross(up, cam)
    s_right /= np.linalg.norm(s_right)
    s_up = np.cross(cam, s_right)
    s_up /= np.linalg.norm(s_up)

    def proj(p3: np.ndarray) -> tuple[float, float, float]:
        return float(p3 @ s_right), float(p3 @ s_up), float(p3 @ cam)

    a_cap = 1.25
    b_cap = 0.40
    c_cyl = a_cap - b_cap  # 0.85
    L_pil = 1.55

    # Exact attachment roots & outward unit directions matching src/geometry/pili_building.m
    site_map = {
        "mono": [((-a_cap, 0.0, 0.0), (-1.0, 0.0, 0.0))],
        "amphi": [((-a_cap, 0.0, 0.0), (-1.0, 0.0, 0.0)), ((a_cap, 0.0, 0.0), (1.0, 0.0, 0.0))],
        "lat2": [((0.0, b_cap, 0.0), (0.0, 1.0, 0.0)), ((0.0, -b_cap, 0.0), (0.0, -1.0, 0.0))],
        "lat4": [
            ((0.0, b_cap, 0.0), (0.0, 1.0, 0.0)),
            ((0.0, -b_cap, 0.0), (0.0, -1.0, 0.0)),
            ((0.0, 0.0, b_cap), (0.0, 0.0, 1.0)),
            ((0.0, 0.0, -b_cap), (0.0, 0.0, -1.0)),
        ],
        "hemi4": [
            ((-c_cyl, b_cap, 0.0), (0.0, 1.0, 0.0)),
            ((-c_cyl, -b_cap, 0.0), (0.0, -1.0, 0.0)),
            ((c_cyl, 0.0, b_cap), (0.0, 0.0, 1.0)),
            ((c_cyl, 0.0, -b_cap), (0.0, 0.0, -1.0)),
        ],
    }

    # Precompute projected 2-D capsule stadium outline (exact orthographic silhouette)
    pL_x, pL_y, _ = proj(np.array([-c_cyl, 0.0, 0.0]))
    pR_x, pR_y, _ = proj(np.array([c_cyl, 0.0, 0.0]))
    ang_axis = np.arctan2(pR_y - pL_y, pR_x - pL_x)
    th_r = np.linspace(ang_axis - np.pi / 2, ang_axis + np.pi / 2, 36)
    th_l = np.linspace(ang_axis + np.pi / 2, ang_axis + 3 * np.pi / 2, 36)
    cap_x = np.concatenate([pR_x + b_cap * np.cos(th_r), pL_x + b_cap * np.cos(th_l)])
    cap_y = np.concatenate([pR_y + b_cap * np.sin(th_r), pL_y + b_cap * np.sin(th_l)])

    # Subtle cap-cylinder junction ellipses (x = +/- c_cyl) for 3-D depth cue
    phi_ring = np.linspace(0.0, 2.0 * np.pi, 64)
    ring_pts = {}
    for x0 in (-c_cyl, c_cyl):
        pts3 = np.column_stack([
            np.full_like(phi_ring, x0),
            b_cap * np.cos(phi_ring),
            b_cap * np.sin(phi_ring),
        ])
        rx = pts3 @ s_right
        ry = pts3 @ s_up
        rz = pts3 @ cam
        ring_pts[x0] = (rx, ry, rz)

    for idx, (ax, (key, lbl, col, mk, _ls)) in enumerate(zip(ax_strip, arr_styles)):
        ax.set_aspect("equal", adjustable="box")
        ax.axis("off")

        # Draw back-side pili behind the capsule, front-side pili in front
        for root_xyz, dir_xyz in site_map[key]:
            r0 = np.array(root_xyz, dtype=float)
            d0 = np.array(dir_xyz, dtype=float)
            r1 = r0 + L_pil * d0
            x0, y0, z0 = proj(r0)
            x1, y1, z1 = proj(r1)
            is_front = (z0 >= -0.10) or (z1 > 0.25)
            zord = 5 if is_front else 1
            alp = 1.0 if is_front else 0.72
            ax.plot([x0, x1], [y0, y1], color=col, lw=1.45, solid_capstyle="round", alpha=alp, zorder=zord)
            if is_front:
                ax.plot(x0, y0, marker="o", markersize=2.2, color=col, markeredgecolor="white",
                        markeredgewidth=0.35, zorder=6)

        # Draw shaded capsule body
        ax.fill(cap_x, cap_y, facecolor="#E8ECEF", edgecolor="#222222", lw=0.75, zorder=3)
        # Subtle longitudinal highlight on upper cylinder flank
        hi_x = np.array([pL_x, pR_x]) - 0.16 * np.sin(ang_axis)
        hi_y = np.array([pL_y, pR_y]) + 0.16 * np.cos(ang_axis)
        ax.plot(hi_x, hi_y, color="white", lw=1.4, alpha=0.65, solid_capstyle="round", zorder=3.5)
        # Front-facing arcs of cap-cylinder junction rings
        for x0 in (-c_cyl, c_cyl):
            rx, ry, rz = ring_pts[x0]
            front = rz >= 0.0
            rx_f = np.where(front, rx, np.nan)
            ry_f = np.where(front, ry, np.nan)
            ax.plot(rx_f, ry_f, color="#9AA3AD", lw=0.45, zorder=3.6)

        ax.set_xlim(-3.05, 3.05)
        ax.set_ylim(-2.50, 2.20)

        # Compact centred colour-coded marker + label directly below each conformation
        # Offset scales slightly with label length so marker+text pair is visually centred
        x_mk = -0.38 - 0.085 * len(lbl)
        ax.plot(x_mk, -2.18, color=col, ls="none", zorder=7, **marker_style(col, mk, size=3.8))
        ax.text(x_mk + 0.36, -2.18, lbl, ha="left", va="center", fontsize=6.5, color=CHARCOAL, zorder=7)

        # Tiny body-frame triad (x, y, z) on the far left of the first schematic
        if idx == 0:
            ox, oy = -2.55, -1.25
            al = 0.58
            for vec, name, dx_t, dy_t in [
                (np.array([1, 0, 0]), "x", 0.14, -0.02),
                (np.array([0, 1, 0]), "y", 0.12, 0.10),
                (np.array([0, 0, 1]), "z", 0.00, 0.16),
            ]:
                vx, vy, _ = proj(vec)
                ax.annotate(
                    "", xy=(ox + al * vx, oy + al * vy), xytext=(ox, oy),
                    arrowprops=dict(arrowstyle="-|>,head_length=0.22,head_width=0.12",
                                    color=GREY, lw=0.55, shrinkA=0, shrinkB=0),
                    zorder=6,
                )
                ax.text(ox + (al + 0.12) * vx + dx_t * 0.4, oy + (al + 0.12) * vy + dy_t * 0.4,
                        name, ha="center", va="center", fontsize=5.6, fontstyle="italic", color=GREY)


def fig_app_cyanobacteria() -> None:
    arr = pd.read_csv(PAPER_DIR / "sed_arrangement_length.csv")
    flx = pd.read_csv(PAPER_DIR / "sed_flexibility.csv")
    shr = pd.read_csv(PAPER_DIR / "sed_shear.csv")
    th_csv = CPC_DIR / "cyano_thermal_sed_comparison.csv"
    has_thermal = th_csv.is_file()

    # Five retained arrangements (8 around caps removed per author revision)
    arr_styles = [
        ("mono", "1 polar", BLUE, "o", "-"),
        ("amphi", "2 polar", SKY, "s", "-"),
        ("lat2", "2 lateral", GREEN, "^", "-"),
        ("lat4", "4 lateral", ORANGE, "D", "-"),
        ("hemi4", "4 asymmetric", VERMILION, "v", "--"),
    ]

    apply_cpc_style()
    if has_thermal:
        w_mm, h_mm = 170.0, 138.0
        fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))

        def _ax_mm(x_m: float, y_m: float, wm: float, hm: float):
            return fig.add_axes([x_m / w_mm, y_m / h_mm, wm / w_mm, hm / h_mm])

        # Generous breathing room between 5-model strip and panels (a,b); tight gutters in 2x2 grid
        strip_w = 166.0 / 5.0
        ax_strip = [_ax_mm(2.0 + i * strip_w, 115.2, strip_w, 20.5) for i in range(5)]

        w_pan, h_pan = 70.5, 41.5
        x_l, x_r = 12.0, 97.5        # col-1 right=82.5, gutter=15.0, col-2 right=168.0
        y_row2, y_row1 = 10.8, 64.8  # bottom margin=10.8, row-2 top=52.3, gutter=12.5, row-1 top=106.3
        axes = [
            _ax_mm(x_l, y_row1, w_pan, h_pan),
            _ax_mm(x_r, y_row1, w_pan, h_pan),
            _ax_mm(x_l, y_row2, w_pan, h_pan),
            _ax_mm(x_r, y_row2, w_pan, h_pan),
        ]
    else:
        fig = plt.figure(figsize=(W170, 88 * MM), layout="constrained")
        outer = fig.add_gridspec(2, 1, height_ratios=[0.35, 1.0], hspace=0.09)
        gs_top = outer[0].subgridspec(1, 5, wspace=0.06)
        ax_strip = [fig.add_subplot(gs_top[0, i]) for i in range(5)]
        gs_bot = outer[1].subgridspec(1, 3, wspace=0.14)
        axes = [fig.add_subplot(gs_bot[0, c]) for c in range(3)]

    _draw_pili_arrangement_strip(ax_strip, arr_styles)

    # (a) Arrangement & pilus length drag reduction (5 arrangements)
    ax = axes[0]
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
    ax.set_ylim(0.24, 1.06)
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
    ax.set_ylabel(r"Mean $V_{\mathrm{sink}}$ (µm/s)")
    ax.set_ylim(0.058, 0.174)
    ax.legend(loc="lower left", fontsize=6.4, handlelength=1.5)
    r_min = float(shr["dX_over_follow_fluid"].min())
    r_max = float(shr["dX_over_follow_fluid"].max())
    ax.text(
        0.96, 0.94, rf"$H = 100$ µm; $\Delta X / \Delta X_{{\mathrm{{fluid}}}} \in [{r_min:.2f}, {r_max:.2f}]$",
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
        ax.plot(t_ful["t_s"], t_ful["chord_mean"], color=BLUE, lw=1.15, label="Tier 2: body + pilus (mean)")
        ax.plot(t_ful["t_s"], t_ful["chord_min"], color=NAVY, lw=0.72, ls="-", alpha=0.65, label="Tier 2: min across 4 pili")
        ax.set_xlabel("Time $t$ (s)")
        ax.set_ylabel(r"Pilus end-to-end ratio $c_{\mathrm{chord}}/L$")
        ax.set_xlim(0.0, 10.0)
        ax.set_ylim(0.40, 1.04)
        ax.legend(loc="lower left", fontsize=5.9, handlelength=1.35, borderaxespad=0.22)
        note = r"4 pili ($3$ µm), $293.15$ K"
        e_csv = CPC_DIR / "cyano_thermal_energy_summary.csv"
        if e_csv.is_file():
            tw = float(pd.read_csv(e_csv)["twist_energy_max_kT"].iloc[0])
            mant, expo = f"{tw:.1e}".split("e")
            note += "\n" + rf"twist $\leq {mant}\times 10^{{{int(expo)}}}\,k_B T$"
        ax.text(0.96, 0.06, note, transform=ax.transAxes, ha="right", va="bottom",
                fontsize=6.0, color=GREY)
        polish_ax(ax)

    if has_thermal:
        lbl_kw = dict(fontsize=8.5, fontweight="bold", fontfamily="Arial", color=BLACK, ha="left", va="bottom")
        fig.text(1.5 / w_mm, 108.0 / h_mm, "(a)", **lbl_kw)
        fig.text(84.2 / w_mm, 108.0 / h_mm, "(b)", **lbl_kw)
        fig.text(1.5 / w_mm, 54.0 / h_mm, "(c)", **lbl_kw)
        fig.text(84.2 / w_mm, 54.0 / h_mm, "(d)", **lbl_kw)
    else:
        cpc_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    save_all(fig, "fig_app_cyanobacteria")


# ---------------------------------------------------------------------------
# Main Fig. 9: Application 2 — E. coli Single-Flagellum Motor Swimmer (170 mm)
# ---------------------------------------------------------------------------
def fig_app_ecoli() -> None:
    mat = sio.loadmat(CPC_DIR / "app_ecoli_chlamy_plotdata.mat", squeeze_me=True, struct_as_record=False)
    ec = mat["ec"]
    t = np.asarray(ec.t, dtype=float)
    X = np.asarray(ec.X_um, dtype=float)

    dec_path = CPC_DIR / "ecoli_flow_decay.mat"
    dec = sio.loadmat(dec_path, squeeze_me=True)

    r_um = np.asarray(dec["r_um"], dtype=float)
    u_px = np.asarray(dec["u_plusX_um_s"], dtype=float)
    u_mx = np.asarray(dec["u_minusX_um_s"], dtype=float)
    u_eq = np.asarray(dec["u_eq_um_s"], dtype=float)
    A_dip = float(dec["A_dip_um3_s"])
    x_dip = float(dec["x_dip_rel_um"])

    apply_cpc_style()
    w_mm, h_mm = 170.0, 105.0
    fig = plt.figure(figsize=(w_mm * MM, h_mm * MM))

    def _ax_mm(x_m: float, y_m: float, wm: float, hm: float):
        return fig.add_axes([x_m / w_mm, y_m / h_mm, wm / w_mm, hm / h_mm])

    # Explicit mm grid: minimal dead whitespace, flush column alignment, and exact 24:14 aspect on (c,d)
    w_cd = 69.5
    h_cd = w_cd * (14.0 / 24.0)   # 40.54 mm
    x_c, y_cd = 10.5, 9.0
    x_d = x_c + w_cd + 4.0        # 84.0 mm (right edge 153.5 mm)
    x_cb, w_cb = 155.5, 2.8       # right edge 158.3 mm

    x_a, w_a = 18.5, 61.5         # right edge 80.0 mm (flush with right edge of panel c)
    x_b, w_b = 99.0, 59.3         # shifted +4.0 mm right (~2 char gap past "(b)"); flush at 158.3 mm
    y_ab, h_ab = 61.0, 38.5       # top edge 99.5 mm

    ax_a = _ax_mm(x_a, y_ab, w_a, h_ab)
    ax_b = _ax_mm(x_b, y_ab, w_b, h_ab)
    ax_c = _ax_mm(x_c, y_cd, w_cd, h_cd)
    ax_d = _ax_mm(x_d, y_cd, w_cd, h_cd)
    cax = _ax_mm(x_cb, y_cd, w_cb, h_cd)

    # (a) Signed relative deviation of same-geometry local RFT & non-local uncoupled SBT vs BacEHD (0%)
    U_ref = float(dec["U_fwd_um_s"])
    F_ref = float(dec["F_body_pN"])
    fr_ref = float(dec["f_rel_Hz"])
    fb_ref = float(dec["f_body_Hz"])
    eta_ref = float(dec["eta_bare_pct"])

    # Exact values computed on identical geometry, bare-body MRS drag, and linear motor curve
    # by paper_export_app_plotdata.m (Lighthill 1976 local RFT vs Johnson 1980 non-local SBT):
    lh_vals = np.asarray(dec["lh_vals"], dtype=float).ravel()
    sbt_vals = np.asarray(dec["sbt_vals"], dtype=float).ravel()
    ref_vals = [eta_ref, U_ref, F_ref, fb_ref, fr_ref]
    lh_dev = [(v - r) / r * 100.0 for v, r in zip(lh_vals, ref_vals)]
    sbt_dev = [(v - r) / r * 100.0 for v, r in zip(sbt_vals, ref_vals)]

    # Reverse so Efficiency sits at the top and Motor f_rel at the bottom
    y_pos = np.arange(5)[::-1]
    labels_a = [
        f"Efficiency $\\eta_{{\\mathrm{{swim}}}}$\n({eta_ref:.2f}%)",
        f"Speed $U_{{\\mathrm{{fwd}}}}$\n({U_ref:.2f} µm/s)",
        f"Thrust $F$\n({F_ref:.3f} pN)",
        f"Body spin $f_{{\\mathrm{{b}}}}$\n({fb_ref:.1f} Hz)",
        f"Motor $f_{{\\mathrm{{rel}}}}$\n({fr_ref:.1f} Hz)",
    ]
    bar_h = 0.34
    ax_a.axvline(0.0, color=CHARCOAL, lw=0.85, zorder=2)
    ax_a.barh(y_pos + bar_h / 2, lh_dev, height=bar_h, color=ORANGE, edgecolor="#7C4F00",
              linewidth=0.35, label="Lighthill RFT (local)", zorder=3)
    ax_a.barh(y_pos - bar_h / 2, sbt_dev, height=bar_h, color=BLUE, edgecolor="#003E63",
              linewidth=0.35, label="Johnson SBT (non-local)", zorder=3)

    def _fmt_pct(val: float) -> str:
        if abs(val) < 0.1:
            return f"\u2212{abs(val):.2f}%" if val < 0 else f"+{val:.2f}%"
        return f"+{val:.1f}%" if val >= 0 else f"\u2212{abs(val):.1f}%"

    for yi, ld, sd in zip(y_pos, lh_dev, sbt_dev):
        ax_a.text(ld + (1.8 if ld >= 0 else -1.8), yi + bar_h / 2, _fmt_pct(ld),
                  ha=("left" if ld >= 0 else "right"), va="center", fontsize=5.35, color=CHARCOAL)
        ax_a.text(sd + (1.8 if sd >= 0 else -1.8), yi - bar_h / 2, _fmt_pct(sd),
                  ha=("left" if sd >= 0 else "right"), va="center", fontsize=5.35, color=CHARCOAL)

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels(labels_a, fontsize=5.9)
    ax_a.set_xlim(-34.0, 92.0)
    ax_a.set_ylim(-0.62, 4.65)
    ax_a.set_xticks([-20, 0, 20, 40, 60, 80])
    ax_a.set_xlabel("Deviation from BacEHD (%)")
    ax_a.tick_params(axis="y", length=0, pad=3.0)
    ax_a.legend(loc="lower right", fontsize=5.45, handlelength=1.1, borderaxespad=0.28)
    polish_ax(ax_a, x_margin=0.0, y_margin=0.0)
    ax_a.tick_params(axis="y", which="both", length=0, left=False, right=False)

    # (b) Near-to-far-field velocity decay |u(r)| vs matched pusher point-dipole asymptotes
    m_px = r_um >= 4.5
    m_mx = r_um >= 5.8
    m_eq = r_um >= 1.5

    ax_b.axvspan(1.5, 10.0, color="#EEF2F7", alpha=0.85, zorder=0)
    ax_b.text(1.75, 0.020, "Near field\n(>15% dipole err)", ha="left", va="bottom",
              fontsize=5.8, color=GREY, zorder=1)
    ax_b.text(1.75, 120.0, rf"$A = {A_dip:.1f}$ µm$^3$/s", ha="left", va="top",
              fontsize=5.8, color=CHARCOAL, zorder=1)

    r_ref = np.logspace(np.log10(2.0), np.log10(80.0), 120)
    ax_b.loglog(r_ref, 2.0 * A_dip / r_ref**2, color=BLACK, lw=0.85, ls="--",
                label=r"Dipole $2A/r^2$, axial (Ax)")
    ax_b.loglog(r_ref, A_dip / r_ref**2, color=BLACK, lw=0.85, ls=":",
                label=r"Dipole $A/r^2$, equatorial (Eq)")
    ax_b.loglog(r_um[m_px], u_px[m_px], color=BLUE, lw=1.25, label=r"BacEHD axial ($+X$)")
    ax_b.loglog(r_um[m_mx], u_mx[m_mx], color=VERMILION, lw=1.15, ls="-", alpha=0.85, label=r"BacEHD axial ($-X$)")
    ax_b.loglog(r_um[m_eq], u_eq[m_eq], color=GREEN, lw=1.25, label=r"BacEHD equatorial (Eq)")

    ax_b.set_xlim(1.5, 78.0)
    ax_b.set_ylim(0.012, 160.0)
    ax_b.set_xlabel(r"Distance from dipole centre $r$ (µm)")
    ax_b.set_ylabel(r"Phase-averaged speed $|u|$ (µm/s)")
    ax_b.legend(loc="upper right", fontsize=5.55, handlelength=1.4, borderaxespad=0.22, labelspacing=0.22)
    polish_ax(ax_b, log_clean=True)
    ax_b.set_xticks([2, 5, 10, 20, 50])
    ax_b.set_xticklabels(["2", "5", "10", "20", "50"])
    ax_b.xaxis.set_minor_locator(plt.NullLocator())

    # Shared geometry & colour scale for panels (c) and (d), origin shifted to dipole centre x_dip
    hv = np.asarray(ec.xz_h, dtype=float)
    vv = np.asarray(ec.xz_v, dtype=float)
    Umag = np.asarray(ec.xz_Umag, dtype=float)
    cm = np.asarray(ec.Xcm_fin_um, dtype=float)
    x_orig = cm[0] + x_dip
    h_rel = hv - x_orig
    v_rel = vv - cm[2]
    valid = Umag[np.isfinite(Umag)]
    vmax = float(np.percentile(valid, 99.0))
    cap_h = np.asarray(ec.xz_cap_h, dtype=float) - x_orig
    cap_v = np.asarray(ec.xz_cap_v, dtype=float) - cm[2]
    flg = np.asarray(ec.flag_um, dtype=float)

    xmin, xmax = -13.0, 11.0
    zmin, zmax = -7.0, 7.0

    def _annotate_dipole_axes(ax_flow, tag_text: str) -> None:
        # Three mutually distinct, high-contrast reference annotations over cividis + white streamlines:
        #   Eq    = vivid magenta-rose (#F45BA8), dashed line at X - x_dip = 0
        #   Ax    = bright mint-green  (#4ADE80), dash-dot line at Z = 0 (under capsule/flagellum/disc)
        #   x_dip = bright sky-blue    (#38BDF8), dark-haloed cross marker at (0, 0)
        eq_col = "#F45BA8"
        ax_col = "#4ADE80"
        cen_col = "#38BDF8"

        # Subtle dark backing halos keep lines crisp across both dark navy and bright yellow regions
        ax_flow.axhline(0.0, color="#0F172A", lw=1.75, ls="-", alpha=0.45, zorder=4.2)
        ax_flow.axhline(0.0, color=ax_col, lw=0.95, ls=(0, (5.0, 2.0, 1.2, 2.0)), alpha=0.96, zorder=4.3)
        ax_flow.axvline(0.0, color="#0F172A", lw=1.75, ls="-", alpha=0.45, zorder=5.7)
        ax_flow.axvline(0.0, color=eq_col, lw=0.95, ls=(0, (4.0, 2.2)), alpha=0.96, zorder=5.8)

        # Dipole centre marker with thin dark halo for maximum visibility on orange/yellow/grey
        ax_flow.plot(0.0, 0.0, marker="x", markersize=5.4, markeredgewidth=2.1,
                     color="#0F172A", alpha=0.72, zorder=6.4)
        ax_flow.plot(0.0, 0.0, marker="x", markersize=4.8, markeredgewidth=1.25,
                     color=cen_col, zorder=6.5)

        ax_flow.text(0.42, 6.30, "Eq", ha="left", va="top",
                     fontsize=5.9, color="#FF99CC", fontweight="bold", zorder=6.5,
                     bbox=dict(boxstyle="round,pad=0.14", facecolor="#0F172A", edgecolor=eq_col,
                               linewidth=0.45, alpha=0.82))
        ax_flow.text(xmax - 0.65, 0.55, "Ax", ha="right", va="bottom",
                     fontsize=5.9, color="#86EFAC", fontweight="bold", zorder=6.5,
                     bbox=dict(boxstyle="round,pad=0.14", facecolor="#0F172A", edgecolor=ax_col,
                               linewidth=0.45, alpha=0.82))
        ax_flow.text(0.42, -0.95, r"$x_{\mathrm{dip}}$", ha="left", va="top",
                     fontsize=5.9, color="#7DD3FC", zorder=6.5,
                     bbox=dict(boxstyle="round,pad=0.12", facecolor="#0F172A", edgecolor=cen_col,
                               linewidth=0.45, alpha=0.84))
        ax_flow.text(xmin + 0.70, 6.30, tag_text, ha="left", va="top",
                     fontsize=5.8, color="white", fontweight="bold", zorder=6.5,
                     bbox=dict(boxstyle="round,pad=0.18", facecolor="#0F172A", edgecolor="none", alpha=0.72))

    # (c) Reconstructed final-state BacEHD XZ mid-plane fluid speed & streamlines
    im = ax_c.pcolormesh(
        h_rel, v_rel, Umag, cmap="cividis", vmin=0.0, vmax=vmax,
        shading="auto", rasterized=True,
    )
    sx = np.asarray(ec.xz_sx, dtype=float) - x_orig
    sy = np.asarray(ec.xz_sy, dtype=float) - cm[2]
    ax_c.plot(sx, sy, color="white", lw=0.40, alpha=0.78, zorder=3)
    av = np.asarray(ec.xz_av, dtype=float)
    af = np.asarray(ec.xz_af, dtype=int) - 1
    if av.ndim == 2 and af.ndim == 2 and len(af) > 0:
        av_s = np.column_stack([av[:, 0] - x_orig, av[:, 1] - cm[2]])
        ax_c.add_collection(PolyCollection(av_s[af], facecolor="white", edgecolor="none", alpha=0.82, zorder=3.5))
    ax_c.fill(cap_h, cap_v, facecolor="#E5E7EB", edgecolor=BLACK, lw=0.65, zorder=5)
    ax_c.plot(flg[:, 0] - x_orig, flg[:, 2] - cm[2], color="#FF5A1F", lw=1.1, zorder=5.5)
    _annotate_dipole_axes(ax_c, "BacEHD")

    ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xlim(xmin, xmax)
    ax_c.set_ylim(zmin, zmax)
    ax_c.set_xticks([-10, -5, 0, 5, 10])
    ax_c.set_xlabel(r"$X - x_{\mathrm{dip}}$ (µm)")
    ax_c.set_ylabel(r"$Z$ (µm)")
    polish_ax(ax_c, x_margin=0.0, y_margin=0.0)

    # (d) Matched analytical pusher point-dipole XZ field (origin at dipole centre x_dip)
    xg = np.linspace(xmin, xmax, 280)
    zg = np.linspace(zmin, zmax, 170)
    Xg, Zg = np.meshgrid(xg, zg)
    dx = Xg
    dz = Zg
    r2 = dx * dx + dz * dz
    r = np.sqrt(r2)
    r_mask = 0.85  # clean singularity mask radius [um]
    safe_r = np.where(r >= r_mask, r, np.nan)
    fac = A_dip * (3.0 * dx * dx - r2) / (safe_r**5)
    Ux_dip = fac * dx
    Uz_dip = fac * dz
    Umag_dip = np.hypot(Ux_dip, Uz_dip)

    ax_d.pcolormesh(
        xg, zg, Umag_dip, cmap="cividis", vmin=0.0, vmax=vmax,
        shading="auto", rasterized=True,
    )

    # Exact continuous analytical streamlines (u_theta = 0 identically for a point dipole):
    # uniform 4.5-deg spacing (~2x denser than prior 9-deg layout) connecting the singularity
    # boundary r = r_mask directly to the plot frame edges.
    polar_pos = np.arange(4.5, 52.0, 4.5)
    polar_off = np.concatenate([-polar_pos[::-1], [0.0], polar_pos])
    eq_pos = np.arange(4.5, 34.0, 4.5)
    eq_off = np.concatenate([-eq_pos[::-1], eq_pos])
    ray_angles_deg = np.concatenate([polar_off, 180.0 + polar_off, 90.0 + eq_off, -90.0 + eq_off])

    arrow_verts = []
    ah_len = 0.30
    ah_hw = 0.135
    for idx_r, deg in enumerate(ray_angles_deg):
        th = np.deg2rad(deg)
        ux_d = np.cos(th)
        uz_d = np.sin(th)
        ts = []
        if ux_d > 1e-12:
            ts.append(xmax / ux_d)
        elif ux_d < -1e-12:
            ts.append(xmin / ux_d)
        if uz_d > 1e-12:
            ts.append(zmax / uz_d)
        elif uz_d < -1e-12:
            ts.append(zmin / uz_d)
        r_end = min(ts)
        if r_end <= r_mask + 0.05:
            continue

        x0, z0 = r_mask * ux_d, r_mask * uz_d
        x1, z1 = r_end * ux_d, r_end * uz_d
        ax_d.plot([x0, x1], [z0, z1], color="white", lw=0.36, alpha=0.84,
                  solid_capstyle="butt", zorder=3)

        # Outward polar flow (3 cos^2(th) - 1 > 0), inward equatorial flow (< 0);
        # stagger arrowheads slightly on adjacent rays to avoid crowding.
        sgn = 1.0 if (3.0 * ux_d * ux_d - 1.0) > 0.0 else -1.0
        span = r_end - r_mask
        shift = 0.06 if (idx_r % 2 == 0) else -0.06
        fracs = (0.42 + shift, 0.78 + 0.5 * shift) if span >= 8.5 else (0.58 + shift,)
        for fr in fracs:
            rm = r_mask + fr * span
            if rm - ah_len * 0.6 < r_mask or rm + ah_len * 0.6 > r_end:
                continue
            tip_x = (rm + sgn * 0.5 * ah_len) * ux_d
            tip_z = (rm + sgn * 0.5 * ah_len) * uz_d
            base_x = (rm - sgn * 0.5 * ah_len) * ux_d
            base_z = (rm - sgn * 0.5 * ah_len) * uz_d
            px, pz = -uz_d, ux_d
            arrow_verts.append([
                (tip_x, tip_z),
                (base_x + ah_hw * px, base_z + ah_hw * pz),
                (base_x - ah_hw * px, base_z - ah_hw * pz),
            ])
    if arrow_verts:
        ax_d.add_collection(PolyCollection(
            arrow_verts, facecolor="white", edgecolor="none", alpha=0.88, zorder=3.5,
        ))

    # Singularity mask disc only (no dotted cell footprint outline)
    th_m = np.linspace(0.0, 2.0 * np.pi, 96)
    ax_d.fill(r_mask * np.cos(th_m), r_mask * np.sin(th_m),
              facecolor="#E5E7EB", edgecolor=BLACK, lw=0.65, zorder=5)
    _annotate_dipole_axes(ax_d, rf"Point dipole ($A={A_dip:.1f}$ µm$^3$/s)")

    ax_d.set_aspect("equal", adjustable="box")
    ax_d.set_xlim(xmin, xmax)
    ax_d.set_ylim(zmin, zmax)
    ax_d.set_xticks([-10, -5, 0, 5, 10])
    ax_d.set_xlabel(r"$X - x_{\mathrm{dip}}$ (µm)")
    ax_d.set_ylabel("")
    ax_d.tick_params(labelleft=False)
    polish_ax(ax_d, x_margin=0.0, y_margin=0.0)

    cbar = fig.colorbar(im, cax=cax)
    cbar.set_ticks([0, 5, 10, 15, 20, 25, 30, 35])
    cbar.outline.set_linewidth(0.6)
    cbar.outline.set_edgecolor(CHARCOAL)
    cbar.ax.tick_params(
        axis="y", which="major",
        right=True, left=False, direction="out",
        length=2.5, width=0.55, color=CHARCOAL,
        labelsize=6.6, pad=2.0,
    )
    cbar.set_label(r"$|u|$ (µm/s)", fontsize=7.5, labelpad=3.0)

    # Row- and column-aligned bold panel labels (matching cpc_panel_labels "(a)" style)
    # positioned cleanly left of each panel's y-axis title / spine.
    lbl_kw = dict(fontsize=8.5, fontweight="bold", color=BLACK, ha="left", va="bottom")
    fig.text(1.5 / w_mm, 100.8 / h_mm, "(a)", **lbl_kw)
    fig.text(82.5 / w_mm, 100.8 / h_mm, "(b)", **lbl_kw)
    fig.text(1.5 / w_mm, 51.0 / h_mm, "(c)", **lbl_kw)
    fig.text(82.5 / w_mm, 51.0 / h_mm, "(d)", **lbl_kw)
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
    f_beat_hz: float = 57.75,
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

    s_tilt = abs(float(sweep.loc[sweep["tag"] == "OOP0", "spin_Hz"].iloc[0]))
    s_oop = abs(float(ctrl_flat["spin_Hz"]))
    s_both = abs(float(sweep.loc[sweep["tag"] == "OOP10", "spin_Hz"].iloc[0]))
    s_sum = s_tilt + s_oop
    s_err_pct = abs(s_sum - s_both) / s_both * 100.0
    ax.annotate(
        f"Linear superposition within {s_err_pct:.1f}%\n"
        rf"(${s_tilt:.3f} + {s_oop:.3f} = {s_sum:.3f}$ vs ${s_both:.3f}$ Hz)",
        xy=(0.10, s_both), xytext=(0.125, 0.42),
        fontsize=6.5, color=CHARCOAL, ha="left", va="center",
        arrowprops=dict(arrowstyle="->", color=CHARCOAL, lw=0.75, shrinkA=2, shrinkB=4),
    )
    ax.set_xlabel(r"Out-of-plane ratio $r_\perp$")
    ax.set_ylabel(r"Axial spin rate $|f_{\mathrm{spin}}|$ (Hz)")
    ax.set_xlim(-0.015, 0.275)
    ax.set_ylim(0.0, 2.08)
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
        color=col_proj, lw=0.95 * 2.0 / 3.0, ls="-", alpha=0.90, zorder=1, clip_on=False,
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
    ax2.plot(X_tr[:, 0], X_tr[:, 1], X_tr[:, 2], color=col_traj, lw=1.22 * 2.0 / 3.0, alpha=1.0, zorder=9, clip_on=False)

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
        Line2D([0], [0], color=col_traj, lw=1.22 * 2.0 / 3.0, label="3-D trajectory"),
        Line2D([0], [0], color=col_axis, lw=0.82, ls="-.", label="Helix axis"),
        Line2D([0], [0], color=col_proj, lw=0.95 * 2.0 / 3.0, ls="-", label=r"$XY$ projection"),
    ]
    ax2.legend(
        handles=leg_c,
        loc="upper right",
        bbox_transform=fig.transFigure,
        bbox_to_anchor=(0.921, 0.453),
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
    fig.text(0.560, 0.973, "(c)", fontsize=8.5, fontweight="bold", fontfamily="Arial", color=BLACK, ha="left", va="top")
    fig.text(0.025, 0.486, "(d)", fontsize=8.5, fontweight="bold", fontfamily="Arial", color=BLACK, ha="left", va="top")
    save_all(fig, "fig_app_chlamy")


def main() -> None:
    import sys

    targets = set(sys.argv[1:])
    dispatch = {
        "parallel_and_gpu": fig_parallel_and_gpu,
        "performance_combined": fig_performance_combined,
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
