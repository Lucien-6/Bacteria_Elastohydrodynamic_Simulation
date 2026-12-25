"""CPC external verification & performance benchmark figures (1:1 Elsevier CPC style).

Produces five publication-ready vector figures using the shared ``cpc_style``:
  1. fig_helix_propulsion       (W170, Main Fig. 4)
  2. fig_elastica_uniform_flow  (W170, Main Fig. 5)
  3. fig_whirling_instability   (W170, Main Fig. 6)
  4. fig_performance_benchmark  (W140, Main Fig. 9)
  5. fig_cantilever_relaxation  (W140, SI Fig. S4)

All plots read directly from verified CSV outputs under ``output/cpc_checks``.

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-15
Updated: 2026-12-04 — symbols of the paper: helix radius R_h, pitch Lambda,
                     torques Gamma (Figs. 4 and 6).
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.lines import Line2D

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
    PURPLE,
    REF,
    SKY,
    VERMILION,
    W140,
    W170,
    add_panel_labels,
    apply_cpc_style,
    marker_style,
    polish_ax,
    save_cpc_figure,
)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "output" / "cpc_checks"
FIG_OUT = DATA / "figures"
MS_FIG = ROOT / "manuscript" / "figures"


def production_pitch(table: pd.DataFrame) -> pd.DataFrame:
    return table[
        (table["is_production"] == 1)
        & (table["with_body"] == 0)
        & np.isclose(table["beta"], np.sqrt(2))
        & np.isclose(table["L_over_R"], 20)
    ].sort_values("lambda_over_R")


def production_all(table: pd.DataFrame) -> pd.DataFrame:
    return table[
        (table["is_production"] == 1)
        & (table["with_body"] == 0)
        & np.isclose(table["beta"], np.sqrt(2))
    ].sort_values(["L_over_R", "lambda_over_R"])


def fig_helix(table: pd.DataFrame) -> plt.Figure:
    """Main Fig. 4 — Rigid-helix propulsive matrix vs Johnson SBT & RFT (170 mm)."""
    pitch = production_pitch(table)
    x = pitch["lambda_over_R"].to_numpy()
    series = (
        ("F", r"$|F|\,/\,(\mu\omega R_{\mathrm{h}}^{2})$"),
        ("T", r"$\Gamma\,/\,(\mu\omega R_{\mathrm{h}}^{3})$"),
        ("D", r"$D\,/\,(\mu U R_{\mathrm{h}})$"),
    )
    apply_cpc_style()
    fig = plt.figure(figsize=(W170, 102 * MM), layout="constrained")
    grid = fig.add_gridspec(2, 3, height_ratios=(1.12, 1.0))
    axes = [fig.add_subplot(grid[0, i]) for i in range(3)]
    ax_err = fig.add_subplot(grid[1, 0:2])
    ax_beta = fig.add_subplot(grid[1, 2])

    for ax, (key, ylabel) in zip(axes, series):
        y_sbt = np.abs(pitch[f"{key}_johnson"])
        y_rft = np.abs(pitch[f"{key}_rft"])
        y_rss = np.abs(pitch[f"{key}_rss"])
        ax.plot(
            x, y_rft, color=VERMILION, lw=0.95, ls=":", zorder=2,
            **marker_style(VERMILION, "^", size=4.0),
        )
        ax.plot(
            x, y_sbt, color=ORANGE, lw=1.05, ls="--", zorder=3,
            **marker_style(ORANGE, "s", size=4.6, hollow=True),
        )
        ax.plot(
            x, y_rss, color=BLUE, lw=1.15, zorder=4,
            **marker_style(BLUE, "o", size=4.0),
        )
        ax.set_xlabel(r"Pitch $\Lambda/R_{\mathrm{h}}$")
        ax.set_ylabel(ylabel)
        ax.set_xticks(x)
        ax.set_xticklabels([f"{val:g}" for val in x])
        polish_ax(ax)

    cases = production_all(table)
    xpos = np.arange(len(cases))
    err_handles = []
    ax_err.axhspan(-0.05, 0.05, color=BAND, alpha=0.85, zorder=0)
    ax_err.axhline(0.0, color=REF, lw=0.65, zorder=1)
    ax_err.axhline(0.05, color=GREY, lw=0.55, ls="--", zorder=1)
    ax_err.axhline(-0.05, color=GREY, lw=0.55, ls="--", zorder=1)
    for key, mk, ls, col, label in (
        ("F", "o", "-", BLUE, "Thrust"),
        ("T", "s", "--", NAVY, "Torque"),
        ("D", "^", ":", GREEN, "Drag"),
    ):
        rel = (cases[f"{key}_rss"] - cases[f"{key}_johnson"]) / np.abs(cases[f"{key}_johnson"])
        ax_err.plot(
            xpos, rel, color=col, lw=1.0, ls=ls, zorder=3,
            **marker_style(col, mk, size=4.2),
        )
        err_handles.append(
            Line2D([0], [0], color=col, lw=1.0, ls=ls, label=label, **marker_style(col, mk, size=4.2))
        )
    ax_err.set_xticks(xpos)
    ax_err.set_xticklabels([
        f"{lam:g}\n{length:g}"
        for lam, length in zip(cases["lambda_over_R"], cases["L_over_R"])
    ])
    ax_err.set_xlabel(r"$\Lambda/R_{\mathrm{h}}$ ($L/R_{\mathrm{h}}$ below each tick)")
    ax_err.set_ylabel(r"$(c_{\mathrm{RSS}}-c_{\mathrm{SBT}})\,/\,|c_{\mathrm{SBT}}|$")
    ax_err.set_ylim(-0.062, 0.088)
    ax_err.legend(
        handles=err_handles, loc="upper center", ncol=3,
        handlelength=1.7, columnspacing=1.1,
    )
    polish_ax(ax_err)

    mid_rows = table[(table["name"] == "pitch_mid") & (table["with_body"] == 0)]
    n_prod = int(mid_rows.loc[mid_rows["is_production"] == 1, "segs_per_turn"].iloc[0])
    beta_rows = mid_rows[mid_rows["segs_per_turn"] == n_prod].sort_values("beta")
    ax_beta.axhline(abs(float(beta_rows["T_johnson"].iloc[0])), color=ORANGE, lw=1.05, ls="--", zorder=1)
    ax_beta.plot(
        beta_rows["beta"], np.abs(beta_rows["T_rss"]),
        color=BLUE, lw=1.15, zorder=3,
        **marker_style(BLUE, "o", size=4.3),
    )
    beta_labels = []
    for val in beta_rows["beta"].to_numpy():
        if np.isclose(val, 1.0):
            beta_labels.append("1")
        elif np.isclose(val, 1.2):
            beta_labels.append("1.2")
        elif np.isclose(val, np.sqrt(2)):
            beta_labels.append(r"$\sqrt{2}$")
        elif np.isclose(val, 1.5):
            beta_labels.append("1.5")
        elif np.isclose(val, np.sqrt(np.e)):
            beta_labels.append(r"$\sqrt{e}$")
        else:
            beta_labels.append(f"{val:g}")
    ax_beta.set_xlabel(r"Radius factor $\beta$")
    ax_beta.set_ylabel(r"$\Gamma\,/\,(\mu\omega R_{\mathrm{h}}^{3})$")
    ax_beta.set_xticks(beta_rows["beta"].to_numpy())
    ax_beta.set_xticklabels(beta_labels)
    polish_ax(ax_beta)

    handles = [
        Line2D([0], [0], color=BLUE, lw=1.15, label="BacEHD RSS", **marker_style(BLUE, "o", size=4.0)),
        Line2D([0], [0], color=ORANGE, lw=1.05, ls="--", label="Johnson SBT", **marker_style(ORANGE, "s", size=4.6, hollow=True)),
        Line2D([0], [0], color=VERMILION, lw=0.95, ls=":", label="Gray–Hancock RFT", **marker_style(VERMILION, "^", size=4.0)),
    ]
    axes[2].legend(
        handles=handles, loc="upper right", fontsize=6.4,
        handlelength=1.8, borderaxespad=0.35,
    )
    add_panel_labels(fig, axes=axes + [ax_err, ax_beta], dx_pt=-12.0, dy_pt=3.0)
    return fig


def fig_cantilever(table: pd.DataFrame) -> plt.Figure:
    """SI Fig. S4 — Linear clamped cantilever relaxation (140 mm)."""
    apply_cpc_style()
    fig, axes = plt.subplots(1, 2, figsize=(W140, 62 * MM), layout="constrained")
    table = table.sort_values(["length_um", "seg_per_um"]).reset_index(drop=True)
    base = table[table["seg_per_um"] == 10].sort_values("length_um")

    for col_name, color, mk, ls, hollow, label in (
        ("tau_ref_s", ORANGE, "s", "--", True, "Cantilever formula"),
        ("tau_fixed_s", BLUE, "o", "-", False, "Body fixed"),
        ("tau_free_s", VERMILION, "^", "-.", False, "Body free"),
    ):
        axes[0].plot(
            base["length_um"], base[col_name],
            color=color, lw=1.1, ls=ls, label=label,
            **marker_style(color, mk, size=4.4, hollow=hollow),
        )
    axes[0].set_yscale("log")
    axes[0].set_xlabel(r"Filament length $L$ (µm)")
    axes[0].set_ylabel(r"Relaxation time $\tau$ (s)")
    axes[0].set_xticks(base["length_um"].to_numpy())
    axes[0].legend(loc="upper left")
    polish_ax(axes[0], log_clean=True)

    labels = [
        f"{length:g}\n({int(seg)})"
        for length, seg in zip(table["length_um"], table["seg_per_um"])
    ]
    xpos = np.arange(len(table))
    axes[1].axhspan(0.90, 1.10, color=BAND, alpha=0.9, zorder=0)
    axes[1].axhline(1.0, color=GREY, lw=0.7, ls="--", zorder=1)
    axes[1].plot(xpos, table["ratio"], color=BLUE, lw=0, zorder=3, **marker_style(BLUE, "o", size=4.8))
    axes[1].set_xticks(xpos)
    axes[1].set_xticklabels(labels, fontsize=6.6)
    axes[1].set_xlabel("Length (µm) and density (seg/µm)")
    axes[1].set_ylabel(r"$\tau_{\mathrm{fixed}}\,/\,\tau_{\mathrm{ref}}$")
    axes[1].set_ylim(0.84, 1.16)
    polish_ax(axes[1])

    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def fig_performance(ops: pd.DataFrame, e2e: pd.DataFrame) -> plt.Figure:
    """Main Fig. 9 — Operator & end-to-end integration speedups (140 mm)."""
    apply_cpc_style()
    fig, axes = plt.subplots(
        1, 2, figsize=(W140, 62 * MM), layout="constrained",
        gridspec_kw={"width_ratios": (1.25, 1.0)},
    )

    ax0 = axes[0]
    xpos = np.arange(len(ops))
    w = 0.36
    short_labels = [
        f"M={int(r.M_pili)}\nN={int(r.N_body_actual)}" for _, r in ops.iterrows()
    ]
    b1 = ax0.bar(
        xpos - w / 2, ops["rhs_speedup"], width=w,
        color=BLUE, edgecolor=CHARCOAL, linewidth=0.4, label="RHS (Block Schur)",
    )
    b2 = ax0.bar(
        xpos + w / 2, ops["jac_speedup"], width=w,
        color=ORANGE, edgecolor=CHARCOAL, linewidth=0.4, label="Jacobian (3-colour)",
    )
    ax0.axhline(1.0, color=GREY, lw=0.6, ls="--", zorder=0)
    ax0.set_yscale("log")
    ax0.set_xticks(xpos)
    ax0.set_xticklabels(short_labels, fontsize=6.5)
    ax0.set_ylabel("Speedup vs legacy dense + FD")
    ax0.set_ylim(0.8, max(float(ops["jac_speedup"].max()) * 2.8, 120.0))
    ax0.legend(loc="upper left", handlelength=1.2)
    for bar_i, bar in enumerate(list(b1) + list(b2)):
        h = bar.get_height()
        dx_pt = -1.8 if bar_i < len(b1) else 1.8
        ax0.annotate(
            f"{h:.0f}x" if h >= 10 else f"{h:.1f}x",
            xy=(bar.get_x() + bar.get_width() / 2, h),
            xytext=(dx_pt, 2.5),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6.2,
            color=CHARCOAL,
        )
    polish_ax(ax0, log_clean=True)

    ax1 = axes[1]
    xe = np.arange(len(e2e))
    w_e = 0.33
    off_e = 0.19
    e_labels = ["Det. settling\n(1 pilus, 0.5 s)", "Brownian\n(1 pilus, 0.2 s)"]
    if len(e2e) != 2:
        e_labels = [str(x) for x in e2e["case_id"]]
    ax1.bar(
        xe - off_e, e2e["wall_legacy_s"], width=w_e,
        color=REF, edgecolor=CHARCOAL, linewidth=0.4, label="Legacy (dense + FD)",
    )
    ax1.bar(
        xe + off_e, e2e["wall_v10_s"], width=w_e,
        color=BLUE, edgecolor=CHARCOAL, linewidth=0.4, label="BacEHD v10.3.2",
    )
    ax1.set_xticks(xe)
    ax1.set_xticklabels(e_labels, fontsize=6.6)
    ax1.set_xlim(-0.52, len(e2e) - 0.38)
    ax1.set_ylabel("Wall-clock time (s)")
    ax1.set_ylim(0, float(e2e["wall_legacy_s"].max()) * 1.28)
    ax1.legend(loc="upper left", handlelength=1.2)
    for idx, (_, row) in enumerate(e2e.iterrows()):
        ax1.annotate(
            f"{row.speedup:.1f}x\ndiff {row.end_pos_rel_diff:.1e}",
            xy=(idx + off_e, row.wall_v10_s),
            xytext=(3, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=6.2,
            color=CHARCOAL,
        )
    polish_ax(ax1)

    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def fig_elastica_uniform_flow(
    sweep: pd.DataFrame,
    conv: pd.DataFrame,
    shapes: pd.DataFrame,
) -> plt.Figure:
    """Main Fig. 5 — Nonlinear large-deflection elastica in uniform Stokes flow (170 mm)."""
    apply_cpc_style()
    fig, axes = plt.subplots(
        1, 3, figsize=(W170, 62 * MM), layout="constrained",
        gridspec_kw={"width_ratios": (1.06, 1.0, 1.0)},
    )

    # (a) Steady deformed profiles across compliance eta = 0.5 .. 300
    ax0 = axes[0]
    eta_vals = [0.5, 5.0, 20.0, 100.0, 300.0]
    shades = ["#8CB8D6", "#4D94C4", BLUE, "#005282", NAVY]
    for eta_v, col in zip(eta_vals, shades):
        sub = shapes[
            (shapes["config"] == "micro_anchor")
            & np.isclose(shapes["eta_cyl"], eta_v)
        ].sort_values("s")
        if sub.empty:
            continue
        ax0.plot(sub["x_rss"], sub["y_rss"], color=col, lw=1.25, zorder=3)
        ax0.plot(sub["x_bvp"], sub["y_bvp"], color=ORANGE, lw=0.85, ls="--", zorder=4)

    for eta_c in (50.0, 200.0):
        sub_c = shapes[
            (shapes["config"] == "capsule_body")
            & np.isclose(shapes["eta_cyl"], eta_c)
        ].sort_values("s")
        if not sub_c.empty:
            ax0.plot(sub_c["x_rss"], sub_c["y_rss"], color=VERMILION, lw=0.95, ls=":", zorder=5)

    tip_ann = {
        0.5: (0.07, 1.01, "left"),
        5.0: (0.50, 0.84, "left"),
        20.0: (0.81, 0.53, "left"),
        100.0: (0.94, 0.215, "center"),
        300.0: (0.93, 0.01, "center"),
    }
    for eta_v, (tx, ty, ha) in tip_ann.items():
        ax0.text(tx, ty, rf"$\eta={eta_v:g}$", fontsize=6.4, ha=ha, va="bottom", color=CHARCOAL)
    ax0.text(0.88, 0.308, r"$\eta=50$", fontsize=5.8, ha="left", va="bottom", color=VERMILION)
    ax0.text(0.64, 0.134, r"$\eta=200$", fontsize=5.5, ha="center", va="bottom", color=VERMILION)

    ax0.annotate(
        "", xy=(0.44, 0.96), xytext=(0.20, 0.96),
        arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.9, mutation_scale=7),
    )
    ax0.text(0.32, 0.99, r"$\mathbf{u}_\infty$", fontsize=7.0, ha="center", va="bottom", color=GREY)
    ax0.plot(0.0, 0.0, **marker_style(BLACK, "o", size=4.6), zorder=6)
    ax0.set_aspect("equal", adjustable="box")
    ax0.set_xlim(-0.07, 1.15)
    ax0.set_ylim(-0.06, 1.16)
    ax0.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax0.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax0.set_xlabel(r"$x / L$")
    ax0.set_ylabel(r"$y / L$")
    leg0 = [
        Line2D([0], [0], color=BLUE, lw=1.25, label="BacEHD RSS"),
        Line2D([0], [0], color=ORANGE, lw=0.90, ls="--", label="Local SBT (BVP)"),
        Line2D([0], [0], color=VERMILION, lw=1.00, ls=":", label="Capsule body"),
    ]
    ax0.legend(handles=leg0, loc="upper right", fontsize=6.2, handlelength=1.45, borderaxespad=0.25)
    polish_ax(ax0, x_margin=0.0, y_margin=0.0)

    # (b) Boundary-layer scaling vs compliance eta
    ax1 = axes[1]
    eta = sweep["eta_cyl"].to_numpy()
    ax1.loglog(eta, sweep["bvp_y_tip"], color=BLUE, lw=0.8, ls="--", alpha=0.8)
    ax1.loglog(
        eta, sweep["y_tip"], color=BLUE, lw=1.1, label=r"$y_{\mathrm{tip}}/L$",
        **marker_style(BLUE, "o", size=4.0),
    )
    ax1.loglog(eta, sweep["bvp_one_minus_x_tip"], color=GREEN, lw=0.8, ls="--", alpha=0.8)
    ax1.loglog(
        eta, sweep["one_minus_x_tip"], color=GREEN, lw=1.1, label=r"$1-x_{\mathrm{tip}}/L$",
        **marker_style(GREEN, "^", size=4.2),
    )
    ax1.loglog(eta, sweep["bvp_kappa0_L"], color=VERMILION, lw=0.8, ls="--", alpha=0.8)
    ax1.loglog(
        eta, sweep["kappa0_L"], color=VERMILION, lw=1.1, label=r"$\kappa(0)L$",
        **marker_style(VERMILION, "s", size=3.8),
    )

    eta_hi = np.geomspace(42.0, 350.0, 40)
    ax1.loglog(eta_hi, 2.0 * eta_hi ** (-0.5), color=CHARCOAL, lw=0.85, ls=":")
    ax1.loglog(eta_hi, np.sqrt(2.0) * eta_hi ** 0.5, color=CHARCOAL, lw=0.85, ls=":")
    ax1.text(100, 0.30, r"$\propto \eta^{-1/2}$", fontsize=6.5, color=CHARCOAL, ha="left")
    ax1.text(36, 20.5, r"$\propto \eta^{+1/2}$", fontsize=6.5, color=CHARCOAL, ha="left")
    ax1.set_xlabel(r"Compliance $\eta$")
    ax1.set_ylabel("Geometric response")
    ax1.set_xlim(0.14, 480.0)
    ax1.set_ylim(0.032, 48.0)
    ax1.legend(loc="upper left", fontsize=6.4, handlelength=1.4)
    polish_ax(ax1, log_clean=True)

    # (c) Spatial convergence at strongly nonlinear eta = 20
    ax2 = axes[2]
    ds = conv["ds"].to_numpy()
    err_tip = conv["err_tip_L"].to_numpy()
    err_k0 = conv["rel_err_kappa0"].to_numpy()
    p_tip = float(np.polyfit(np.log(ds), np.log(err_tip), 1)[0])
    p_k0 = float(np.polyfit(np.log(ds), np.log(err_k0), 1)[0])

    ax2.loglog(
        ds, err_tip, color=BLUE, lw=1.15,
        label=rf"Tip $\|\Delta\mathbf{{x}}\|/L$ ($p={p_tip:.2f}$)",
        **marker_style(BLUE, "o", size=4.4),
    )
    ax2.loglog(
        ds, err_k0, color=VERMILION, lw=1.15,
        label=rf"Root $\kappa(0)$ ($p={p_k0:.2f}$)",
        **marker_style(VERMILION, "s", size=4.2),
    )

    ds_ref = np.array([0.012, 0.10])
    ax2.loglog(ds_ref, 0.28 * ds_ref, color=GREY, lw=0.85, ls="--", label=r"$O(\Delta s)$ ref.")
    ax2.set_xlabel(r"Segment length $\Delta s = 1/N$")
    ax2.set_ylabel(r"Relative error vs $N=160$")
    ax2.set_xlim(0.009, 0.14)
    ax2.set_ylim(1.8e-3, 3.2e-1)
    ax2.legend(loc="lower right", fontsize=6.3, handlelength=1.4)
    polish_ax(ax2, log_clean=True)

    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def fig_whirling_instability(
    gr: pd.DataFrame,
    trace: pd.DataFrame,
    shapes: pd.DataFrame,
    summ: pd.DataFrame,
) -> plt.Figure:
    """Main Fig. 6 — 3-D twirling-to-whirling buckling & overwhirling (170 mm)."""
    apply_cpc_style()
    fig = plt.figure(figsize=(W170, 72 * MM), layout="constrained")
    gs = fig.add_gridspec(1, 3, width_ratios=(1.0, 1.12, 1.44), wspace=0.11)
    ax0 = fig.add_subplot(gs[0, 0])
    ax1 = fig.add_subplot(gs[0, 1])
    ax2 = fig.add_subplot(gs[0, 2], projection="3d")

    tau_c_full = float(summ["tau_c_full"].iloc[0])
    tau_c_nort = float(summ["tau_c_noRT"].iloc[0])
    shift_pct = float(summ["rot_trans_shift_pct"].iloc[0])

    # (a) Linear growth rate vs dimensionless torque & rot-trans ablation
    g_full = gr[gr["model"] == "full_reciprocal"].sort_values("tau_bar")
    g_nort = gr[gr["model"] == "no_rot_trans"].sort_values("tau_bar")
    ax0.axhspan(0.0, 1.55, color=BAND, alpha=0.55, zorder=0)
    ax0.axhline(0.0, color=GREY, lw=0.65, zorder=1)
    ax0.axvline(1.0, color=GREY, lw=0.65, ls=":", zorder=1)
    ax0.plot(
        g_nort["tau_bar"], g_nort["growth_rate_per_Tchi"],
        color=ORANGE, lw=1.05, ls="--",
        label=rf"No rot-trans ($\bar{{\Gamma}}_c={tau_c_nort:.3f}$)",
        **marker_style(ORANGE, "s", size=4.2),
    )
    ax0.plot(
        g_full["tau_bar"], g_full["growth_rate_per_Tchi"],
        color=BLUE, lw=1.15,
        label=rf"Full BacEHD ($\bar{{\Gamma}}_c={tau_c_full:.3f}$)",
        **marker_style(BLUE, "o", size=4.4),
    )
    ax0.plot(
        [tau_c_full, tau_c_nort], [0.0, 0.0], lw=0, zorder=5,
        **marker_style(BLACK, "D", size=4.6),
    )
    ax0.annotate(
        "", xy=(tau_c_full + 0.018, 0.16), xytext=(tau_c_nort - 0.004, 0.16),
        arrowprops=dict(arrowstyle="-|>", color=VERMILION, lw=1.05, mutation_scale=7.5),
    )
    ax0.text(
        0.978, 0.24, rf"$-{shift_pct:.1f}\%$",
        fontsize=6.4, color=VERMILION, ha="center", va="bottom", fontweight="bold",
        bbox=dict(facecolor="#F4F6F9", edgecolor="none", alpha=0.88, pad=0.5),
    )
    ax0.set_xlabel(r"Dimensionless torque $\bar{\Gamma} = \Gamma_0 L / (8.9\,EI)$")
    ax0.set_ylabel(r"Growth rate $\sigma_g T_\chi$")
    ax0.set_xlim(0.62, 1.16)
    ax0.set_ylim(-1.82, 1.46)
    ax0.legend(loc="lower right", fontsize=6.1, handlelength=1.4, borderaxespad=0.3)
    polish_ax(ax0)

    # (b) Supercritical overwhirling & subcritical hysteresis
    tr_ov = trace[trace["branch"] == "supercritical_1p05"].sort_values("t_bar")
    tr_s1 = trace[trace["branch"] == "sub_from_straight"].sort_values("t_bar")
    tr_s2 = trace[trace["branch"] == "sub_from_overwhirling"].sort_values("t_bar")
    tau_sub = float(summ["tau_sub"].iloc[0])

    ax1.axhline(0.0, color="#D5DBE2", lw=0.55, ls="-", zorder=0)
    ax1.plot(tr_ov["t_bar"], tr_ov["y_tip"], color=BLUE, lw=1.2,
             label=r"$y_{\mathrm{tip}}/L$ ($\bar{\Gamma}=1.05$)")
    ax1.plot(tr_ov["t_bar"], tr_ov["R_tip"], color=BLUE, lw=1.0, ls="--",
             label=r"$R_{\mathrm{tip}}/L$ ($\bar{\Gamma}=1.05$)")
    ax1.plot(tr_s2["t_bar"], tr_s2["y_tip"], color=VERMILION, lw=1.1,
             label=rf"$y_{{\mathrm{{tip}}}}/L$ ($\bar{{\Gamma}}={tau_sub:.2f}$, hyst.)")
    ax1.plot(tr_s1["t_bar"], tr_s1["R_tip"], color=GREEN, lw=1.25, ls="-.", zorder=4,
             label=rf"$R_{{\mathrm{{tip}}}}/L$ ($\bar{{\Gamma}}={tau_sub:.2f}$, str.)")
    ax1.set_xlabel(r"Dimensionless time $\bar{t} = t / T_\chi$")
    ax1.set_ylabel(r"Tip position ($y_{\mathrm{tip}}/L,\; R_{\mathrm{tip}}/L$)")
    ax1.set_xlim(0.0, float(tr_ov["t_bar"].max()))
    ax1.set_ylim(-0.62, 1.58)
    ax1.legend(
        loc="upper center", ncol=2, fontsize=5.35,
        handlelength=0.88, columnspacing=0.32, handletextpad=0.22,
        borderaxespad=0.35,
    )
    polish_ax(ax1)

    # (c) Clean MATLAB-style 3-D evolution snapshots (uniform line width, vertical legend)
    t_vals = sorted(shapes["t_bar"].unique())
    t_min, t_max = float(t_vals[0]), float(t_vals[-1])
    norm = Normalize(vmin=t_min, vmax=t_max)
    base_cm = plt.get_cmap("viridis_r")
    cmap = LinearSegmentedColormap.from_list("viridis_r_clean", base_cm(np.linspace(0.12, 0.98, 256)))

    leg_handles = []
    for tv in t_vals:
        sub = shapes[np.isclose(shapes["t_bar"], tv)].sort_values("s")
        col = cmap(norm(tv))
        ax2.plot(
            sub["x"], sub["z"], sub["y"],
            color=col, lw=1.20, alpha=0.95, zorder=4,
        )
        leg_handles.append(Line2D([0], [0], color=col, lw=1.20, label=rf"$\bar{{t}}={tv:.1f}$"))

    # Smooth single-loop steady circular crankshaft tip orbit (240 points)
    ov_ss = tr_ov[tr_ov["t_bar"] >= 3.0]
    r_orb = float(ov_ss["R_tip"].mean())
    y_orb = float(ov_ss["y_tip"].mean())
    th_orb = np.linspace(0.0, 2.0 * np.pi, 240)
    ax2.plot(
        r_orb * np.cos(th_orb), r_orb * np.sin(th_orb), np.full_like(th_orb, y_orb),
        color=VERMILION, lw=0.80, ls=(0, (3.2, 1.8)), zorder=6,
    )
    leg_handles.append(Line2D([0], [0], color=VERMILION, lw=0.80, ls=(0, (3.2, 1.8)), label="Tip orbit"))

    # Fixed root anchor marker at origin
    ax2.scatter([0.0], [0.0], [0.0], color=BLACK, edgecolor="white", lw=0.45, s=20, depthshade=False, zorder=10)

    ax2.set_xlabel(r"$x/L$", labelpad=-9.2, fontsize=6.8)
    ax2.set_ylabel(r"$z/L$", labelpad=-9.2, fontsize=6.8)
    ax2.set_zlabel(r"$y/L$", labelpad=-8.0, fontsize=6.8)
    ax2.set_xticks([-0.4, 0.0, 0.4])
    ax2.set_yticks([-0.4, 0.0, 0.4])
    ax2.set_zticks([-0.4, 0.0, 0.4, 0.8])
    ax2.tick_params(axis="x", labelsize=6.0, pad=-4.8)
    ax2.tick_params(axis="y", labelsize=6.0, pad=-4.8)
    ax2.tick_params(axis="z", labelsize=6.0, pad=-3.0)
    ax2.set_xlim(-0.54, 0.54)
    ax2.set_ylim(-0.54, 0.54)
    ax2.set_zlim(-0.52, 1.04)
    ax2.set_box_aspect((1.0, 1.0, 1.32), zoom=1.14)
    ax2.view_init(elev=18, azim=38)
    ax2.grid(True)
    for axis_3d in (ax2.xaxis, ax2.yaxis, ax2.zaxis):
        axis_3d._axinfo["grid"]["color"] = (0.85, 0.85, 0.85, 0.85)
        axis_3d._axinfo["grid"]["linewidth"] = 0.45
        axis_3d._axinfo["tick"]["outward_factor"] = 0.0
        axis_3d._axinfo["tick"]["inward_factor"] = 0.14
    for pane in (ax2.xaxis.pane, ax2.yaxis.pane, ax2.zaxis.pane):
        pane.set_facecolor((1.0, 1.0, 1.0, 0.0))
        pane.set_edgecolor("#B8B8B8")
        pane.set_linewidth(0.55)

    ax2.legend(
        handles=leg_handles,
        loc="center left",
        bbox_to_anchor=(0.94, 0.52),
        ncol=1,
        fontsize=5.9,
        handlelength=1.25,
        handletextpad=0.35,
        labelspacing=0.28,
        borderaxespad=0.1,
    )

    add_panel_labels(fig, axes=[ax0, ax1, ax2], dx_pt=-10.0, dy_pt=3.0)
    return fig


def fig_helix_and_elastica(
    helix_tbl: pd.DataFrame,
    el_sweep: pd.DataFrame,
    el_conv: pd.DataFrame,
    el_shapes: pd.DataFrame,
) -> plt.Figure:
    """New Main Fig. 3 — Combined rigid-helix propulsion & nonlinear elastica (170 mm)."""
    apply_cpc_style()
    fig, ax_grid = plt.subplots(
        2, 2, figsize=(W170, 118 * MM), layout="constrained",
    )
    ax_a, ax_b = ax_grid[0, 0], ax_grid[0, 1]
    ax_c, ax_d = ax_grid[1, 0], ax_grid[1, 1]

    # (a) Rigid-helix thrust vs pitch & relative error inset across all 6 geometries
    pitch = production_pitch(helix_tbl)
    x = pitch["lambda_over_R"].to_numpy()
    ax_a.plot(
        x, np.abs(pitch["F_rft"]), color=VERMILION, lw=0.95, ls=":", zorder=2,
        label="Gray–Hancock RFT", **marker_style(VERMILION, "^", size=4.0),
    )
    ax_a.plot(
        x, np.abs(pitch["F_johnson"]), color=ORANGE, lw=1.05, ls="--", zorder=3,
        label="Johnson SBT", **marker_style(ORANGE, "s", size=4.6, hollow=True),
    )
    ax_a.plot(
        x, np.abs(pitch["F_rss"]), color=BLUE, lw=1.15, zorder=4,
        label="BacEHD RSS", **marker_style(BLUE, "o", size=4.0),
    )
    ax_a.annotate(
        "+117% RFT", xy=(3.0, float(np.abs(pitch["F_rft"]).iloc[0])),
        xytext=(3.55, 16.5), fontsize=6.0, color=VERMILION, va="center",
        arrowprops=dict(arrowstyle="-|>", color=VERMILION, lw=0.7, mutation_scale=6),
    )
    ax_a.set_xlabel(r"Pitch $\Lambda/R_{\mathrm{h}}$")
    ax_a.set_ylabel(r"Thrust $|F|\,/\,(\mu\omega R_{\mathrm{h}}^{2})$")
    ax_a.set_xticks(x)
    ax_a.set_xticklabels([f"{val:g}" for val in x])
    ax_a.set_xlim(2.4, 12.6)
    ax_a.set_ylim(3.8, 19.2)
    ax_a.legend(loc="lower left", fontsize=6.0, handlelength=1.4, borderaxespad=0.25)
    polish_ax(ax_a, x_margin=0.0, y_margin=0.0)

    # Inset: relative deviation (c_RSS - c_SBT) / |c_SBT| across all 6 geometries
    ax_ins_a = ax_a.inset_axes([0.48, 0.56, 0.49, 0.40])
    cases = production_all(helix_tbl)
    xpos = np.arange(len(cases))
    ax_ins_a.axhspan(-0.05, 0.05, color=BAND, alpha=0.85, zorder=0)
    ax_ins_a.axhline(0.0, color=REF, lw=0.55, zorder=1)
    ax_ins_a.axhline(0.05, color=GREY, lw=0.45, ls="--", zorder=1)
    ax_ins_a.axhline(-0.05, color=GREY, lw=0.45, ls="--", zorder=1)
    ins_handles = []
    for key, mk, ls, col, lbl in (
        ("F", "o", "-", BLUE, "F"),
        ("T", "s", "--", NAVY, r"$\Gamma$"),
        ("D", "^", ":", GREEN, "D"),
    ):
        rel = (cases[f"{key}_rss"] - cases[f"{key}_johnson"]) / np.abs(cases[f"{key}_johnson"])
        ax_ins_a.plot(
            xpos, rel, color=col, lw=0.85, ls=ls, zorder=3,
            **marker_style(col, mk, size=3.0),
        )
        ins_handles.append(
            Line2D([0], [0], color=col, lw=0.85, ls=ls, label=lbl, **marker_style(col, mk, size=2.8))
        )
    ax_ins_a.set_xticks(xpos)
    ax_ins_a.set_xticklabels(
        [
            f"{lam:g}*" if np.isclose(length, 40) else f"{lam:g}"
            for lam, length in zip(cases["lambda_over_R"], cases["L_over_R"])
        ],
        fontsize=5.5,
    )
    ax_ins_a.tick_params(axis="y", labelsize=5.5)
    ax_ins_a.set_yticks([-0.05, 0.0, 0.05])
    ax_ins_a.set_ylim(-0.062, 0.088)
    ax_ins_a.set_ylabel(r"$\Delta c/|c_{\mathrm{SBT}}|$", fontsize=5.8, labelpad=1.0)
    ax_ins_a.legend(
        handles=ins_handles, loc="upper center", ncol=3, fontsize=5.4,
        handlelength=1.0, columnspacing=0.6, handletextpad=0.25, borderaxespad=0.15,
    )
    polish_ax(ax_ins_a, x_margin=0.06, y_margin=0.0)

    # (b) Helix torque sensitivity to hydrodynamic radius factor beta
    mid_rows = helix_tbl[(helix_tbl["name"] == "pitch_mid") & (helix_tbl["with_body"] == 0)]
    n_prod = int(mid_rows.loc[mid_rows["is_production"] == 1, "segs_per_turn"].iloc[0])
    beta_rows = mid_rows[mid_rows["segs_per_turn"] == n_prod].sort_values("beta")
    t_sbt_mid = abs(float(beta_rows["T_johnson"].iloc[0]))
    ax_b.axhline(
        t_sbt_mid, color=ORANGE, lw=1.05, ls="--", zorder=2, label="Johnson SBT",
    )
    ax_b.plot(
        beta_rows["beta"], np.abs(beta_rows["T_rss"]),
        color=BLUE, lw=1.15, zorder=3, label="BacEHD RSS",
        **marker_style(BLUE, "o", size=4.4),
    )
    t_sqrt2 = float(
        np.abs(beta_rows.loc[np.isclose(beta_rows["beta"], np.sqrt(2)), "T_rss"].iloc[0])
    )
    ax_b.plot(
        [np.sqrt(2)], [t_sqrt2], zorder=4, lw=0,
        **marker_style(VERMILION, "D", size=4.6),
    )
    err_sqrt2 = (t_sqrt2 - t_sbt_mid) / t_sbt_mid * 100.0
    ax_b.annotate(
        rf"$\beta=\sqrt{{2}}$ ({err_sqrt2:+.2f}%)",
        xy=(np.sqrt(2), t_sqrt2), xytext=(1.31, 66.8),
        fontsize=6.2, color=VERMILION, ha="center", va="top",
        arrowprops=dict(arrowstyle="-|>", color=VERMILION, lw=0.75, mutation_scale=6.5),
    )
    beta_labels = []
    for val in beta_rows["beta"].to_numpy():
        if np.isclose(val, 1.0):
            beta_labels.append("1")
        elif np.isclose(val, 1.2):
            beta_labels.append("1.2")
        elif np.isclose(val, np.sqrt(2)):
            beta_labels.append(r"$\sqrt{2}$")
        elif np.isclose(val, 1.5):
            beta_labels.append("1.5")
        elif np.isclose(val, np.sqrt(np.e)):
            beta_labels.append(r"$\sqrt{e}$")
        else:
            beta_labels.append(f"{val:g}")
    ax_b.set_xlabel(r"Radius factor $\beta = \varepsilon_{\mathrm{pili}}/r_{\mathrm{pili}}$")
    ax_b.set_ylabel(r"Torque $\Gamma\,/\,(\mu\omega R_{\mathrm{h}}^{3})$")
    ax_b.set_xticks(beta_rows["beta"].to_numpy())
    ax_b.set_xticklabels(beta_labels)
    ax_b.set_ylim(63.5, 76.0)
    ax_b.legend(loc="upper left", fontsize=6.2, handlelength=1.5)
    polish_ax(ax_b)

    # (c) Large-deflection elastica centrelines in uniform Stokes flow & capsule shielding
    eta_vals = [0.5, 5.0, 20.0, 100.0, 300.0]
    shades = ["#8CB8D6", "#4D94C4", BLUE, "#005282", NAVY]
    for eta_v, col in zip(eta_vals, shades):
        sub = el_shapes[
            (el_shapes["config"] == "micro_anchor") & np.isclose(el_shapes["eta_cyl"], eta_v)
        ].sort_values("s")
        if sub.empty:
            continue
        ax_c.plot(sub["x_rss"], sub["y_rss"], color=col, lw=1.25, zorder=3)
        ax_c.plot(sub["x_bvp"], sub["y_bvp"], color=ORANGE, lw=0.85, ls="--", zorder=4)

    for eta_c in (50.0, 200.0):
        sub_c = el_shapes[
            (el_shapes["config"] == "capsule_body") & np.isclose(el_shapes["eta_cyl"], eta_c)
        ].sort_values("s")
        if not sub_c.empty:
            ax_c.plot(sub_c["x_rss"], sub_c["y_rss"], color=VERMILION, lw=0.95, ls=":", zorder=5)

    tip_ann = {
        0.5: (0.07, 1.01, "left"),
        5.0: (0.50, 0.84, "left"),
        20.0: (0.81, 0.53, "left"),
        100.0: (0.94, 0.215, "center"),
        300.0: (0.93, 0.01, "center"),
    }
    for eta_v, (tx, ty, ha) in tip_ann.items():
        ax_c.text(tx, ty, rf"$\eta={eta_v:g}$", fontsize=6.2, ha=ha, va="bottom", color=CHARCOAL)
    ax_c.text(0.88, 0.308, r"$\eta=50$", fontsize=5.8, ha="left", va="bottom", color=VERMILION)
    ax_c.annotate(
        r"$\eta=200$", xy=(0.42, 0.143), xytext=(0.54, 0.012),
        fontsize=5.6, color=VERMILION, ha="center", va="bottom",
        arrowprops=dict(arrowstyle="-|>", color=VERMILION, lw=0.65, mutation_scale=5.5),
    )
    ax_c.annotate(
        "", xy=(0.44, 0.96), xytext=(0.20, 0.96),
        arrowprops=dict(arrowstyle="-|>", color=GREY, lw=0.9, mutation_scale=7),
    )
    ax_c.text(0.32, 0.99, r"$\mathbf{u}_\infty$", fontsize=6.8, ha="center", va="bottom", color=GREY)
    ax_c.plot(0.0, 0.0, **marker_style(BLACK, "o", size=4.4), zorder=6)
    ax_c.set_aspect("equal", adjustable="box")
    ax_c.set_xlim(-0.07, 1.15)
    ax_c.set_ylim(-0.06, 1.16)
    ax_c.set_xticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax_c.set_yticks([0.0, 0.25, 0.50, 0.75, 1.00])
    ax_c.set_xlabel(r"$x / L$")
    ax_c.set_ylabel(r"$y / L$")
    leg_c = [
        Line2D([0], [0], color=BLUE, lw=1.25, label="BacEHD RSS"),
        Line2D([0], [0], color=ORANGE, lw=0.90, ls="--", label="Local SBT (BVP)"),
        Line2D([0], [0], color=VERMILION, lw=1.00, ls=":", label="Capsule body"),
    ]
    ax_c.legend(handles=leg_c, loc="upper right", fontsize=6.0, handlelength=1.45, borderaxespad=0.25)
    polish_ax(ax_c, x_margin=0.0, y_margin=0.0)

    # (d) Boundary-layer scaling vs compliance eta + spatial convergence inset at eta = 20
    eta = el_sweep["eta_cyl"].to_numpy()
    ax_d.loglog(eta, el_sweep["bvp_y_tip"], color=BLUE, lw=0.8, ls="--", alpha=0.8)
    ax_d.loglog(
        eta, el_sweep["y_tip"], color=BLUE, lw=1.1, label=r"$y_{\mathrm{tip}}/L$",
        **marker_style(BLUE, "o", size=3.8),
    )
    ax_d.loglog(eta, el_sweep["bvp_one_minus_x_tip"], color=GREEN, lw=0.8, ls="--", alpha=0.8)
    ax_d.loglog(
        eta, el_sweep["one_minus_x_tip"], color=GREEN, lw=1.1, label=r"$1-x_{\mathrm{tip}}/L$",
        **marker_style(GREEN, "^", size=4.0),
    )
    ax_d.loglog(eta, el_sweep["bvp_kappa0_L"], color=VERMILION, lw=0.8, ls="--", alpha=0.8)
    ax_d.loglog(
        eta, el_sweep["kappa0_L"], color=VERMILION, lw=1.1, label=r"$\kappa(0)L$",
        **marker_style(VERMILION, "s", size=3.6),
    )
    eta_hi = np.geomspace(42.0, 350.0, 40)
    ax_d.loglog(eta_hi, 2.0 * eta_hi ** (-0.5), color=CHARCOAL, lw=0.8, ls=":")
    ax_d.loglog(eta_hi, np.sqrt(2.0) * eta_hi ** 0.5, color=CHARCOAL, lw=0.8, ls=":")
    ax_d.text(105, 0.30, r"$\propto \eta^{-1/2}$", fontsize=6.2, color=CHARCOAL, ha="left")
    ax_d.text(36, 22.0, r"$\propto \eta^{+1/2}$", fontsize=6.2, color=CHARCOAL, ha="left")
    ax_d.set_xlabel(r"Compliance $\eta$")
    ax_d.set_ylabel("Geometric response")
    ax_d.set_xlim(0.14, 480.0)
    ax_d.set_ylim(0.004, 950.0)
    ax_d.legend(loc="lower left", fontsize=5.8, handlelength=1.35, borderaxespad=0.25, labelspacing=0.24)
    polish_ax(ax_d, log_clean=True)

    # Inset: spatial convergence at strongly nonlinear eta = 20
    ax_ins_d = ax_d.inset_axes([0.14, 0.63, 0.44, 0.34])
    ds = el_conv["ds"].to_numpy()
    err_tip = el_conv["err_tip_L"].to_numpy()
    err_k0 = el_conv["rel_err_kappa0"].to_numpy()
    p_tip = float(np.polyfit(np.log(ds), np.log(err_tip), 1)[0])
    p_k0 = float(np.polyfit(np.log(ds), np.log(err_k0), 1)[0])
    ax_ins_d.loglog(
        ds, err_tip, color=BLUE, lw=1.0,
        label=rf"Tip ($p={p_tip:.2f}$)", **marker_style(BLUE, "o", size=3.0),
    )
    ax_ins_d.loglog(
        ds, err_k0, color=VERMILION, lw=1.0,
        label=rf"$\kappa(0)$ ($p={p_k0:.2f}$)", **marker_style(VERMILION, "s", size=2.9),
    )
    ds_ref = np.array([0.012, 0.10])
    ax_ins_d.loglog(ds_ref, 0.28 * ds_ref, color=GREY, lw=0.75, ls="--", label=r"$O(\Delta s)$")
    ax_ins_d.set_xlabel(r"$\Delta s = 1/N$", fontsize=5.8, labelpad=0.5)
    ax_ins_d.set_ylabel("Rel. err.", fontsize=5.8, labelpad=1.0)
    ax_ins_d.tick_params(axis="both", labelsize=5.3, pad=1.5)
    ax_ins_d.set_xlim(0.009, 0.14)
    ax_ins_d.set_ylim(1.0e-3, 4.5e-1)
    ax_ins_d.legend(loc="upper left", fontsize=5.0, handlelength=1.1, borderaxespad=0.15, labelspacing=0.18)
    polish_ax(ax_ins_d, log_clean=True)

    add_panel_labels(fig, axes=[ax_a, ax_b, ax_c, ax_d], dx_pt=-10.0, dy_pt=3.0)
    return fig


def save(fig: plt.Figure, stem: str, qa_dir: Path | None = None) -> None:
    targets = [FIG_OUT / f"{stem}.pdf", MS_FIG / f"{stem}.pdf"]
    png_p = (qa_dir / f"{stem}.png") if qa_dir else (FIG_OUT / f"{stem}.png")
    gray_p = (qa_dir / f"{stem}_gray.png") if qa_dir else None
    save_cpc_figure(fig, targets, png_preview=png_p, grayscale_preview=gray_p)
    plt.close(fig)


def main() -> None:
    qa_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else None
    helix_csv = DATA / "helix_propulsive_matrix.csv"
    cant_csv = DATA / "cantilever_relaxation.csv"
    ops_csv = DATA / "performance_benchmark_operators.csv"
    e2e_csv = DATA / "performance_benchmark_e2e.csv"
    el_sweep_csv = DATA / "elastica_uniform_flow_sweep.csv"
    el_conv_csv = DATA / "elastica_uniform_flow_convergence.csv"
    el_shapes_csv = DATA / "elastica_uniform_flow_shapes.csv"
    wh_gr_csv = DATA / "whirling_growth_rates.csv"
    wh_tr_csv = DATA / "whirling_overwhirling_trace.csv"
    wh_sh_csv = DATA / "whirling_shapes_3d.csv"
    wh_sum_csv = DATA / "whirling_summary.csv"

    if helix_csv.is_file():
        save(fig_helix(pd.read_csv(helix_csv)), "fig_helix_propulsion", qa_dir)
    if cant_csv.is_file():
        save(fig_cantilever(pd.read_csv(cant_csv)), "fig_cantilever_relaxation", qa_dir)
    if ops_csv.is_file() and e2e_csv.is_file():
        save(fig_performance(pd.read_csv(ops_csv), pd.read_csv(e2e_csv)), "fig_performance_benchmark", qa_dir)
    if el_sweep_csv.is_file() and el_conv_csv.is_file() and el_shapes_csv.is_file():
        el_sweep_df = pd.read_csv(el_sweep_csv)
        el_conv_df = pd.read_csv(el_conv_csv)
        el_shapes_df = pd.read_csv(el_shapes_csv)
        save(
            fig_elastica_uniform_flow(el_sweep_df, el_conv_df, el_shapes_df),
            "fig_elastica_uniform_flow",
            qa_dir,
        )
        if helix_csv.is_file():
            save(
                fig_helix_and_elastica(
                    pd.read_csv(helix_csv), el_sweep_df, el_conv_df, el_shapes_df,
                ),
                "fig_helix_and_elastica",
                qa_dir,
            )
    if wh_gr_csv.is_file() and wh_tr_csv.is_file() and wh_sh_csv.is_file() and wh_sum_csv.is_file():
        save(
            fig_whirling_instability(
                pd.read_csv(wh_gr_csv),
                pd.read_csv(wh_tr_csv),
                pd.read_csv(wh_sh_csv),
                pd.read_csv(wh_sum_csv),
            ),
            "fig_whirling_instability",
            qa_dir,
        )


if __name__ == "__main__":
    main()
