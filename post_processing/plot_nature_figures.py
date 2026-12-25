"""Redraw core verification & calibration figures in 1:1 Elsevier CPC style.

Produces publication-ready vector PDFs using the shared ``cpc_style`` module:
  - Main Fig. 3: fig_convergence             (W170)
  - Main Fig. 7: fig_brownian                (W140)
  - Main Fig. 8: fig_pili_thermal_acceptance (W170)
  - SI Fig. S1:  fig_stokes_sphere           (W90)
  - SI Fig. S2:  fig_capsule_orientation     (W140)
  - SI Fig. S3:  fig_motor                   (W140)
  - SI Fig. S5:  fig_fdt                     (W140)
  - SI Fig. S6:  fit_1p00A                   (W170)

All plots read directly from saved simulation tables under
``output/paper/results``, ``output/chlamy_inverse``, and ``output/test_pb``.

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-14
Updated: 2026-12-04 — Fig. 3 keeps the default N_body = 300 and labels the tolerance
                     axis; Fig. 7 adds the short-lag D_t; appendages labelled pili.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.io as sio
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedFormatter, FixedLocator

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cpc_style import (  # noqa: E402
    BAND,
    BLACK,
    BLUE,
    BLUE_SEQ,
    CHARCOAL,
    GREEN,
    GREY,
    MM,
    ORANGE,
    PINK,
    REF,
    SKY,
    VERMILION,
    W90,
    W140,
    W170,
    add_panel_labels,
    apply_cpc_style,
    marker_style,
    polish_ax,
    reference_line,
    save_cpc_figure,
)

ROOT = Path(__file__).resolve().parents[1]
PAPER = ROOT / "output" / "paper" / "results"
FIG = PAPER / "figures"
MS_FIG = ROOT / "manuscript" / "figures"
QA = ROOT / "output" / "_nature_preview"


def percent(rel: pd.Series | np.ndarray) -> np.ndarray:
    return np.asarray(rel, dtype=float) * 100.0


def load_csv(name: str) -> pd.DataFrame:
    return pd.read_csv(PAPER / name)


def _curve(ax: plt.Axes, x, y, color: str, mk: str, ls: str, label: str | None = None) -> None:
    ax.plot(
        x, y, color=color, lw=1.05, ls=ls, label=label,
        **marker_style(color, mk, size=4.1),
    )


# ---------------------------------------------------------------------------
# SI Fig. S1 — Sphere sedimentation vs Stokes' law (90 mm)
# ---------------------------------------------------------------------------
def fig_stokes() -> plt.Figure:
    raw = load_csv("stokes_sphere.csv")
    table = raw[raw["id"].str.startswith("CONV-Nbody-sphere")].sort_values("N_body")
    n_body = table["N_body"].to_numpy()
    dev = (table["V_over_Stokes"].to_numpy() - 1.0) * 100.0

    apply_cpc_style()
    fig, ax = plt.subplots(figsize=(W90, 64 * MM), layout="constrained")
    ax.axhspan(-0.3, 0.3, color=BAND, alpha=0.75, zorder=0)
    reference_line(ax, 0.0)
    ax.plot(n_body, dev, color=ORANGE, lw=1.1, zorder=2)
    ax.plot(n_body, dev, lw=0, zorder=3, **marker_style(BLUE, "o", size=4.6))
    ax.set_xlabel(r"$N_{\mathrm{body}}$")
    ax.set_ylabel(r"$V_{\mathrm{sink}}\,/\,V_{\mathrm{Stokes}}-1$ (%)")
    ax.set_xlim(120, 1280)
    ax.set_ylim(-0.55, 0.55)
    ax.set_xticks([200, 400, 600, 800, 1000, 1200])
    handles = [
        Line2D([0], [0], color=ORANGE, lw=1.1, label="Resistance solve"),
        Line2D([0], [0], lw=0, label="Time-stepped runs", **marker_style(BLUE, "o", size=4.6)),
    ]
    ax.legend(handles=handles, loc="upper left")
    polish_ax(ax)
    return fig


def fig_arrangement() -> plt.Figure:
    """Standalone filament arrangement plot (auxiliary archive figure, 90 mm)."""
    table = load_csv("sed_arrangement_length.csv")
    series = [
        ("mono", "Monotrichous (1 pole)", BLUE, "o", "-"),
        ("amphi", "Amphitrichous (2 poles)", ORANGE, "s", "--"),
        ("lat2", "2 lateral", GREEN, "^", "-."),
        ("lat4", "4 lateral", VERMILION, "D", (0, (1.2, 0.7))),
        ("hemi4", "4 asymmetric", SKY, "v", (0, (3.0, 0.8, 0.7, 0.8))),
        ("peri8", "8 around caps", BLACK, "*", (0, (0.6, 0.7))),
    ]
    apply_cpc_style()
    fig, ax = plt.subplots(figsize=(W90, 72 * MM), layout="constrained")
    handles = []
    for key, label, color, mk, ls in series:
        part = table[table["arrangement"] == key].sort_values("length_um")
        ax.plot(
            part["length_um"], part["V_over_no_filament"],
            color=color, lw=1.05, ls=ls, **marker_style(color, mk, size=4.1),
        )
        handles.append(Line2D([0], [0], color=color, lw=1.05, ls=ls, label=label, **marker_style(color, mk, size=4.1)))
    reference_line(ax, 1.0)
    handles.append(Line2D([0], [0], color=REF, lw=0.85, label="No filament"))
    ax.set_xlim(0, 11)
    ax.set_ylim(0, 1.12)
    ax.set_xticks([1, 3, 5, 10])
    ax.set_xlabel("Filament length (µm)")
    ax.set_ylabel(r"$V_{\mathrm{sink}}\,/\,V_{\mathrm{bare}}$")
    ax.legend(handles=handles, loc="lower left", ncol=2, fontsize=5.8, columnspacing=0.6, handlelength=1.4)
    polish_ax(ax, x_margin=0.0, y_margin=0.0)
    return fig


# ---------------------------------------------------------------------------
# Main Fig. 7 — Tier-1 Brownian ensembles (140 mm, 1:1 print width)
# ---------------------------------------------------------------------------
def fig_brownian() -> plt.Figure:
    table = load_csv("brownian_ensembles.csv").set_index("id")
    order = [
        "VAL-sph-brown",
        "VAL-cap-brown",
        "VAL-cap-brown-sed",
        "VAL-dtB-0.0500",
        "VAL-dtB-0.0250",
        "VAL-dtB-0.0100",
        "VAL-dtB-0.0050",
    ]
    labels = [
        "Sphere",
        "Capsule",
        "Capsule + g",
        r"$\Delta t_B$ 50 ms",
        r"$\Delta t_B$ 25 ms",
        r"$\Delta t_B$ 10 ms",
        r"$\Delta t_B$ 5 ms",
    ]
    rows = table.loc[order]
    short = load_csv("brownian_short_lag.csv").set_index("id").loc[order]
    x = np.arange(len(order))
    dt = rows["D_T_ratio"].to_numpy()
    dt_se = (rows["D_T_se"] / rows["D_T_pred"]).to_numpy()
    ds = short["D_T_short_ratio"].to_numpy()
    ds_se = short["D_T_short_ratio_se"].to_numpy()
    dr = rows["D_perp_ratio"].to_numpy()
    dr_se = (rows["D_perp_se"] / rows["D_perp_pred"]).to_numpy()
    sink_id = "VAL-cap-brown-sed"
    vs = float(table.loc[sink_id, "V_sink_ratio"])
    vs_se = float(table.loc[sink_id, "V_sink_dZ_se"] / table.loc[sink_id, "V_sink_pred_um_s"])

    apply_cpc_style()
    fig, axes = plt.subplots(1, 2, figsize=(W140, 62 * MM), layout="constrained")
    specs = [
        (axes[0], dt, dt_se, 0.05, r"$D_t\,/\,D_{t,\mathrm{pred}}$"),
        (axes[1], dr, dr_se, 0.02, r"$D_r\,/\,D_{r,\mathrm{pred}}$"),
    ]
    for ax, y, se, band_half, ylabel in specs:
        ax.axhspan(1.0 - band_half, 1.0 + band_half, color=BAND, alpha=0.80, zorder=0)
        ax.axhline(1.0, color=GREY, lw=0.7, ls="--", zorder=1)
        ax.errorbar(
            x, y, yerr=se, fmt="o", color=BLUE,
            mfc=BLUE, mec="white", mew=0.5, ms=4.5,
            lw=0, elinewidth=0.9, capsize=2.2, capthick=0.75, zorder=3,
        )
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=36, ha="right", rotation_mode="anchor", fontsize=6.4)
        ax.set_xlim(-0.55, len(x) - 0.45)
        span = np.nanmax(y + se) - np.nanmin(y - se)
        ax.set_ylim(np.nanmin(y - se) - 0.30 * span, np.nanmax(y + se) + 0.48 * span)
        ax.set_ylabel(ylabel)
        polish_ax(ax)

    axes[0].errorbar(
        x + 0.22, ds, yerr=ds_se, fmt="s", color=ORANGE,
        mfc="white", mec=ORANGE, mew=0.9, ms=3.8,
        lw=0, elinewidth=0.9, capsize=1.8, capthick=0.75, zorder=4,
    )
    axes[0].legend(
        handles=[
            Line2D([0], [0], lw=0, marker="o", color=BLUE, mfc=BLUE, mec="white", ms=4.5,
                   label=r"Lags $0.1T_{\mathrm{obs}}$–$0.5T_{\mathrm{obs}}$"),
            Line2D([0], [0], lw=0, marker="s", color=ORANGE, mfc="white", mec=ORANGE, mew=0.9, ms=3.8,
                   label="Output step"),
        ],
        loc="lower left", fontsize=6.0, handletextpad=0.3, borderaxespad=0.4,
    )

    axes[0].text(
        0.96, 0.94,
        rf"Capsule + gravity: $V_{{\mathrm{{sink}}}}/V_{{\mathrm{{pred}}}} = {vs:.3f} \pm {vs_se:.3f}$",
        transform=axes[0].transAxes, ha="right", va="top",
        fontsize=6.3, color=CHARCOAL,
    )
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


# ---------------------------------------------------------------------------
# Main Fig. 3 — Six-parameter numerical convergence (170 mm, 1:1 print width)
# ---------------------------------------------------------------------------
def fig_convergence() -> plt.Figure:
    sphere = load_csv("convergence_N_body_sphere.csv")
    capsule = load_csv("convergence_N_body_cap.csv")
    one = load_csv("convergence_N_body_one.csv")
    seg_one = load_csv("convergence_seg_per_um_one.csv")
    seg_four = load_csv("convergence_seg_per_um_hemi4.csv")
    grid = load_csv("convergence_grid.csv")
    tol = load_csv("convergence_tol.csv")
    eps = load_csv("convergence_eps_over_h.csv")
    beta_one = load_csv("convergence_beta_one.csv")
    beta_four = load_csv("convergence_beta_hemi4.csv")

    apply_cpc_style()
    fig, axes = plt.subplots(2, 3, figsize=(W170, 110 * MM), layout="constrained")
    fig.get_layout_engine().set(w_pad=5.0 / 72.0, h_pad=5.0 / 72.0, wspace=0.04, hspace=0.07)
    ax_a, ax_b, ax_c, ax_d, ax_e, ax_f = axes.ravel()

    for frame, color, mk, ls, label in (
        (sphere.sort_values("sweep_value"), BLUE, "o", "-", "Sphere"),
        (capsule.sort_values("sweep_value"), ORANGE, "s", "--", "Capsule"),
        (one.sort_values("sweep_value"), GREEN, "^", "-.", "Capsule + 1 pilus"),
    ):
        _curve(ax_a, frame["sweep_value"], percent(frame["V_rel_to_ref"]), color, mk, ls, label)
    reference_line(ax_a, 0.0)
    ax_a.axvline(300, color=GREY, lw=0.7, ls=":", zorder=0)
    ax_a.margins(y=0.15)
    ax_a.text(318, 0.90, "default", transform=ax_a.get_xaxis_transform(), fontsize=6.0, color=CHARCOAL)
    ax_a.set_xlabel(r"$N_{\mathrm{body}}$")
    ax_a.set_ylabel(r"$\Delta V_{\mathrm{sink}}\,/\,V_{\mathrm{ref}}$ (%)")
    ax_a.legend(loc="upper right", fontsize=6.4)

    _curve(ax_b, seg_one["sweep_value"], percent(seg_one["V_rel_to_ref"]), GREEN, "^", "-", "1 pilus")
    _curve(ax_b, seg_four["sweep_value"], percent(seg_four["V_rel_to_ref"]), PINK, "D", "--", "4 pili")
    reference_line(ax_b, 0.0)
    ax_b.set_xlabel("Segments per µm")
    ax_b.set_ylabel(r"$\Delta V_{\mathrm{sink}}\,/\,V_{\mathrm{ref}}$ (%)")
    ax_b.set_xticks([5, 10, 15, 20, 25, 30])
    ax_b.legend(loc="center right", fontsize=6.5)

    grid = grid.copy()
    grid["n_body"] = (grid["sweep_value"] // 100).astype(int)
    grid["seg"] = (grid["sweep_value"] % 100).astype(int)
    for n_body, color, mk, ls in zip((200, 300, 600), BLUE_SEQ, ("o", "s", "^"), ("-", "--", "-.")):
        part = grid[grid["n_body"] == n_body].sort_values("seg")
        _curve(ax_c, part["seg"], percent(part["V_rel_to_ref"]), color, mk, ls, rf"$N_{{\mathrm{{body}}}}={n_body}$")
    reference_line(ax_c, 0.0)
    ax_c.set_xlabel("Segments per µm")
    ax_c.set_ylabel(r"$\Delta V_{\mathrm{sink}}\,/\,V_{\mathrm{ref}}$ (%)")
    ax_c.set_xticks([5, 10, 15, 20, 30])
    ax_c.legend(loc="lower right", fontsize=6.5)

    drawn = tol[tol["V_rel_to_ref"] != 0].sort_values("sweep_value")
    ax_d.plot(
        drawn["sweep_value"], np.abs(percent(drawn["V_rel_to_ref"])),
        color=GREEN, lw=1.1, label="1 pilus", **marker_style(GREEN, "^", size=4.4),
    )
    ax_d.set_xscale("log")
    ax_d.set_yscale("log")
    ax_d.set_ylim(1e-4, 1.8e-3)
    ax_d.yaxis.set_major_locator(FixedLocator([1e-4, 2e-4, 5e-4, 1e-3]))
    ax_d.yaxis.set_major_formatter(FixedFormatter(
        [r"$10^{-4}$", r"$2\times10^{-4}$", r"$5\times10^{-4}$", r"$10^{-3}$"]))
    ax_d.set_xlabel("AbsTol = RelTol")
    ax_d.set_ylabel(r"$|\Delta V_{\mathrm{sink}}|\,/\,V_{\mathrm{ref}}$ (%)")
    ax_d.legend(loc="upper left", fontsize=6.5)

    _curve(ax_e, eps["sweep_value"], percent(eps["V_rel_to_ref"]), BLUE, "o", "-", "Sphere")
    reference_line(ax_e, 0.0)
    ax_e.set_xlabel(r"$\varepsilon_{\mathrm{body}}/h_{\mathrm{mean}}$")
    ax_e.set_ylabel(r"$\Delta V_{\mathrm{sink}}\,/\,V_{\mathrm{ref}}$ (%)")
    ax_e.legend(loc="upper right", fontsize=6.5)

    _curve(ax_f, beta_one["sweep_value"], percent(beta_one["V_rel_to_ref"]), GREEN, "^", "-", "1 pilus")
    _curve(ax_f, beta_four["sweep_value"], percent(beta_four["V_rel_to_ref"]), PINK, "D", "--", "4 pili")
    reference_line(ax_f, 0.0)
    ax_f.set_xlabel(r"$\beta$")
    ax_f.set_ylabel(r"$\Delta V_{\mathrm{sink}}\,/\,V_{\mathrm{ref}}$ (%)")
    ax_f.legend(loc="upper right", fontsize=6.5)

    for ax in axes.ravel():
        polish_ax(ax, log_clean=(ax is ax_d))
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=4.5)
    return fig


def _analytic_sink(alpha_deg: np.ndarray, v0: float, v90: float) -> np.ndarray:
    rad = np.deg2rad(alpha_deg)
    return v0 * np.cos(rad) ** 2 + v90 * np.sin(rad) ** 2


def _analytic_drift(alpha_deg: np.ndarray, v0: float, v90: float) -> np.ndarray:
    rad = np.deg2rad(alpha_deg)
    return np.abs(v90 - v0) * np.sin(rad) * np.cos(rad)


# ---------------------------------------------------------------------------
# SI Fig. S2 — Bare-capsule orientation law (140 mm)
# ---------------------------------------------------------------------------
def fig_capsule() -> plt.Figure:
    table = load_csv("capsule_orientation.csv").sort_values("alpha_deg")
    v0 = float(table.loc[table["alpha_deg"] == 0, "V_sink_um_s"].iloc[0])
    v90 = float(table.loc[table["alpha_deg"] == 90, "V_sink_um_s"].iloc[0])
    dense = np.linspace(0, 90, 361)

    apply_cpc_style()
    fig, axes = plt.subplots(1, 2, figsize=(W140, 58 * MM), layout="constrained")
    axes[0].plot(dense, _analytic_sink(dense, v0, v90), color=ORANGE, lw=1.1, label=r"$V_0\,\cos^2\!\alpha + V_{90}\,\sin^2\!\alpha$")
    axes[0].plot(table["alpha_deg"], table["V_sink_um_s"], lw=0, label="Simulation", **marker_style(BLUE, "o", size=4.4))
    axes[0].set_xlabel(r"Tilt $\alpha$ (°)")
    axes[0].set_ylabel(r"$V_{\mathrm{sink}}$ (µm/s)")
    axes[0].set_xlim(-3, 93)
    axes[0].legend(loc="lower right")

    axes[1].plot(dense, _analytic_drift(dense, v0, v90) * 1e3, color=ORANGE, lw=1.1, label=r"$|V_{90}-V_0|\,\sin\alpha\,\cos\alpha$")
    axes[1].plot(table["alpha_deg"], table["drift_x_um_s"] * 1e3, lw=0, label="Simulation", **marker_style(BLUE, "o", size=4.4))
    axes[1].set_xlabel(r"Tilt $\alpha$ (°)")
    axes[1].set_ylabel(r"Horizontal drift ($10^{-3}$ µm/s)")
    axes[1].set_xlim(-3, 93)
    axes[1].set_ylim(-0.6, 16.5)
    axes[1].legend(loc="upper left")
    for ax in axes:
        polish_ax(ax)
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def _omega_analytic(beta: np.ndarray) -> np.ndarray:
    mu = 1.0e-3
    radius = 3.0e-9
    length = 3.0e-6
    torque = 1.0e-21
    omega_max = 300.0
    drag_length = 4.0 * np.pi ** 2 * mu * (beta * radius) ** 2 * length
    return torque / (drag_length + torque / omega_max)


# ---------------------------------------------------------------------------
# SI Fig. S3 — Rotary motor torque balance (140 mm)
# ---------------------------------------------------------------------------
def fig_motor() -> plt.Figure:
    table = load_csv("validation_motor.csv")
    segments = table[table["id"].str.startswith("VAL-motor-S")].sort_values("seg_per_um")
    betas = table[table["id"].str.startswith("VAL-motor-beta") | table["id"].eq("VAL-motor-S10")].sort_values("beta")
    beta_line = np.linspace(0.92, 1.78, 200)
    predicted = _omega_analytic(betas["beta"].to_numpy())
    if np.max(np.abs(predicted - betas["omega_pred_Hz"].to_numpy()) / betas["omega_pred_Hz"]) > 1e-4:
        raise RuntimeError("Analytic rotor speed does not match validation_motor.csv")
    flat = float(segments["omega_pred_Hz"].iloc[0])

    apply_cpc_style()
    fig, axes = plt.subplots(1, 2, figsize=(W140, 58 * MM), layout="constrained")
    axes[0].axhline(flat, color=ORANGE, lw=1.1, label="Analytic")
    axes[0].plot(segments["seg_per_um"], segments["omega_rel_Hz"], lw=0, label="Simulation", **marker_style(BLUE, "o", size=4.5))
    axes[0].set_xscale("log")
    axes[0].set_xlim(4, 50)
    axes[0].set_xticks([5, 10, 20, 40])
    axes[0].set_xticklabels(["5", "10", "20", "40"])
    axes[0].set_ylim(flat * 0.90, flat * 1.10)
    axes[0].set_xlabel("Segments per µm")
    axes[0].set_ylabel(r"Rotor frequency $f_{\mathrm{rel}}$ (Hz)")
    axes[0].legend(loc="lower right")

    axes[1].plot(beta_line, _omega_analytic(beta_line), color=ORANGE, lw=1.1, label="Analytic")
    axes[1].plot(betas["beta"], betas["omega_rel_Hz"], lw=0, label="Simulation (10 seg/µm)", **marker_style(BLUE, "o", size=4.5))
    axes[1].set_xlim(0.92, 1.78)
    axes[1].set_xlabel(r"Hydrodynamic radius factor $\beta$")
    axes[1].set_ylabel(r"Rotor frequency $f_{\mathrm{rel}}$ (Hz)")
    axes[1].legend(loc="upper right")
    polish_ax(axes[0], log_clean=True)
    polish_ax(axes[1])
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def _fdt_display_rows(part: pd.DataFrame, tau_cap: float = 0.305) -> pd.DataFrame:
    part = part[part["tau_s"] <= tau_cap].copy()
    if len(part) <= 14:
        return part
    targets = np.array([0.05, 0.10, 0.15, 0.20, 0.25, 0.30])
    tau = part["tau_s"].to_numpy()
    chosen = []
    for target in targets:
        j = int(np.argmin(np.abs(tau - target)))
        if abs(tau[j] - target) <= 0.015:
            chosen.append(j)
    return part.iloc[sorted(set(chosen))] if chosen else part


# ---------------------------------------------------------------------------
# SI Fig. S5 — Fluctuation-dissipation ratios (140 mm)
# ---------------------------------------------------------------------------
def fig_fdt() -> plt.Figure:
    table = load_csv("validation_fdt.csv")
    ids = set(table["id"])
    use_lin = {"R_T_lin", "R_R_lin", "R_R_lin_valid_window"}.issubset(set(table.columns))
    col_rt = "R_T_lin" if use_lin else "R_T"
    col_rt_se = "R_T_lin_se" if use_lin else "R_T_se"
    col_rr = "R_R_lin" if use_lin else "R_R"
    col_rr_se = "R_R_lin_se" if use_lin else "R_R_se"
    col_valid = "R_R_lin_valid_window" if use_lin else "R_R_valid_window"

    # Plot each thermalised-filament ensemble that is already complete.
    # The body-only filament rows are the fallback only when neither thermal
    # ensemble is in the table, so a finished one-pilus case is not hidden
    # while the four-pilus ensemble is still running.
    filaments = []
    if "VAL-ein-th-pili1" in ids or "VAL-ein-th-pili4" in ids:
        if "VAL-ein-th-pili1" in ids:
            filaments.append(("VAL-ein-th-pili1", "Capsule + 1 pilus", GREEN, "^", "-.", 0.002, False))
        if "VAL-ein-th-pili4" in ids:
            filaments.append(("VAL-ein-th-pili4", "Capsule + 4 pili", PINK, "D", ":", 0.005, False))
    else:
        filaments = [
            ("VAL-ein-pili1", "Capsule + 1 pilus", GREEN, "^", "-.", 0.002, False),
            ("VAL-ein-pili4", "Capsule + 4 pili", PINK, "D", ":", 0.005, False),
        ]
    series = [
        ("VAL-ein-sphere", "Sphere", BLUE, "o", "-", -0.005, False),
        ("VAL-ein-sphere-fine", r"Sphere, $\Delta t_B = 10$ ms", BLUE, "o", "--", 0.0, True),
        ("VAL-ein-nopili", "Capsule", ORANGE, "s", "-", -0.002, False),
        *filaments,
    ]
    apply_cpc_style()
    fig, axes = plt.subplots(1, 2, figsize=(W140, 62 * MM), layout="constrained")
    handles = []
    drawn = [[], []]
    for key, label, color, mk, ls, shift, open_mk in series:
        part = _fdt_display_rows(table[table["id"] == key].sort_values("tau_s"), tau_cap=0.305)
        rot = part[part[col_valid] == 1]
        x_t = part["tau_s"].to_numpy() + shift
        x_r = rot["tau_s"].to_numpy() + shift
        y_t, e_t = part[col_rt].to_numpy(), part[col_rt_se].to_numpy()
        y_r, e_r = rot[col_rr].to_numpy(), rot[col_rr_se].to_numpy()
        mfc = "white" if open_mk else color
        mec = color if open_mk else "white"
        mew = 0.85 if open_mk else 0.40
        axes[0].errorbar(
            x_t, y_t, yerr=e_t, color=color, marker=mk, mfc=mfc, mec=mec, mew=mew, ms=4.0,
            lw=0.9, ls=ls, elinewidth=0.6, capsize=1.6, capthick=0.55,
        )
        axes[1].errorbar(
            x_r, y_r, yerr=e_r, color=color, marker=mk, mfc=mfc, mec=mec, mew=mew, ms=4.0,
            lw=0.9, ls=ls, elinewidth=0.6, capsize=1.6, capthick=0.55,
        )
        drawn[0].append(np.column_stack([y_t - e_t, y_t + e_t]))
        if y_r.size:
            drawn[1].append(np.column_stack([y_r - e_r, y_r + e_r]))
        handles.append(
            Line2D([0], [0], color=color, marker=mk, mfc=mfc, mec=mec, mew=mew, ms=4.0, lw=0.9, ls=ls, label=label)
        )

    ylabels = (
        (r"$\langle|\Delta \mathbf{X}|^2\rangle\,/\,\mathrm{Var}_{\mathrm{T,lin}}(\tau)$",
         r"$\langle|\Delta \boldsymbol{\theta}|^2\rangle\,/\,\mathrm{Var}_{\mathrm{R,lin}}(\tau)$")
        if use_lin
        else (r"$\langle|\Delta \mathbf{X}|^2\rangle\,/\,(6\,D_t\,\tau)$",
              r"$\langle|\Delta \boldsymbol{\theta}|^2\rangle\,/\,(6\,D_r\,\tau)$")
    )
    for ax, ylabel in zip(axes, ylabels):
        ax.axhspan(0.90, 1.10, color="#EEF3F7", zorder=0)
        ax.axhline(1.0, color=GREY, lw=0.65, ls="--", zorder=1)
        ax.set_xlabel(r"Lag $\tau$ (s)")
        ax.set_ylabel(ylabel)
        ax.set_xlim(-0.01, 0.325)
        ax.set_xticks([0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30])
        ax.set_ylim(0.82, 1.155)
        polish_ax(ax)

    axes[1].legend(
        handles=handles, loc="lower right", fontsize=5.9,
        handlelength=1.8, borderaxespad=0.32, labelspacing=0.20,
    )
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def _complex_coeff(coef: np.ndarray, real_col: int) -> np.ndarray:
    return coef[:, real_col] - 1j * coef[:, real_col + 1]


def _q2_phase(table_coef: np.ndarray, fit_coef: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    def relative(coef: np.ndarray) -> np.ndarray:
        first = _complex_coeff(coef, 1)
        second = _complex_coeff(coef, 3)
        return np.unwrap(np.angle(second) - 2.0 * np.angle(first))

    table_phase = relative(table_coef)
    fit_phase = relative(fit_coef)
    turns = np.round((np.median(table_phase) - np.median(fit_phase)) / (2.0 * np.pi))
    return table_phase, fit_phase + 2.0 * np.pi * turns


def _harmonic(coef: np.ndarray, phase: float) -> np.ndarray:
    values = np.array(coef[:, 0], dtype=float, copy=True)
    col, order = 1, 1
    while col + 1 < coef.shape[1]:
        values += coef[:, col] * np.cos(order * phase) + coef[:, col + 1] * np.sin(order * phase)
        col += 2
        order += 1
    return values


# ---------------------------------------------------------------------------
# SI Fig. S6 — Chlamydomonas inverse active-moment calibration (170 mm)
# ---------------------------------------------------------------------------
def fig_inverse() -> plt.Figure:
    loaded = sio.loadmat(ROOT / "output" / "chlamy_inverse" / "fit_1p00A.mat", squeeze_me=True, struct_as_record=False)
    tab = sio.loadmat(ROOT / "output" / "chlamy_inverse" / "tab_1p00A.mat", squeeze_me=True, struct_as_record=False)["tab"]
    fit_coef = np.asarray(loaded["fit"].coef[0], dtype=float)
    table_coef = np.asarray(tab.coef[0], dtype=float)
    samples = np.asarray(tab.q_samples[0], dtype=float)
    nodes = table_coef.shape[0]
    arc = np.arange(nodes) / nodes

    instant = 10
    phase = float(tab.w_star) * float(tab.t_s[instant]) / float(tab.T_0)
    table_q = samples[:, instant]
    fit_q = _harmonic(fit_coef, phase)

    def amplitude(coef: np.ndarray, real_col: int) -> np.ndarray:
        return np.abs(_complex_coeff(coef, real_col))

    def phase_of(coef: np.ndarray, real_col: int) -> np.ndarray:
        return np.unwrap(np.angle(_complex_coeff(coef, real_col)))

    apply_cpc_style()
    fig, axes = plt.subplots(2, 3, figsize=(W170, 106 * MM), layout="constrained", sharex=True)
    fig.get_layout_engine().set(w_pad=5.0 / 72.0, h_pad=5.0 / 72.0, wspace=0.05, hspace=0.13)
    pairs = (
        (axes[0, 0], amplitude(table_coef, 1), amplitude(fit_coef, 1), r"$|q_1|$ ($EI/L$)"),
        (axes[0, 1], phase_of(table_coef, 1), phase_of(fit_coef, 1), r"Phase of $q_1$ (rad)"),
        (axes[0, 2], table_coef[:, 0], fit_coef[:, 0], r"Static moment $c_0$ ($EI/L$)"),
        (axes[1, 0], amplitude(table_coef, 3), amplitude(fit_coef, 3), r"$|q_2|$ ($EI/L$)"),
        (axes[1, 1], *_q2_phase(table_coef, fit_coef), r"Relative phase of $q_2$ (rad)"),
        (axes[1, 2], table_q, fit_q, r"Instantaneous $q_\parallel(s)$ ($EI/L$)"),
    )
    for ax, table_y, fit_y, ylabel in pairs:
        ax.plot(arc, table_y, color=BLUE, lw=1.05, label="Inverse table")
        ax.plot(arc, fit_y, color=ORANGE, lw=1.15, ls="--", label="Analytic fit")
        ax.set_ylabel(ylabel)
        polish_ax(ax)
    for ax in axes[1]:
        ax.set_xlabel(r"Arc length $s/L$")
    axes[0, 0].set_xlim(0, 1)
    axes[0, 0].legend(
        handles=[
            Line2D([0], [0], color=BLUE, lw=1.05, label="Inverse table"),
            Line2D([0], [0], color=ORANGE, lw=1.15, ls="--", label="Analytic fit"),
        ],
        loc="upper right", fontsize=6.6, handlelength=1.9, borderaxespad=0.35,
    )
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def _mean_pair(block: np.ndarray) -> np.ndarray:
    return 0.5 * (block[4] + block[5])


def _se_pair(block: np.ndarray) -> np.ndarray:
    return 0.5 * np.sqrt(block[4] ** 2 + block[5] ** 2)


def _case(record, name: str):
    return getattr(record, name)


# ---------------------------------------------------------------------------
# Main Fig. 8 — Tier-2 slow pilus thermalisation acceptance (170 mm)
# ---------------------------------------------------------------------------
def fig_thermal() -> plt.Figure:
    record = sio.loadmat(ROOT / "output" / "test_pb" / "pba_analysis.mat", squeeze_me=True, struct_as_record=False)["R"]
    apply_cpc_style()
    fig, axes = plt.subplots(2, 3, figsize=(W170, 114 * MM), layout="constrained")

    time_panels = (
        (axes[0, 0], "D1", "D1c", "1 pilus, 293.15 K"),
        (axes[0, 1], "C1", None, "1 pilus, 2.93 K"),
        (axes[0, 2], "D4", "D4c", "4 pili, 293.15 K"),
    )
    styles = (
        (0, BLUE, "-", "Order 1, pilus noise"),
        (1, ORANGE, "-", "Order 2, pilus noise"),
    )
    body_styles = (
        (0, BLUE, (0, (0.8, 0.9)), "Order 1, body-only noise"),
        (1, ORANGE, (0, (0.8, 0.9)), "Order 2, body-only noise"),
    )
    for idx_t, (ax, pilus_name, body_name, note) in enumerate(time_panels):
        pilus = _case(record, pilus_name)
        series = [(pilus, styles)]
        if body_name is not None:
            series.append((_case(record, body_name), body_styles))
        drawn = []
        for case, spec in series:
            time = np.asarray(case.grow.t, dtype=float)
            sim = np.asarray(case.grow.sim, dtype=float)
            for row, color, ls, _lbl in spec:
                line = sim[row]
                ax.plot(time, line, color=color, lw=0.72, ls=ls)
                drawn.append(line)
            if body_name is None or case is not pilus:
                theory = np.asarray(case.grow.theory, dtype=float)
                for row in (0, 1):
                    ax.plot(time, theory[row], color=BLACK, lw=0.95, ls="--")
                    drawn.append(theory[row])
        reference_line(ax, 1.0)
        stacked = np.concatenate([np.ravel(item) for item in drawn])
        # Give panel (a) extra upper headroom for the 5-item in-frame legend
        frac = 0.52 if idx_t == 0 else 0.68
        ax.set_ylim(0.0, float(np.nanmax(stacked)) / frac)
        ax.set_xlim(time[0], time[-1])
        ax.set_xlabel(r"Time $t$ (s)")
        ax.set_ylabel(r"$a^{2}\,/\,\tilde{k}_{\mathrm{B}}T$")
        ax.text(0.96, 0.95, note, transform=ax.transAxes, ha="right", va="top", fontsize=6.4, color=CHARCOAL)
        polish_ax(ax)

    lag_panels = (
        (axes[1, 0], "D1", "D1c", "1 pilus", "perp"),
        (axes[1, 1], "D4", "D4c", "4 pili", "perp"),
        (axes[1, 2], "D4", "D4c", "4 pili", "para"),
    )
    for idx_l, (ax, pilus_name, body_name, note, kind) in enumerate(lag_panels):
        lows, highs = [], []
        for case, color, mk in ((_case(record, pilus_name), BLUE, "o"), (_case(record, body_name), ORANGE, "s")):
            lags = np.asarray(case.lags_s, dtype=float)
            sim = np.asarray(case.D_sim, dtype=float)
            se = np.asarray(case.D_se, dtype=float)
            theory = np.asarray(case.D_th, dtype=float)
            if kind == "perp":
                y, err, y_th = _mean_pair(sim), _se_pair(se), _mean_pair(theory)
                ref = float(_mean_pair(np.asarray(case.D_rigid, dtype=float)))
            else:
                y, err, y_th = sim[3], se[3], theory[3]
                ref = float(np.asarray(case.D_flex, dtype=float)[3])
            ax.errorbar(
                lags, y, yerr=err, color=color, marker=mk, mfc=color, mec="white", mew=0.45, ms=4.2,
                lw=0, elinewidth=0.75, capsize=1.8, capthick=0.6, zorder=3,
            )
            ax.plot(lags, y_th, color=color, lw=0.95, ls="--", zorder=2)
            ax.axhline(ref, color=REF, lw=0.65, zorder=0)
            lows.append(float(np.min(np.r_[y - err, y_th, ref])))
            highs.append(float(np.max(np.r_[y + err, y_th, ref])))
        lo, hi = min(lows), max(highs)
        ax.set_xscale("log")
        if kind == "para":
            ax.set_yscale("log")
            ax.set_ylim(lo / 1.35, hi * 1.35)
            ax.text(0.04, 0.06, note, transform=ax.transAxes, ha="left", va="bottom", fontsize=6.4, color=CHARCOAL)
        else:
            pad_lo = 0.16 * (hi - lo)
            pad_hi = 0.16 * (hi - lo)
            ax.set_ylim(lo - pad_lo, hi + pad_hi)
            ax.text(0.96, 0.95, note, transform=ax.transAxes, ha="right", va="top", fontsize=6.4, color=CHARCOAL)
        polish_ax(ax, log_clean=True)
        ax.set_xlabel(r"Lag $\tau$ (s)")

    axes[1, 0].set_ylabel(r"$D_{\mathrm{perp}}$ (rad$^{2}$ s$^{-1}$)")
    axes[1, 1].set_ylabel(r"$D_{\mathrm{perp}}$ (rad$^{2}$ s$^{-1}$)")
    axes[1, 2].set_ylabel(r"$D_{\mathrm{para}}$ (rad$^{2}$ s$^{-1}$)")

    top_handles = [
        Line2D([0], [0], color=BLUE, lw=1.05, label="Order 1, pilus"),
        Line2D([0], [0], color=ORANGE, lw=1.05, label="Order 2, pilus"),
        Line2D([0], [0], color=BLUE, lw=1.05, ls=(0, (0.8, 0.9)), label="Order 1, body"),
        Line2D([0], [0], color=ORANGE, lw=1.05, ls=(0, (0.8, 0.9)), label="Order 2, body"),
        Line2D([0], [0], color=BLACK, lw=0.95, ls="--", label="Linear theory"),
    ]
    axes[0, 0].legend(
        handles=top_handles, loc="upper left", ncol=2, fontsize=6.0,
        handlelength=1.35, columnspacing=0.55, labelspacing=0.22,
        borderaxespad=0.25, bbox_to_anchor=(0.0, 0.89),
    )
    lag_handles = [
        Line2D([0], [0], lw=0, label="Pilus thermalisation", **marker_style(BLUE, "o", size=4.0)),
        Line2D([0], [0], lw=0, label="Body-only noise", **marker_style(ORANGE, "s", size=4.0)),
        Line2D([0], [0], color=BLUE, lw=0.95, ls="--", label="Mobility prediction"),
        Line2D([0], [0], color=REF, lw=0.9, label="Reference level"),
    ]
    axes[1, 0].legend(
        handles=lag_handles, loc="lower left", fontsize=6.0,
        handlelength=1.45, labelspacing=0.20, borderaxespad=0.25,
        bbox_to_anchor=(0.0, 0.14),
    )
    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def main() -> None:
    qa_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else QA
    sync_ms = {
        "fig_stokes_sphere",
        "fig_brownian",
        "fig_convergence",
        "fig_capsule_orientation",
        "fig_motor",
        "fig_fdt",
        "fit_1p00A",
        "fig_pili_thermal_acceptance",
    }
    jobs = [
        ("fig_stokes_sphere", FIG / "fig_stokes_sphere", fig_stokes),
        ("fig_arrangement", FIG / "fig_arrangement", fig_arrangement),
        ("fig_brownian", FIG / "fig_brownian", fig_brownian),
        ("fig_convergence", FIG / "fig_convergence", fig_convergence),
        ("fig_capsule_orientation", FIG / "fig_capsule_orientation", fig_capsule),
        ("fig_motor", FIG / "fig_motor", fig_motor),
        ("fig_fdt", FIG / "fig_fdt", fig_fdt),
        ("fit_1p00A", ROOT / "output" / "chlamy_inverse" / "fit_1p00A", fig_inverse),
        ("fig_pili_thermal_acceptance", ROOT / "output" / "test_pb" / "fig_pili_thermal_acceptance", fig_thermal),
    ]

    qa_scripts = os.environ.get("SCIPILOT_SCRIPTS", "")
    if qa_scripts and Path(qa_scripts).is_dir():
        sys.path.insert(0, qa_scripts)
    try:
        from visual_qa import audit_layout, print_report
    except ImportError:
        audit_layout = print_report = None

    for name, path, builder in jobs:
        fig = builder()
        targets = [path.with_suffix(".pdf")]
        if name in sync_ms:
            targets.append(MS_FIG / f"{name}.pdf")
        save_cpc_figure(
            fig,
            targets,
            png_preview=qa_dir / f"{name}.png",
            grayscale_preview=qa_dir / f"{name}_gray.png",
        )
        print(f"== {name}  size_mm={[round(v * 25.4, 1) for v in fig.get_size_inches()]}")
        if audit_layout is not None and print_report is not None:
            print_report(audit_layout(fig))
        plt.close(fig)


if __name__ == "__main__":
    main()
