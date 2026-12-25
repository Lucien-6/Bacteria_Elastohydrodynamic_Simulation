"""Root-gap sensitivity figures for the capsule and Chlamydomonas sweeps.

Reads ``output/root_gap/root_gap_resistance.csv`` and
``output/root_gap/root_gap_chlamy.csv`` and writes a 170 mm CPC figure.

Author: Lucien (lucien-6@qq.com)
Created: 2026-12-19
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cpc_style import (  # noqa: E402
    BLACK,
    BLUE,
    GREEN,
    GREY,
    MM,
    ORANGE,
    VERMILION,
    W170,
    add_panel_labels,
    apply_cpc_style,
    marker_style,
    polish_ax,
    save_cpc_figure,
)

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "output" / "root_gap"
FIG_OUT = DATA / "figures"
MS_FIG = ROOT / "manuscript" / "figures"
FACTOR_DEFAULT = 0.5


def _rel_pct(values: pd.Series, baseline: float) -> np.ndarray:
    return 100.0 * (values.to_numpy(dtype=float) / baseline - 1.0)


def fig_root_gap_sensitivity(resistance: pd.DataFrame, chlamy: pd.DataFrame) -> plt.Figure:
    """Three-panel root-gap sensitivity at the current default factor 0.5."""
    apply_cpc_style()
    fig, axes = plt.subplots(
        1, 3, figsize=(W170, 70 * MM), layout="constrained",
        gridspec_kw={"width_ratios": (1.02, 1.08, 1.08)},
    )

    ax0 = axes[0]
    adaptive = resistance[
        (resistance["arrangement"] == "one") & (resistance["series"] == "adaptive")
    ].sort_values("N_body")
    frozen = resistance[
        (resistance["arrangement"] == "one") & (resistance["series"] == "frozen")
    ].sort_values("N_body")
    ax0.plot(
        frozen["N_body"], frozen["V_sink_um_s"], color=ORANGE, lw=1.05, ls="--",
        label=r"Gap frozen at $N_{\mathrm{body}}=300$", zorder=3,
        **marker_style(ORANGE, "s", size=5.0, hollow=True),
    )
    ax0.plot(
        adaptive["N_body"], adaptive["V_sink_um_s"], color=BLUE, lw=1.15,
        label="Adaptive gap", zorder=4, **marker_style(BLUE, "o", size=3.8),
    )
    ax0.axvline(300, color=GREY, lw=0.65, ls=":", zorder=1)
    ax0.text(
        0.96, 0.42,
        "max $|\\Delta V|/V = 0.013\\%$\n($N_{\\mathrm{body}} = 300$ ref.)",
        transform=ax0.transAxes, ha="right", va="center",
        fontsize=6.0, color=GREY,
    )
    ax0.set_xlabel(r"$N_{\mathrm{body}}$")
    ax0.set_ylabel("Sinking speed (µm/s)")
    ax0.set_xticks([200, 400, 600, 800, 1000])
    ax0.legend(loc="best", fontsize=6.2, handlelength=1.5)
    polish_ax(ax0)

    ax1 = axes[1]
    for arrangement, color, marker, label in (
        ("one", BLUE, "o", "One filament"),
        ("hemi4", VERMILION, "s", "Four filaments"),
    ):
        sub = resistance[
            (resistance["arrangement"] == arrangement) & (resistance["series"] == "factor")
        ].sort_values("root_gap_factor")
        base = float(sub.loc[np.isclose(sub["root_gap_factor"], FACTOR_DEFAULT), "V_sink_um_s"].iloc[0])
        ax1.plot(
            sub["root_gap_factor"], _rel_pct(sub["V_sink_um_s"], base),
            color=color, lw=1.15, label=label, **marker_style(color, marker, size=4.2),
        )
    ax1.axhline(0.0, color=GREY, lw=0.7, ls=":")
    ax1.set_xlabel(r"Root-gap factor $f_{\mathrm{gap}}$")
    ax1.set_ylabel(r"$\Delta V_{\mathrm{sink}}/V_{\mathrm{sink}}$ relative to $f_{\mathrm{gap}}=0.5$ (%)")
    ax1.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9])
    ax1.legend(loc="best", fontsize=6.2, handlelength=1.5)
    polish_ax(ax1)

    ax2 = axes[2]
    ch = chlamy.sort_values("root_gap_factor")
    ax2.plot(
        ch["root_gap_factor"], 100.0 * ch["U_rel"], color=BLUE, lw=1.15,
        label="Forward speed", **marker_style(BLUE, "o", size=4.2),
    )
    ax2.plot(
        ch["root_gap_factor"], 100.0 * ch["spin_rel"], color=GREEN, lw=1.15,
        label="Axial spin", **marker_style(GREEN, "^", size=4.2),
    )
    ax2.axhline(0.0, color=GREY, lw=0.7, ls=":")
    ax2.set_xlabel(r"Root-gap factor $f_{\mathrm{gap}}$")
    ax2.set_ylabel(r"Relative change from $f_{\mathrm{gap}}=0.5$ (%)")
    ax2.set_xticks([0.1, 0.3, 0.5, 0.7, 0.9])
    ax2.legend(loc="best", fontsize=6.2, handlelength=1.5)
    polish_ax(ax2)

    add_panel_labels(fig, axes=axes, dx_pt=-10.0, dy_pt=3.0)
    return fig


def main() -> None:
    resistance = pd.read_csv(DATA / "root_gap_resistance.csv")
    chlamy = pd.read_csv(DATA / "root_gap_chlamy.csv")
    fig = fig_root_gap_sensitivity(resistance, chlamy)
    FIG_OUT.mkdir(parents=True, exist_ok=True)
    save_cpc_figure(
        fig,
        [FIG_OUT / "fig_root_gap_sensitivity.pdf", MS_FIG / "fig_root_gap_sensitivity.pdf"],
        png_preview=FIG_OUT / "fig_root_gap_sensitivity.png",
        grayscale_preview=FIG_OUT / "fig_root_gap_sensitivity_gray.png",
    )
    plt.close(fig)


if __name__ == "__main__":
    main()
