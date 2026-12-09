"""Phase difference versus normalised planar forward speed.

Reads ``output/Chlamy-Planar-Phase/phase_sweep_summary.csv`` from
``run_planar_phase_sweep.m``.  The eight simulated phases are
0, pi/4, ..., 7*pi/4.  The synchronous point is drawn again at 2*pi
so the periodic curve closes.  The vertical axis is U(dphi) / U(0),
the body-frame +X mean over the last three of five beats.

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-26
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "post_processing"))

from cpc_style import (  # noqa: E402
    BLUE,
    MM,
    VERMILION,
    W90,
    apply_cpc_style,
    polish_ax,
    reference_line,
    save_cpc_figure,
)

SUMMARY = ROOT / "output" / "Chlamy-Planar-Phase" / "phase_sweep_summary.csv"
FIGURE = ROOT / "output" / "Chlamy-Planar-Phase" / "figures" / "phase_forward_speed"
PHASES = np.arange(8, dtype=float) / 4.0


def load_summary(path: Path) -> pd.DataFrame:
    """Load the sweep table and check that it is the eight-point grid."""
    if not path.is_file():
        raise FileNotFoundError(
            f"Sweep table not found: {path}. Run run_planar_phase_sweep.m first."
        )
    table = pd.read_csv(path)
    required = {"dphi_over_pi", "U_norm", "transient_flag", "clearance_flag"}
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"Sweep table is missing columns: {sorted(missing)}")
    if len(table) != 8:
        raise ValueError(f"Expected 8 phases, found {len(table)} rows in {path}.")
    ordered = table.sort_values("dphi_over_pi").reset_index(drop=True)
    if not np.allclose(ordered["dphi_over_pi"].to_numpy(), PHASES, atol=1e-6):
        raise ValueError("dphi/pi is not 0, 0.25, ..., 1.75.")
    if not np.isfinite(ordered["U_norm"]).all():
        raise ValueError("U_norm contains a non-finite value.")
    if abs(float(ordered.loc[0, "U_norm"]) - 1.0) > 1e-6:
        raise ValueError("U_norm at dphi = 0 is not 1.")
    return ordered


def with_period_closure(table: pd.DataFrame) -> pd.DataFrame:
    """Repeat the synchronous point at dphi/pi = 2."""
    closure = table.iloc[[0]].copy()
    closure["dphi_over_pi"] = 2.0
    return pd.concat([table, closure], ignore_index=True)


def plot_phase_speed(table: pd.DataFrame) -> plt.Figure:
    """Draw one closed phase curve at 90 mm column width.

    Greek symbols use the Arial italic mathtext set up by ``apply_cpc_style``.
    """
    curve = with_period_closure(table)
    phase = curve["dphi_over_pi"].to_numpy(dtype=float)
    speed = curve["U_norm"].to_numpy(dtype=float)
    flagged = (curve["transient_flag"].to_numpy(dtype=float) != 0) | (
        curve["clearance_flag"].to_numpy(dtype=float) != 0
    )

    apply_cpc_style()
    fig, ax = plt.subplots(figsize=(W90, 68 * MM), layout="constrained")
    reference_line(ax, 1.0)
    ax.plot(phase, speed, color=BLUE, lw=0.9, zorder=2)
    ax.plot(
        phase,
        speed,
        linestyle="none",
        marker="o",
        ms=3.6,
        color=BLUE,
        zorder=3,
    )
    if flagged.any():
        ax.plot(
            phase[flagged],
            speed[flagged],
            linestyle="none",
            marker="o",
            ms=4.4,
            markerfacecolor="white",
            markeredgecolor=VERMILION,
            markeredgewidth=0.7,
            zorder=4,
            label="Clearance or transient flag",
        )
        ax.legend(
            loc="upper center",
            bbox_to_anchor=(0.5, -0.22),
            frameon=False,
            borderaxespad=0.0,
            handlelength=1.6,
        )
    ax.set_xlabel(r"Phase difference $\Delta\varphi\,/\,\pi$")
    ax.set_ylabel(r"Normalized forward speed $U/U_{0}$")
    polish_ax(ax)
    ax.set_xlim(-0.08, 2.08)
    ax.set_xticks([0, 0.5, 1, 1.5, 2])
    ax.set_xticks([0.25, 0.75, 1.25, 1.75], minor=True)
    # Zero is a meaningful speed, so the axis includes it.  A negative
    # speed still extends the lower limit past the data.
    low = min(0.0, float(speed.min()))
    high = max(1.0, float(speed.max()))
    pad = 0.08 * (high - low)
    bottom = 0.0 if low == 0.0 else low - pad
    ax.set_ylim(bottom, high + pad)
    return fig


def main() -> None:
    """Plot the sweep summary to PDF and 600 dpi PNG."""
    table = load_summary(SUMMARY)
    fig = plot_phase_speed(table)
    save_cpc_figure(fig, [FIGURE.with_suffix(".pdf"), FIGURE.with_suffix(".png")])
    plt.close(fig)
    print(f"Wrote {FIGURE.with_suffix('.pdf')}")
    print(f"Wrote {FIGURE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
