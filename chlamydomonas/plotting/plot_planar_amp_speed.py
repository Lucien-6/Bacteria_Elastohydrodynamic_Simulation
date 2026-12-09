"""Amplitude ratio versus normalised planar forward speed.

Reads ``output/Chlamy-Planar-AmpRatio/amp_ratio_summary.csv`` from
``run_planar_amp_sweep.m``.  The +Y amplitude stays at 1 and the -Y
amplitude is 1/ratio.  The nine ratios are 1, 1.5, ..., 5.  The vertical
axis is U(ratio) / U(1), the body-frame +X mean over the last three of
five beats.

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-27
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

SUMMARY = ROOT / "output" / "Chlamy-Planar-AmpRatio" / "amp_ratio_summary.csv"
FIGURE = ROOT / "output" / "Chlamy-Planar-AmpRatio" / "figures" / "amp_ratio_forward_speed"
RATIOS = np.arange(1.0, 5.0 + 1e-9, 0.5)


def load_summary(path: Path) -> pd.DataFrame:
    """Load the nine amplitude ratios from 1 to 5."""
    if not path.is_file():
        raise FileNotFoundError(
            f"Sweep table not found: {path}. Run run_planar_amp_sweep.m first."
        )
    table = pd.read_csv(path)
    required = {
        "amp_ratio",
        "alpha_1",
        "alpha_2",
        "U_norm",
        "transient_flag",
        "clearance_flag",
    }
    missing = required.difference(table.columns)
    if missing:
        raise ValueError(f"Sweep table is missing columns: {sorted(missing)}")
    if len(table) != len(RATIOS):
        raise ValueError(
            f"Expected {len(RATIOS)} ratios, found {len(table)} rows in {path}."
        )
    ordered = table.sort_values("amp_ratio").reset_index(drop=True)
    if not np.allclose(ordered["amp_ratio"].to_numpy(), RATIOS, atol=1e-6):
        raise ValueError("amp_ratio is not 1, 1.5, ..., 5.")
    if not np.isfinite(float(ordered.loc[0, "U_norm"])):
        raise ValueError("U_norm at ratio = 1 is missing.")
    if abs(float(ordered.loc[0, "U_norm"]) - 1.0) > 1e-6:
        raise ValueError("U_norm at ratio = 1 is not 1.")
    if not np.allclose(ordered["alpha_1"].to_numpy(), 1.0, atol=1e-6, equal_nan=True):
        raise ValueError("alpha_1 is not 1.")
    implied = ordered["alpha_1"] / ordered["alpha_2"]
    if not np.allclose(implied.to_numpy(), ordered["amp_ratio"].to_numpy(), atol=1e-6, equal_nan=True):
        raise ValueError("alpha_1/alpha_2 does not match amp_ratio.")
    return ordered


def plot_amp_speed(table: pd.DataFrame) -> plt.Figure:
    """Draw the amplitude curve at 90 mm column width.

    Greek symbols use the Arial italic mathtext set up by ``apply_cpc_style``.
    """
    amp_ratio = table["amp_ratio"].to_numpy(dtype=float)
    speed = table["U_norm"].to_numpy(dtype=float)
    flagged = (table["transient_flag"].to_numpy(dtype=float) != 0) | (
        table["clearance_flag"].to_numpy(dtype=float) != 0
    )
    flagged = flagged & np.isfinite(speed)

    apply_cpc_style()
    fig, ax = plt.subplots(figsize=(W90, 68 * MM), layout="constrained")
    reference_line(ax, 1.0)
    ax.plot(amp_ratio, speed, color=BLUE, lw=0.9, zorder=2)
    ax.plot(
        amp_ratio,
        speed,
        linestyle="none",
        marker="o",
        ms=3.6,
        color=BLUE,
        zorder=3,
    )
    if flagged.any():
        ax.plot(
            amp_ratio[flagged],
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
    ax.set_xlabel(r"Amplitude ratio $\alpha_1/\alpha_2$")
    ax.set_ylabel(r"Normalized forward speed $U/U_{0}$")
    polish_ax(ax)
    ax.set_xlim(0.8, 5.2)
    ax.set_xticks([1, 2, 3, 4, 5])
    ax.set_xticks([1.5, 2.5, 3.5, 4.5], minor=True)
    finite = speed[np.isfinite(speed)]
    low = min(0.0, float(finite.min()))
    high = max(1.0, float(finite.max()))
    pad = 0.08 * (high - low)
    bottom = 0.0 if low == 0.0 else low - pad
    ax.set_ylim(bottom, high + pad)
    return fig


def main() -> None:
    """Plot the sweep summary to PDF and 600 dpi PNG."""
    table = load_summary(SUMMARY)
    fig = plot_amp_speed(table)
    save_cpc_figure(fig, [FIGURE.with_suffix(".pdf"), FIGURE.with_suffix(".png")])
    plt.close(fig)
    print(f"Wrote {FIGURE.with_suffix('.pdf')}")
    print(f"Wrote {FIGURE.with_suffix('.png')}")


if __name__ == "__main__":
    main()
