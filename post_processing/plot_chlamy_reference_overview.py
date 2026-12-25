"""Free-swim comparisons for the bacterial helix and two Chlamydomonas gaits.

Top row: sphere-plus-helix speed against Higdon, as digitized by Phan-Thien,
Tran-Cong and Ramia (1987). Bottom row: Hu et al. (2026) and Gutierrez et al.
(2025) at the retained regularisation.

Author: Lucien (lucien-6@qq.com)
Created: 2026-12-18
Updated: 2026-12-18
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(Path(__file__).resolve().parent))

from cpc_style import (  # noqa: E402
    BAND,
    BLUE,
    CHARCOAL,
    GREY,
    NAVY,
    ORANGE,
    REF,
    VERMILION,
    W170,
    apply_cpc_style,
    marker_style,
    polish_ax,
    save_cpc_figure,
)

MM = 1.0 / 25.4


def _higdon(ax_speed: plt.Axes, ax_err: plt.Axes, table: pd.DataFrame) -> None:
    series = (
        (5.0, NAVY, BLUE, "o", "s"),
        (10.0, VERMILION, ORANGE, "D", "^"),
    )
    for length, ref_color, bac_color, mk_ours, mk_ref in series:
        part = table[table["L_over_a"] == length].sort_values("N_lambda")
        ax_speed.plot(
            part["N_lambda"], part["U_over_V_rss"],
            color=bac_color, lw=1.05, ls="-", zorder=2,
            **marker_style(bac_color, mk_ours, size=3.8),
        )
        ax_speed.plot(
            part["N_lambda"], part["U_over_V_ref"],
            color=ref_color, lw=0.95, ls="--", zorder=4,
            **marker_style(ref_color, mk_ref, size=4.0, hollow=True),
        )
        ax_err.plot(
            part["N_lambda"], 100.0 * part["rel_to_ref"],
            color=bac_color, lw=1.05, ls="-", zorder=3,
            **marker_style(bac_color, mk_ours, size=3.8),
        )
    ax_speed.set_xlim(0.8, 3.2)
    ax_speed.set_ylim(0.0, 0.10)
    ax_speed.set_xticks([1, 1.5, 2, 2.5, 3])
    ax_speed.set_xlabel(r"Number of waves, $N_{\lambda}$")
    ax_speed.set_ylabel(r"Swimming speed, $U/V$")
    ax_speed.legend(
        handles=[
            Line2D([0], [0], color=NAVY, lw=0.95, ls="--", label=r"Phan-Thien et al., $L/a = 5$",
                   **marker_style(NAVY, "s", size=4.0, hollow=True)),
            Line2D([0], [0], color=BLUE, lw=1.05, ls="-", label=r"BacEHD, $L/a = 5$",
                   **marker_style(BLUE, "o", size=3.8)),
            Line2D([0], [0], color=VERMILION, lw=0.95, ls="--", label=r"Phan-Thien et al., $L/a = 10$",
                   **marker_style(VERMILION, "^", size=4.0, hollow=True)),
            Line2D([0], [0], color=ORANGE, lw=1.05, ls="-", label=r"BacEHD, $L/a = 10$",
                   **marker_style(ORANGE, "D", size=3.8)),
        ],
        loc="lower right", fontsize=5.8, handlelength=1.8,
    )
    polish_ax(ax_speed, x_margin=None, y_margin=None)

    ax_err.axhspan(-2.0, 2.0, color=BAND, alpha=0.85, zorder=0)
    ax_err.axhline(0.0, color=REF, lw=0.65, zorder=1)
    ax_err.text(3.15, -1.78, "±2% band", fontsize=5.8, color=GREY, ha="right", va="bottom", zorder=2)
    ax_err.set_xlim(0.8, 3.2)
    ax_err.set_ylim(-2.5, 5.5)
    ax_err.set_xticks([1, 1.5, 2, 2.5, 3])
    ax_err.set_xlabel(r"Number of waves, $N_{\lambda}$")
    ax_err.set_ylabel(r"$(U_{\mathrm{BacEHD}}-U_{\mathrm{ref}})\,/\,U_{\mathrm{ref}}$ (%)")
    ax_err.legend(
        handles=[
            Line2D([0], [0], color=BLUE, lw=1.05, label=r"$L/a = 5$",
                   **marker_style(BLUE, "o", size=3.8)),
            Line2D([0], [0], color=ORANGE, lw=1.05, label=r"$L/a = 10$",
                   **marker_style(ORANGE, "D", size=3.8)),
        ],
        loc="upper right", fontsize=6.2,
    )
    polish_ax(ax_err, x_margin=None, y_margin=None)


def _chlamy(ax_hu: plt.Axes, ax_g: plt.Axes, hu: pd.DataFrame, series: pd.DataFrame) -> None:
    water = series[series["cell"] == "1p00A"]
    ficoll = series[series["cell"] == "2p6B"]

    ax_hu.axhline(0.0, color=REF, lw=0.6, zorder=0)
    ax_hu.plot(hu["t_over_T"], hu["U_bacehd"], color=ORANGE, lw=1.15, ls="-", zorder=2)
    ax_hu.plot(hu["t_over_T"], hu["U_hu"], color=CHARCOAL, lw=1.05, ls="--", zorder=3)
    ax_hu.set_xlim(0.0, 1.0)
    ax_hu.set_xlabel(r"Phase, $t/T$")
    ax_hu.set_ylabel(r"Forward speed, $U_b/U_0$")
    ax_hu.legend(
        handles=[
            Line2D([0], [0], color=CHARCOAL, lw=1.05, ls="--", label="Hu et al."),
            Line2D([0], [0], color=ORANGE, lw=1.15, ls="-", label="BacEHD"),
        ],
        loc="upper right", fontsize=6.2,
    )
    polish_ax(ax_hu, x_margin=0.0, y_margin=0.08)

    ax_g.axhline(0.0, color=REF, lw=0.6, zorder=0)
    dash = (0, (3.0, 1.4))
    series_style = (
        (water, NAVY, "Gutierrez, 1.00 cP", BLUE, "BacEHD, 1.00 cP"),
        (ficoll, VERMILION, "Gutierrez, 2.61 cP", ORANGE, "BacEHD, 2.61 cP"),
    )
    handles = []
    for frame, ref_color, ref_label, bac_color, bac_label in series_style:
        ax_g.plot(frame["t_over_T"], frame["U_bacehd"], color=bac_color, lw=1.25, ls="-", zorder=2)
        ax_g.plot(frame["t_over_T"], frame["U_G"], color=ref_color, lw=1.05, ls=dash, zorder=4)
        handles.append(Line2D([0], [0], color=ref_color, lw=1.05, ls=dash, label=ref_label))
        handles.append(Line2D([0], [0], color=bac_color, lw=1.25, ls="-", label=bac_label))
    ax_g.set_xlim(0.0, 1.0)
    ax_g.set_xlabel(r"Phase, $t/T$")
    ax_g.set_ylabel("Anterior speed, lengths / beat")
    polish_ax(ax_g, x_margin=0.0, y_margin=0.08)
    y_ticks = [tick for tick in ax_g.get_yticks() if tick < 1.5]
    ax_g.set_ylim(ax_g.get_ylim()[0], 1.5)
    ax_g.set_yticks(y_ticks)
    ax_g.legend(
        handles=handles,
        loc="upper left",
        fontsize=6.0,
        handlelength=2.2,
        labelspacing=0.28,
    )


def _panel_labels(fig: plt.Figure, axes) -> None:
    """Bottom of each letter on the top spine; left edge on the y-label's left."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    for ax, letter in zip(axes.ravel(), "abcd"):
        label_box = ax.yaxis.label.get_window_extent(renderer)
        label_box = label_box.transformed(fig.transFigure.inverted())
        frame = ax.get_position()
        fig.text(
            label_box.x0,
            frame.y1,
            f"({letter})",
            fontsize=8.5,
            fontweight="bold",
            fontfamily="Arial",
            color=CHARCOAL,
            ha="left",
            va="bottom",
            zorder=10,
        )


def main() -> None:
    apply_cpc_style()
    out_dir = ROOT / "output" / "cpc_checks"
    higdon = pd.read_csv(out_dir / "higdon_helix_body.csv")
    hu = pd.read_csv(out_dir / "hu_chlamy.csv")
    gutierrez = pd.read_csv(out_dir / "gutierrez_eps06.csv")

    fig, axes = plt.subplots(2, 2, figsize=(W170, 118 * MM))
    _higdon(axes[0, 0], axes[0, 1], higdon)
    _chlamy(axes[1, 0], axes[1, 1], hu, gutierrez)
    fig.subplots_adjust(left=0.09, right=0.988, bottom=0.08, top=0.94, hspace=0.30, wspace=0.24)
    _panel_labels(fig, axes)
    ms_fig = ROOT / "manuscript" / "figures"
    save_cpc_figure(
        fig,
        [out_dir / "fig_chlamy_reference_overview.pdf", ms_fig / "fig_coupled_reference_benchmarks.pdf"],
        png_preview=out_dir / "fig_chlamy_reference_overview.png",
        grayscale_preview=out_dir / "fig_chlamy_reference_overview_gray.png",
        preview_dpi=200,
    )
    plt.close(fig)


if __name__ == "__main__":
    main()
