#!/usr/bin/env python3
"""Render the standalone BICS Figure 9C proposal as vector PDF and 450 dpi PNG.

From the repository root, with Python 3 and Matplotlib installed:
    python tools/plot_ribosome_figure9c.py --outdir figures

Bounds are recomputed using compare_ribosome_stage_information.py. Both
readouts use the same stage-constrained family and equally weighted tRNA
classes at codon recognition. The intervals are sensitivity ranges.
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MultipleLocator

from compare_ribosome_stage_information import DATA, analyze


def render(outdir, manuscript_style=False):
    values = {name: analyze(*inputs) for name, inputs in DATA.items()}
    outdir.mkdir(parents=True, exist_ok=True)

    with plt.rc_context({
        "font.family": "DejaVu Sans",
        "pdf.fonttype": 42,
        "text.color": "#192C3D",
        "axes.labelcolor": "#192C3D",
        "xtick.color": "#394D60",
    }):
        # Preserve the original plotting width and its 12-point right margin.
        content_width = 6.8
        width = content_width + 12 / 72
        scale = content_width / width
        fig = plt.figure(figsize=(width, 3.10 if manuscript_style else 3.45), facecolor="white")
        ax = fig.add_axes([.225 * scale, .265, .57 * scale, .48])
        ax.set(xlim=(0, 1), ylim=(.13, 4.78), yticks=[])
        ax.xaxis.set_major_locator(MultipleLocator(.2))
        ax.xaxis.set_major_formatter(
            FuncFormatter(lambda x, _: f"{x:.1f}".rstrip("0").rstrip("."))
        )
        ax.tick_params(axis="x", labelsize=9, length=4, width=.8, pad=4)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#DCE5ED", lw=.8)
        for side in ("left", "right", "top"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#7D8F9F")

        def row_text(x, y, label, **style):
            return ax.text(x, y, label, transform=ax.get_yaxis_transform(),
                           clip_on=False, va="center", **style)

        def figure_text(x, y, label, **style):
            return fig.text(x * scale, y, label, **style)

        ax.hlines(2.48, 0, 1, color="#DCE5ED", lw=.7)
        row_text(-.37, 4.71, "Final accept/reject alone", weight="bold", fontsize=10)
        row_text(-.37, 2.08, "Extra information from recording proofreading",
                 weight="bold", fontsize=10)
        row_text(1.36, 4.71, "Sensitivity range", weight="bold", fontsize=8.5,
                 ha="right", color="#394D60")

        groups = (("final_bits", (4, 3.23)), ("added_bits", (1.39, .62)))
        for metric, positions in groups:
            for case, y, color in zip(("WT", "rpsD"), positions, ("#4B88B3", "#103D66")):
                lo, hi = values[case][metric]
                ax.hlines(y, lo, hi, color=color, lw=3.2)
                ax.vlines([lo, hi], y - .13, y + .13, color=color, lw=1.35)
                row_text(-.04, y, "Wild type" if case == "WT" else r"$\it{rpsD}$",
                         ha="right", fontsize=9.5)
                row_text(1.36, y, f"{lo:.3f}–{hi:.3f}", ha="right", fontsize=9.5,
                         color=color)

        figure_text(.025, .94, "C", fontsize=10.5 if manuscript_style else 15, weight="bold", va="top")
        figure_text(.12, .94, "Information from the ribosomal selection readouts",
                    fontsize=10.5 if manuscript_style else 13,
                    weight="normal" if manuscript_style else "bold", va="top")
        figure_text(.12, .86, "How well the readouts distinguish cognate from near-cognate tRNA",
                    fontsize=9.5, va="top", color="#394D60")
        figure_text(.51, .125, "Information about tRNA identity (bits per codon-recognition encounter)",
                    ha="center", fontsize=9.5)
        figure_text(.02, .041, "Extra information is the gain beyond knowing whether the tRNA passed initial selection.",
                    fontsize=8.3, color="#394D60")
        fig.savefig(outdir / "BICS-Figure-9C.pdf", metadata={
            "Title": "BICS Figure 9C | Information from ribosomal selection readouts"
        })
        fig.savefig(outdir / "BICS-Figure-9C.png", dpi=450)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("."))
    parser.add_argument("--manuscript-style", action="store_true",
                        help="Use compact spacing and match the label and title scale of panels A and B.")
    args = parser.parse_args()
    render(args.outdir, manuscript_style=args.manuscript_style)


if __name__ == "__main__":
    main()
