"""Render Figure 4 from the verified Table 1 and Table 2 CSVs."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=Path("artifacts/03_msn2_reporters"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with (args.tables / "table_4_msn2_information.csv").open() as stream:
        primary = list(csv.DictReader(stream))
    with (args.tables / "table_5_msn2_pairing.csv").open() as stream:
        pairing = list(csv.DictReader(stream))
    assert len(primary) == 3 and len(pairing) == 4
    assert [r["comparison"].split("|", 1)[0] for r in primary] == ["1x", "1x", "2x"]
    assert [(r["pairing_sustained_retained"], r["pairing_pulsed_retained"]) for r in pairing] == [
        ("0", "0"), ("1", "0"), ("0", "1"), ("1", "1")]
    paired = [float(r["observed_paired_information_bits"]) for r in primary]
    intervals = [(float(r["information_min_bits"]), float(r["information_max_bits"]))
                 for r in primary + pairing]
    positions = [7.1, 6.1, 5.1, 3.3, 2.3, 1.3, .3]
    labels = ["1 copy: 100 nM vs 3 µM", "1 copy: 175 nM vs 7 pulses", "2 copies: 7 vs 8 pulses",
              "Neither condition paired", "Sustained condition paired",
              "Seven-pulse condition paired", "Both conditions paired"]
    fig, ax = plt.subplots(figsize=(8.0, 4.65))
    ax.hlines(positions, [lo for lo, _ in intervals], [hi for _, hi in intervals],
              color="#1769a2", linewidth=4, zorder=2)
    ax.scatter(paired + [paired[1]] * 4, positions, s=31, color="#323232",
               edgecolor="white", linewidth=.5, zorder=3, clip_on=False)
    ax.set(yticks=positions, yticklabels=labels, ylim=(-.13, 7.7), xlim=(0, 1.0),
           xlabel="Mutual information (bits)")
    ax.axhline(4.2, color="#cccccc", lw=.9)
    ax.tick_params(axis="y", length=0, pad=7)
    ax.grid(axis="x", color="#e5e5e5")
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[Line2D([0], [0], color="#1769a2", lw=4, label="Compatible range"),
                       Line2D([0], [0], color="#323232", marker="o", linestyle="none",
                              label="Observed paired response")],
              loc="upper center", bbox_to_anchor=(.5, 1.13), frameon=False, ncol=2)
    fig.tight_layout()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=256)


if __name__ == "__main__":
    main()
