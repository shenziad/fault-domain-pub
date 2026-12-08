"""Draw the connected-family scalar bounds."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plt.rcParams.update({"font.size": 8, "pdf.fonttype": 42})
    figure, axes = plt.subplots(1, 2, figsize=(4.9, 2.1), sharey=True)
    for index, (ax, leaves) in enumerate(zip(axes, (3, 8), strict=True)):
        n = list(range(3 * (leaves + 1), 91, 3))
        exact = [i - leaves - 1 for i in n]
        low = [min(3 * leaves + 4, value) for value in exact]
        high = [min(5 * leaves + 5, value) for value in exact]
        ax.fill_between(n, low, high, color="#dbecee", alpha=0.9, label="Total optimum bounds")
        ax.plot(n, exact, ":", lw=1.25, color="#252b38", label="Two-symbol optimum")
        ax.plot(n, [5 * leaves + 5] * len(n), "--", lw=1.2, color="#a73c32", label="Localized construction")
        ax.set_title(f"{leaves} added domains", pad=4)
        ax.set_xlabel("Participants")
        ax.set_xticks((30, 60, 90))
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", lw=0.4, color="#dce0e0")
        ax.set_axisbelow(True)
        if index == 0:
            ax.set_ylabel("Extra symbols above $n$")
    handles, labels = axes[-1].get_legend_handles_labels()
    figure.legend(handles, labels, loc="upper center", ncol=3, frameon=False, fontsize=6.2,
                  handlelength=2, columnspacing=0.9)
    figure.subplots_adjust(left=0.13, right=0.98, bottom=0.24, top=0.76, wspace=0.22)
    figure.savefig(args.output, bbox_inches="tight", pad_inches=0.05)


if __name__ == "__main__":
    main()
