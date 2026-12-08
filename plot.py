"""Draw the exact scalar overhead and the two-share capacity bound."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.parent.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "pdf.fonttype": 42})
    n = list(range(9, 61, 3))
    fig, ax = plt.subplots(figsize=(6.15, 2.45), layout="constrained")
    ax.plot(n, [v - 3 for v in n], "--", color="#5c6472", lw=1.4, label="Two independent gates")
    ax.plot(n[1:], [v - 4 for v in n[1:]], ":", color="#5c6472", lw=1.3,
            label="Lower bound with a two-share cap (pair)")
    ax.plot(n, [6, *([9] * (len(n) - 1))], color="#b04a32", lw=1.8,
            marker="s", markevery=3, markersize=3.4, label="Transversal overlap, exact")
    ax.plot(n, [6, *([7] * (len(n) - 1))], color="#176b83", lw=1.8,
            marker="o", markevery=3, markersize=3.6, label="Pair overlap, exact")
    ax.set(xlabel="Participants, n", ylabel="Extra scalars above n", xlim=(8, 61), ylim=(4, 61),
           xticks=(9, 12, 24, 36, 48, 60), yticks=(10, 20, 30, 40, 50, 60))
    ax.spines[["right", "top"]].set_visible(False)
    ax.grid(axis="y", linewidth=0.5, color="#e3e6ec")
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", frameon=False, fontsize=8)
    fig.savefig(args.output, bbox_inches="tight", pad_inches=0.06)


if __name__ == "__main__":
    main()
