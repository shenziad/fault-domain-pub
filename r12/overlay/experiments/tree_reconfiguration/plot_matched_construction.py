"""Plot the proof bounds and concrete layout costs from a completed construction run."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator


MARKS = (
    ("proven_lower_bound", "Proven lower bound", "<", "#29466a", 0.10),
    ("constructive_upper_bound", "Constructive upper bound", "s", "#b8681d", 0.10),
    ("instantiated_layout_symbols", "Instantiated layout", "o", "#167a72", -0.15),
)


def plot(data, output):
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "font.size": 9})
    cases = data["instances"]
    fig, axes = plt.subplots(1, len(cases), figsize=(10.5, 3.85), sharey=True, squeeze=False)
    for ax, case in zip(axes[0], cases, strict=True):
        trees = case["trees"]
        floor = min(tree["proven_lower_bound"] for tree in trees.values())
        ceiling = max(tree["constructive_upper_bound"] for tree in trees.values())
        pad = (ceiling - floor) * 0.12
        ax.set_xlim(floor - pad, ceiling + pad)
        ax.set_ylim(-0.47, 1.48)
        ax.set_title(
            f"{case['matched_controls']['participants']} signers\n"
            f"Layout gap {case['instantiated_layout_gap']}\n"
            f"Proven optimum gap ≥ {case['proved_optimum_gap_lower_bound']}",
            fontsize=10, linespacing=1.32, pad=13,
        )
        for y, side in ((1, "high"), (0, "low")):
            tree = trees[side]
            ax.hlines(y + 0.10, tree["proven_lower_bound"], tree["constructive_upper_bound"],
                      color="#bac2cc", linewidth=2.4)
            for field, _, marker, color, offset in MARKS:
                value = tree[field]
                ax.plot(value, y + offset, marker=marker, markersize=6.5, linestyle="none",
                        color=color, markeredgewidth=1.25, markerfacecolor="white" if marker == "s" else color)
                ax.text(value, y + (0.29 if offset > 0 else -0.34), str(value),
                        ha="center", va="center", color=color, fontsize=8)
        ax.xaxis.set_major_locator(MaxNLocator(nbins=4, integer=True))
        ax.grid(axis="x", linewidth=0.55, color="#dde2e8")
        ax.set_axisbelow(True)
        ax.set_yticks([0, 1], ["Low side", "High side"])
        ax.tick_params(axis="y", length=0, pad=6)
        ax.tick_params(axis="x", length=3, color="#98a4b2")
        for name in ("top", "right", "left"):
            ax.spines[name].set_visible(False)
        ax.spines["bottom"].set_color("#bac2cc")
    fig.subplots_adjust(left=0.088, right=0.984, bottom=0.28, top=0.73, wspace=0.20)
    fig.supxlabel("Stored field symbols per scalar key", y=0.16, fontsize=10)
    handles = [Line2D([], [], marker=marker, markersize=6, color=color, linestyle="none",
                      markerfacecolor="white" if marker == "s" else color, label=label)
               for _, label, marker, color, _ in MARKS]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.015), ncol=3, frameon=False)
    fig.savefig(output)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(json.loads(args.summary.read_text()), args.output)
