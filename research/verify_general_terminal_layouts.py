"""Exhaustive small-layout checks for the general terminal-leaf construction."""

import argparse
import json
from pathlib import Path

from connected import certify_layout
from connected_separation import rootward_layout
from topology import Overlaps


PRIME = 2**61 - 1


def check(arcs, leaves):
    sites = len(arcs) + 1
    model = Overlaps(3 * sites + 6, arcs)
    scheme = rootward_layout(model, leaves, p=PRIME)
    sizes = tuple(len(rows) for rows in scheme.rows)
    root, = model.touched - {u for u, _ in arcs}
    for site in range(model.n // 3):
        wanted = (2, 2, 3) if site == root or site in leaves else (
            (3, 3, 3) if site in model.touched else (1, 1, 1)
        )
        if sizes[3 * site:3 * site + 3] != wanted:
            raise ValueError(f"wrong widths at site {site}")
    if sum(sizes) != model.n + 6 * sites - 2 - 2 * len(leaves):
        raise ValueError("wrong total storage")
    return {"arcs": arcs, "discounted_leaves": leaves, "participants": model.n,
            **certify_layout(scheme, model.domains, check_fives=True)}


def report():
    return {"prime": str(PRIME), "complete_off_tree_sites": 2,
            "six_edge_path": check(tuple((i, i+1) for i in range(6)), (0,)),
            "three_leaves_at_multiple_depths": check(
                ((1, 0), (2, 0), (3, 1), (4, 1), (5, 2), (6, 3), (7, 4), (8, 5), (9, 8)),
                (6, 7, 9))}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    arguments = parser.parse_args()
    text = json.dumps(report(), indent=2) + "\n"
    if arguments.output is None:
        print(text, end="")
    else:
        arguments.output.write_text(text)
