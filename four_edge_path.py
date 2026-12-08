"""Optimal 39-row core for a four-edge consistently directed path."""

import json
from pathlib import Path

from linear import RISTRETTO_ORDER, basis
from path_integer_core import check_integer_path_core, embed_path_core


DATA = Path(__file__).with_name("results") / "path_four_edge.json"
ROWS = tuple(tuple(map(tuple, block)) for block in json.loads(DATA.read_text()))
TARGET = (0, 0, 1, 1, *(0,) * 9)
WIDTHS = (2, 2, 3, 3, 3, 3, 2, 2, 3, 3, 3, 3, 2, 2, 3)
NORM_BOUND = 177


def four_edge_path_layout(model, *, p=RISTRETTO_ORDER, seed=71):
    """Keep 39 core rows and sample one primary row per exterior holder."""
    return embed_path_core(model, ROWS, TARGET, p, seed)


def check_core():
    report = check_integer_path_core(ROWS, TARGET, WIDTHS, NORM_BOUND)
    middle = len(basis((row[4:] for block in ROWS[6:9] for row in block), RISTRETTO_ORDER))
    anchors = len(basis((row[4:] for block in (ROWS[8], ROWS[11]) for row in block), RISTRETTO_ORDER))
    if middle != 4 or anchors != 3 or ROWS[8][0] != ROWS[11][0]:
        raise ValueError("the four-edge core has an incorrect middle interface")
    return {**report, "core_symbols": sum(WIDTHS), "middle_projected_rank": middle,
            "middle_anchor_mask_intersection": 1}


if __name__ == "__main__":
    print(json.dumps(check_core(), indent=2))
