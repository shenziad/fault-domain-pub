"""Optimal twelve-person core for the three-edge path."""

import json
from pathlib import Path

from linear import RISTRETTO_ORDER
from path_integer_core import check_integer_path_core, embed_path_core


DATA = Path(__file__).with_name("results") / "path_three_edge.json"
ROWS = tuple(tuple(map(tuple, block)) for block in json.loads(DATA.read_text()))
TARGET = (0, 0, 1, 1, *(0,) * 9)
WIDTHS = (2, 2, 3, 3, 3, 3, 3, 3, 3, 2, 2, 3)


def three_edge_path_layout(model, *, p=RISTRETTO_ORDER, seed=71):
    """Use 32 core symbols and one per exterior holder."""
    return embed_path_core(model, ROWS, TARGET, p, seed)


def check_core():
    return check_integer_path_core(ROWS, TARGET, WIDTHS, 14)


if __name__ == "__main__":
    print(json.dumps(check_core(), indent=2))
