"""Check the fixed repeated mask pattern before choosing primary lifts."""

import argparse
from collections import Counter
from itertools import combinations
import json
from pathlib import Path

from verify_five_edge_path import saturated_four_core
from verify_r5_foundations import ROOT, expected_primary_dimension, integer_rank, path_domains


def combination(*components):
    return tuple(sum(coefficient*value for coefficient, value in zip(
        (weight for weight, _ in components), column, strict=True))
        for column in zip(*(row for _, row in components), strict=True))


def units(size):
    return tuple(tuple(int(i == j) for j in range(size)) for i in range(size))


def forms(root, edges):
    """Assign formal primary points and integer masks in independent coordinates."""
    added = edges - 4
    primary_axes = units(4 + added)
    mask_axes = units(9 + added)
    d = primary_axes[0]
    x, y, r, u, s, v = mask_axes[:6]
    w = combination((1,x),(2,y),(1,r),(1,s),(-1,v))
    m = combination((1,x),(1,y))
    rows = saturated_four_core(root)
    primary = [(*block[0][:4], *(0,)*added) for block in rows]
    masks = [tuple((*row[4:], *(0,)*added) for row in block[1:]) for block in rows]
    for stage in range(0, added, 2):
        t = mask_axes[9+stage]
        heavy = primary_axes[4+stage]
        primary = [combination((1,d),(2,heavy)), combination((1,d),(3,heavy)), heavy, *primary]
        outer = combination((-4,m),(-4,r),(1,w))
        masks = [(combination((1,t),(2,m)), combination((3,m),(2,u),(1,r))),
                 (combination((1,t),(3,m)), combination((-3,m),(4,u),(1,r))),
                 (combination((1,t),(4,m)), outer), *masks]
        if stage+1 == added:
            break
        p = mask_axes[10+stage]
        light = primary_axes[5+stage]
        v = combination((6,t),(15,m),(1,r),(6,u))
        next_common = combination((1,t),(4,m))
        next_outer = combination((9,m),(1,r))
        last_site = stage+2 == added
        anchor = light if last_site else heavy
        anchor_masks = (combination((1,p),(4,v)), combination((1,v),(-6,next_common))) \
            if last_site else (next_common, next_outer)
        primary = [combination((1,heavy),(2,light)), combination((1,heavy),(3,light)), anchor, *primary]
        masks = [(combination((1,p),(2,v)),), (combination((1,p),(3,v)),), anchor_masks, *masks]
        m = combination((2,p),(5,v))
        u, r, w = next_common, outer, next_outer
        d = heavy
    return primary, masks


def audit(root, edges):
    primary, masks = forms(root, edges)
    domains = path_domains(edges+1)
    checked = []
    deficits = Counter()
    for size in range(1, 5):
        cases = 0
        for people in combinations(range(len(primary)), size):
            target = expected_primary_dimension(frozenset(people), domains)
            pure = integer_rank(tuple(primary[i] for i in people))
            if pure > target:
                raise ValueError(f"too many formal primary directions in {people}")
            if pure < target:
                view = tuple(row for i in people for row in masks[i])
                nullity = len(view)-integer_rank(view)
                if nullity < target-pure:
                    raise ValueError(f"insufficient mask relations to repair {people}")
                deficits[target-pure] += 1
            cases += 1
        checked.append(cases)
    return {"edges": edges, "checked_by_size": checked, "required_repairs_by_rank": deficits}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps({
        "scope": "necessary projected-mask check only, without assigning primary lifts",
        "instances": [audit(args.root, size) for size in (6, 8, 10, 14)],
    }, indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")

