"""Verify a two-coordinate sharing with normalized peak 5/2 on one edge."""

import argparse
from itertools import combinations
import json
from pathlib import Path

from verify_r5_foundations import (
    audit_core, expected_primary_dimension, integer_rank, one_edge_rows, one_edge_target,
    path_domains, primary_basis,
)


def two_heavy_destination_members():
    """Rows for a,b,c,u,v,d with a common primary anchor direction at c,d."""
    basis = tuple(tuple(int(i == j) for i in range(9)) for j in range(9))
    d,g,h,z,x,y,r,t,w = basis

    def combine(*rows):
        return tuple(map(sum,zip(*rows,strict=True)))

    def scale(k,row):
        return tuple(k*v for v in row)

    def destination(label):
        return (combine(d,scale(label,h)),
                combine(x,y,z,scale(label,t)),
                combine(r,scale(label,w)))

    return ((combine(d,g),x),(combine(d,scale(2,g)),y),(d,combine(r,z)),
            destination(1),destination(2),(d,r))


def block_embed(first, second):
    a = (0,)*len(first[0][0])
    b = (0,)*len(second[0][0])
    return tuple(tuple((*r,*b) for r in left)+tuple((*a,*r) for r in right)
                 for left,right in zip(first,second,strict=True))


def check():
    first,second = one_edge_rows(),two_heavy_destination_members()
    first_target,second_target = one_edge_target(first),one_edge_target(second)
    first_audit = audit_core(first,first_target,(2,2,3,2,2,2))
    second_audit = audit_core(second,second_target,(2,2,2,3,3,2))
    both = block_embed(first,second)
    targets, = block_embed(((first_target,),), ((second_target,),))
    primary, = block_embed((primary_basis(len(first_target)),),
                          (primary_basis(len(second_target)),))
    checked = 0
    for size in range(5):
        for people in combinations(range(6),size):
            visible = tuple(row for i in people for row in both[i])
            r = integer_rank(visible)
            expected = expected_primary_dimension(frozenset(people),path_domains(2))
            if r+8-integer_rank((*visible,*primary)) != 2*expected:
                raise ValueError("unexpected dimension of the vector primary intersection")
            gain = integer_rank((*visible,*targets))-r
            if gain != (0 if expected == 4 else 2):
                raise ValueError("the vector view fails privacy or reconstruction")
            checked += 1
    widths = tuple(map(len,both))
    if widths != (4,4,5,5,5,4) or sum(widths) != 27:
        raise ValueError("vector layout uses the wrong width")
    return {
        "holder_order": "a b c u v d",
        "domains": ["abc","abd","duv"],
        "scalar_cores": (first_audit,second_audit),
        "destination_heavy_rows": second,
        "target_of_destination_heavy_layout": second_target,
        "checked_vector_views_through_size_four": checked,
        "vector_core_widths": widths,
        "normalized_peak": "5/2",
        "normalized_storage": "n + 15/2",
        "prime_greater_than": max(first_audit["prime_greater_than"],second_audit["prime_greater_than"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    text = json.dumps(check(),indent=2) + "\n"
    if options.output:
        options.output.write_text(text)
    else:
        print(text,end="")
