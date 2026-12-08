"""Check the path mask relations and the finite support calculation over Q."""

import argparse
from collections import Counter
from itertools import combinations, product
import json
from pathlib import Path

from verify_r5_foundations import integer_rank, path_domains
from verify_r5_line_cases import primary_dimension, triples


def masks(edges):
    width = 3*(edges+3)

    def cell(index, constant, slope, first_side):
        entries = [0]*width
        start = 3*(index+1)
        entries[start] = constant
        entries[start+(1 if first_side else 2)] = slope
        return tuple(entries)

    def a(i,t):
        return cell(i,1,t,True)

    def b(i,t):
        return cell(i+1,1,t,False)

    rows = []
    for i in range(edges+1):
        rows.extend(((a(i,2),b(i,2)), (a(i,3),b(i,3)), (a(i-1,1),b(i,1))))
    relation = tuple(tuple(map(sum,zip(
        a(i-1,1), cell(i,2,1,True), cell(i+1,3,1,False), b(i+1,1), strict=True,
    ))) for i in range(edges))
    return rows,relation


def span_audit(span):
    rows,relation = masks(span)
    if integer_rank(relation) != span:
        raise ValueError("the relations are dependent")
    domains = path_domains(span+1)
    repairing = [{i,3*(i//3)+2,3*(i//3)+5} for i in range(3*span) if i % 3 != 2]
    expected = Counter()
    for size in range(1,5):
        for holders in combinations(range(len(rows)),size):
            used = sorted(set(i//3 for i in holders))
            if used[0] != 0 or used[-1] != span or any(b-a>4 for a,b in zip(used,used[1:])):
                continue
            h = set(holders)
            if size == 4 and not any(d <= h for d in domains):
                continue
            chosen = [row for i in holders for row in rows[i]]
            nullity = integer_rank(chosen)+span-integer_rank((*chosen,*relation))
            needs_repair = int(any(r <= h for r in repairing))
            if nullity != needs_repair:
                raise ValueError(f"wrong mask-relation intersection for {holders} on span {span}")
            if any(sum(v*v for v in row) > 19 for row in (*chosen,*relation)):
                raise ValueError("row norm is above the bound used for prime transfer")
            if len(chosen)+len(relation) > 16:
                raise ValueError("more than sixteen rows in the normalized support")
            expected[nullity] += 1
    return {"span": span, "patterns": sum(expected.values()),
            "one_dimensional_intersections": expected[1]}


def saturation_sum():
    domains = triples(3, ((0,1),(1,2)))
    projected_rows = ((256,272,384),(272,336,400),(384,392,448))
    full_rows = ((336,344,464),(392,408,456))
    sum_of_coefficients = Counter()
    constant = 0
    for base,left,right in (*projected_rows,*full_rows):
        if left & base != base or right & base != base:
            raise ValueError("the common base is outside a submodular term")
        expansion = ((left,1),(right,1),(left|right,-1),(base,-1))
        for group,weight in expansion:
            sum_of_coefficients[group] += weight
            if (base,left,right) in full_rows:
                constant += weight*primary_dimension(group,domains)
    for first,last in ((344,472),(408,472)):
        if first & last != first:
            raise ValueError("monotonicity requires a nested pair")
        sum_of_coefficients[last] += 1
        sum_of_coefficients[first] -= 1
    nonzero = {g:r for g,r in sum_of_coefficients.items() if r}
    if constant != -2 or nonzero != {448:1,256:-1}:
        raise ValueError("the seven inequalities do not establish saturation at a light site")
    return {"terms": 7, "q_coefficients": nonzero, "constant": constant}


def report():
    spans = [span_audit(i) for i in range(9)]
    if sum(row["patterns"] for row in spans) != 597:
        raise ValueError("the support normalization misses patterns")
    return {"maximum_integer_minor": 19**8, "canonical_spans": spans,
            "two_edge_terminal_saturation": saturation_sum()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    text = json.dumps(report(),indent=2) + "\n"
    if options.output:
        options.output.write_text(text)
    else:
        print(text,end="")
