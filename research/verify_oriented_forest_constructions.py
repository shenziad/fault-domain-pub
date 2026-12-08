"""Audit the forest constructions in formal primary coordinates over Q."""

import argparse
from collections import Counter, defaultdict, deque
from itertools import combinations, product
import json
from pathlib import Path

from verify_r5_foundations import integer_rank


def combination(terms):
    result = defaultdict(int)
    for multiplier, form in terms:
        for i, value in form.items():
            result[i] += multiplier * value
    return {i: v for i, v in result.items() if v}


def evaluate(polynomial, tag):
    return combination((tag**degree, coefficient) for degree, coefficient in enumerate(polynomial))


def oriented_lines(sites, arcs):
    lines = [set((3*i, 3*i+1, 3*i+2)) for i in range(sites)]
    for a, b in arcs:
        lines[a].add(3*b+2)
    return tuple(tuple(sorted(line)) for line in lines)


def line_order(lines):
    """Traverse the bipartite incidence forest with line vertices as roots."""
    incident = defaultdict(list)
    for number, line in enumerate(lines):
        for member in line:
            if member % 3 == 2:
                incident[member].append(number)
    queue = deque()
    seen = {}
    ordered = []
    children = defaultdict(list)
    for root in range(len(lines)):
        if root in seen:
            continue
        seen[root] = None
        queue.append(root)
        while queue:
            parent = queue.popleft()
            attachment = seen[parent]
            ordered.append((parent, attachment))
            for anchor in lines[parent]:
                if anchor == attachment or anchor % 3 != 2:
                    continue
                for child in incident[anchor]:
                    if child == parent:
                        continue
                    if child in seen:
                        raise ValueError("the line-anchor graph is not a forest")
                    seen[child] = anchor
                    children[parent, anchor].append(child)
                    queue.append(child)
    return ordered, incident, children


class Coordinates:
    def __init__(self):
        self.width = 0

    def unit(self):
        i = self.width
        self.width += 1
        return {i: 1}

    def polynomials(self, missing, tail):
        return (*(self.unit() for _ in range(missing)), *tail)


def build(lines, reuse):
    ordered, incident, children = line_order(lines)
    ambient = Coordinates()
    target = ambient.unit()
    points = {}
    for i, attachment in ordered:
        head = ambient.unit() if attachment is None else points[attachment]
        tail = ambient.unit()
        for t, member in enumerate((p for p in lines[i] if p != attachment), 1):
            points[member] = combination(((1, head), (t, tail)))
    tags = [{p: t for t, p in enumerate((p for p in line if p % 3 == 2), 2)}
            for line in lines]
    directions = tuple((ambient.unit(), ambient.unit()) for _ in lines)
    primary_width = ambient.width
    rows = [[points[i]] for i in range(len(points))]

    def deliver(polynomial, receivers, labels):
        for i, label in zip(receivers, labels, strict=True):
            rows[i].append(evaluate(polynomial, label))

    for i, line in enumerate(lines):
        if len(line) > 3:
            deliver(ambient.polynomials(2, directions[i]), line,
                    (tags[i].get(member, 0) for member in line))

    def branches(lines_at_anchor, anchor):
        return tuple(tuple(p for p in lines[i] if p != anchor) for i in lines_at_anchor)

    def branch_gate(groups):
        if len(groups) >= 2:
            outer = ambient.polynomials(1, (target,))
            for tag, branch in enumerate(groups, 1):
                send_to_branch(evaluate(outer, tag), branch)

    def send_to_branch(message, receivers):
        deliver(ambient.polynomials(1, (message,)), receivers, range(1, len(receivers)+1))

    if reuse:
        forecasts = {}
        for (i, anchor), descendants in children.items():
            if i not in forecasts:
                forecasts[i] = ambient.polynomials(3, directions[i])
                labels = {3*i: 1, 3*i+1: -1, **tags[i]}
                deliver(forecasts[i], lines[i], (labels[p] for p in lines[i]))
            groups = branches(descendants, anchor)
            for group in groups:
                for label in (tags[i][anchor], len(lines[i])+1):
                    send_to_branch(evaluate(forecasts[i], label), group)
            branch_gate(groups)
    else:
        for anchor, owners in incident.items():
            branch_gate(branches(owners, anchor))

    def dense(form):
        return tuple(form.get(i, 0) for i in range(ambient.width))

    return tuple(tuple(map(dense, block)) for block in rows), primary_width, dense(target)


def check_views(rows, dimension, target, domains):
    counters = Counter()
    for size in range(1, 5):
        for group in combinations(range(len(rows)), size):
            domain = any(d <= set(group) for d in domains)
            view = tuple(row for i in group for row in rows[i])
            full = integer_rank(view)
            pure = full - integer_rank(row[dimension:] for row in view)
            if size == 4 and not domain:
                if pure < 4:
                    raise ValueError(f"authorized quartet has only {pure} formal primary directions: {group}")
                counters["authorized_quartets"] += 1
            else:
                if pure != size - domain or integer_rank((*view, target)) != full + 1:
                    raise ValueError(f"bad forbidden-view primary rank or target at {group}")
                counters["forbidden_views"] += 1
    return counters


def audit(sites, edges, check_path):
    totals = Counter()
    for reverse in product((False, True), repeat=len(edges)):
        arcs = tuple((b, a) if flag else (a, b)
                     for (a, b), flag in zip(edges, reverse, strict=True))
        lines = oriented_lines(sites, arcs)
        domains = [set((3*i, 3*i+1, c)) for i, line in enumerate(lines)
                   for c in line if c % 3 == 2]
        for reuse in (False, True):
            rows, dimension, target = build(lines, reuse)
            cost = sum(map(len, rows)) - 3*sites
            if reuse and cost > 17*len(edges):
                raise ValueError("the rooted cost exceeds 17 per edge")
            for i, line in enumerate(lines):
                if len(line) == 3 and i not in {j for arc in arcs for j in arc}:
                    if any(len(rows[p]) != 1 for p in line):
                        raise ValueError("an exterior share gained extra rows")
            if not reuse and check_path:
                out = Counter(a for a, _ in arcs)
                incoming = Counter(b for _, b in arcs)
                expected = 10*len(edges)-1-2*sum(v == 2 for v in out.values())-3*sum(
                    v == 2 for v in incoming.values())
                if cost != expected or max(map(len, rows)) > 5:
                    raise ValueError("the oriented-path cost or width is incorrect")
            totals.update(check_views(rows, dimension, target, domains))
            totals["formal_layouts"] += 1
    return dict(totals)


def check():
    return {
        "path_on_five_sites": audit(5, ((0, 1), (1, 2), (2, 3), (3, 4)), True),
        "star_on_five_sites": audit(5, ((0, 1), (0, 2), (0, 3), (0, 4)), False),
        "fork_on_five_sites": audit(5, ((0, 1), (1, 2), (1, 3), (3, 4)), False),
        "exterior_and_disconnected": audit(6, ((0, 1), (1, 2), (3, 4)), False),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    data = json.dumps(check(), indent=2) + "\n"
    if args.output:
        args.output.write_text(data)
    else:
        print(data, end="")
