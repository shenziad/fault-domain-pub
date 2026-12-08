"""Recover dependent destination rows with private, masked forwarding."""

from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

from linear import basis, dot, nullspace, solve


# Core order is (a0, b0, c0, ..., a4, b4, c4). The four old sources
# have their destination rows before any of these repairs are evaluated.
SHARED_LINKS = ((2, ((0, 1), (3, 4))), (5, ((3, 4),)), (8, ((3, 4),)), (11, ((8,),)))
MORE_REPAIRS = (
    (2, ((0, 1), (3, 4))), (5, ((3, 4),)), (8, ((3, 4),)),
    (7, ((6, 8),)), (10, ((8, 9),)), (11, ((8,), (2, 3), (9, 10))),
    (14, ((9, 10),)), (13, ((12, 14),)),
)


@dataclass(frozen=True)
class Forwarding:
    direct: tuple
    repairs: tuple
    decode: tuple


def mask_groups(plan, p):
    """Reuse a masked basis for all repairs served by one pair of helpers."""
    by_pair = defaultdict(list)
    for recipient, row_repairs in plan.repairs:
        for index, terms in enumerate(row_repairs):
            if len(terms) == 2:
                (a, left), (b, right) = terms
                by_pair[a, b].append((recipient, index, left, right))
    groups = {}
    for pair, rows in by_pair.items():
        left_basis = basis((left for _, _, left, _ in rows), p)
        used = solve(left_basis, tuple(left for _, _, left, _ in rows), p)
        groups[pair] = left_basis, {(recipient, index): (coefficients, right)
                                   for (recipient, index, _, right), coefficients in zip(rows, used, strict=True)}
    return groups


def intersection(left, right, p):
    """Compute the common row space using relations in the concatenated rows."""
    rows = (*left, *right)
    relations = nullspace(zip(*rows, strict=True), len(rows), p)
    return basis((tuple(dot(rel[:len(left)], col, p) for col in zip(*left, strict=True))
                  for rel in relations), p)


def forwarding_plan(layout, mode):
    """Compute a transport basis while keeping the installed shares unchanged."""
    if mode == "direct":
        return Forwarding(layout.rows, (), (None,) * len(layout.rows))
    cores = {"shared_links": SHARED_LINKS, "more_repairs": MORE_REPAIRS}
    exterior = tuple((i + 2, ((i, i + 1),)) for i in range(15, len(layout.rows), 3))
    schedule = (*cores[mode], *exterior)
    direct = list(layout.rows)
    decode = [None] * len(direct)
    repairs = []
    pending = {owner for owner, _ in schedule}

    for owner, candidates in schedule:
        rows = []
        operands = []
        for helpers in candidates:
            if owner in helpers or any(h in pending for h in helpers):
                raise ValueError("repair depends on a share that is not ready")
            helper_rows = tuple(row for h in helpers for row in layout.rows[h])
            for row in intersection(layout.rows[owner], helper_rows, layout.p):
                if len(basis((*rows, row), layout.p)) == len(rows):
                    continue
                weights, = solve(helper_rows, (row,), layout.p)
                terms, start = [], 0
                for h in helpers:
                    stop = start + len(layout.rows[h])
                    if any(weights[start:stop]):
                        terms.append((h, tuple(weights[start:stop])))
                    start = stop
                rows.append(row)
                operands.append(tuple(terms))
        if not rows:
            raise ValueError("the repair does not supply any row")
        transmitted = []
        for row in layout.rows[owner]:
            if len(basis((*rows, *transmitted, row), layout.p)) > len(rows) + len(transmitted):
                transmitted.append(row)
        direct[owner] = tuple(transmitted)
        decode[owner] = solve((*transmitted, *rows), layout.rows[owner], layout.p)
        if decode[owner] is None:
            raise ValueError("the transport basis cannot reconstruct the destination rows")
        repairs.append((owner, tuple(operands)))
        pending.remove(owner)
    return Forwarding(tuple(direct), tuple(repairs), tuple(decode))


def check_forwarding(layout, plan):
    """Audit delivered rows and the messages and coins visible within each helper pair."""
    pending = {recipient for recipient, _ in plan.repairs}
    if len(pending) != len(plan.repairs) or len(plan.direct) != len(layout.rows):
        raise ValueError("forwarding has inconsistent recipient records")
    for recipient, (rows, direct) in enumerate(zip(layout.rows, plan.direct, strict=True)):
        if recipient not in pending and direct != rows:
            raise ValueError("an unrepaired recipient must receive all of its rows")
        if solve(rows, direct, layout.p) is None:
            raise ValueError("a directly delivered row is outside the destination share space")
    for recipient, repairs in plan.repairs:
        recovered = []
        for terms in repairs:
            helpers = tuple(h for h, _ in terms)
            if len(helpers) not in (1, 2) or len(set(helpers)) != len(helpers) or pending.intersection(helpers):
                raise ValueError("a repair needs one or two distinct, completed helpers")
            components = tuple(tuple(dot(w, col, layout.p) for col in zip(*layout.rows[h], strict=True))
                               for h, w in terms)
            row = tuple(sum(values) % layout.p for values in zip(*components, strict=True))
            if solve(layout.rows[recipient], (row,), layout.p) is None:
                raise ValueError("a forwarded value is outside the destination share space")
            recovered.append(row)
        transported = (*plan.direct[recipient], *recovered)
        original = tuple(tuple(dot(w, col, layout.p) for col in zip(*transported, strict=True))
                         for w in plan.decode[recipient])
        if original != tuple(tuple(x % layout.p for x in row) for row in layout.rows[recipient]):
            raise ValueError("the reconstructed rows differ from the installed matrix")
        pending.remove(recipient)

    observations = 0
    width = len(layout.targets[0])
    for (a, b), (left_basis, repair_rows) in mask_groups(plan, layout.p).items():
        masks = len(left_basis)
        unit_pads = tuple(tuple(int(k == i) for k in range(masks)) for i in range(masks))
        left_forms = tuple(tuple(dot(w, col, layout.p) for col in zip(*layout.rows[a], strict=True))
                           for w in left_basis)
        messages = [((a, b), (*row, *pad)) for row, pad in zip(left_forms, unit_pads, strict=True)]
        for (recipient, _), (weights, right) in repair_rows.items():
            left_form = tuple(dot(weights, col, layout.p) for col in zip(*left_forms, strict=True))
            right_form = tuple(dot(right, col, layout.p) for col in zip(*layout.rows[b], strict=True))
            final = tuple((x + y) % layout.p for x, y in zip(left_form, right_form, strict=True))
            messages.extend((((a, recipient), (*(0,) * width, *weights)),
                             ((b, recipient), (*final, *weights))))
        people = sorted({j for endpoints, _ in messages for j in endpoints})
        for count in range(len(people) + 1):
            for coalition in combinations(people, count):
                before = tuple((*r, *(0,) * masks) for h in coalition for r in layout.rows[h])
                visible = tuple(r for endpoints, r in messages if any(h in coalition for h in endpoints))
                if a in coalition:
                    visible += tuple((*(0,) * width, *pad) for pad in unit_pads)
                pad_rank = len(basis((r[width:] for r in visible), layout.p))
                if len(basis((*before, *visible), layout.p)) != len(basis(before, layout.p)) + pad_rank:
                    raise ValueError("masked forwarding reveals an additional row")
                observations += 1
    return observations
