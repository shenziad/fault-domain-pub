"""Recheck component gluing, migration privacy and TLS byte accounting."""

import argparse
from collections import Counter
from itertools import combinations
import json
from math import comb
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from access import connected_domains, instance, mask, masks, members, qualified
from connected import certify_layout, check_entropy_graph, two_symbol
from constructions import make_sharing, partition_rows, vector
from linear import RISTRETTO_ORDER, basis, dot, nullspace, solve
from redistribution_forwarding import check_forwarding, forwarding_plan, mask_groups
from topology import Overlaps, converging_star_layout, partition_conjunction, triple_cover_layout
from transport_four_edge import QUORUM, configure
from transport_forwarding import exchange, packets, verify as verify_forwarding_record
from transport_lab import TlsLink, contexts
from verify_topologies import chain, check_chain_witnesses


DATA = Path(__file__).with_name("results")
LOCAL_PRIME = 65537


def check_growing_families():
    """Enumerate forbidden quartets directly and audit both cap-two constructions."""
    records = []
    for t in (0, 1):
        n, star_edges, path_edges = 96 * t + 72, 24 * t + 17, 21 * t + 15
        path = Overlaps(n, chain(path_edges))
        star_domains = connected_domains(n, star_edges)
        forbidden = []
        for domains in (star_domains, path.domains):
            quartets = {mask((*domain, member)) for domain in domains for member in range(n)
                        if member not in domain}
            forbidden.append(len(quartets))
        want = (n // 3 + path_edges) * (n - 3) - path_edges
        if forbidden != [want, want]:
            raise ValueError("authorization counts no longer match on the growing instances")

        star = certify_layout(two_symbol(n, star_edges), star_domains, sample=512)
        direct_path = certify_layout(partition_conjunction(path), path.domains, sample=512)
        if any(layout["max"] > 2 for layout in (star, direct_path)):
            raise ValueError("a growing construction exceeded two symbols")
        if (star["symbols"], direct_path["symbols"]) != (2 * n - star_edges - 1, 2 * n):
            raise ValueError("incorrect storage cost in a growing example")
        records.append({
            "participants": n,
            "forbidden_quartets_in_each_policy": want,
            "authorized_quartets_in_each_policy": comb(n, 4) - want,
            "star_added_domains": star_edges,
            "path_added_domains": path_edges,
            "star_core": 3 * (star_edges + 1),
            "path_core": 3 * (path_edges + 1),
            "star_audit": star,
            "path_audit": direct_path,
            "maximum_random_sample_per_size_beyond_forbidden_quartets": 512,
            "star_entropy_witness_edges": check_entropy_graph(n, star_edges),
            "path_entropy_witness_edges": check_chain_witnesses(path),
            "gap_interval": [star_edges - 2, star_edges + 1],
        })
    return records


def check_converging_star_upper():
    n = 21
    star = Overlaps(n, tuple((i, 0) for i in range(1, 5)))
    layout = converging_star_layout(star)
    checked = certify_layout(layout, star.domains, check_fives=True)
    if checked["symbols"] != n + 26 or checked["max"] != 3 or any(len(r) != 1 for r in layout.rows[15:]):
        raise ValueError("unexpected four-source star upper bound")
    return {"participants": n, **checked}


def check_component_gluing():
    """Glue two cores with genuine minimal five-sets and verify the full boundary."""
    p = LOCAL_PRIME
    tetrahedron = (0, 1, 3, 4)
    added = tuple(combinations(tetrahedron, 3))
    components = [triple_cover_layout(12, added, p=p, seed=seed)[0] for seed in (71, 83)]
    rng = Random(343)
    target = (1, 0, 0, 0)
    mask_sizes = [len(layout.targets[0]) - 4 for layout in components]
    total_masks = sum(mask_sizes)
    rows = []
    preceding = 0
    projection_checks = 0
    local_domains = tuple(map(mask, (*instance("disjoint", 6), *added)))
    for layout, mask_size in zip(components, mask_sizes, strict=True):
        dealer, = layout.targets
        primary = (dealer, *(layout.rows[j][0] for j in (6, 7, 9)))
        if len(basis(primary, p)) != 4 or any(any(row[4:]) for row in primary):
            raise ValueError("the exterior witnesses failed to recover the primary space")
        for size in range(5):
            for group in masks(6, size):
                if qualified(group, local_domains):
                    continue
                view = layout.group_rows(group)
                projected = len(basis(view, p)) + 4 - len(basis((*view, *primary), p))
                expected = size - any(group & d == d for d in local_domains)
                if projected != expected or layout.leakage(group):
                    raise ValueError("an unauthorized projection has the wrong rank")
                projection_checks += 1

        images = (target, *(vector(rng, p) for _ in range(3)))
        if len(basis(images, p)) != 4:
            raise ValueError("the component embedding is singular")
        primary_basis = tuple(row[:4] for row in primary)
        suffix = (0,) * (total_masks - preceding - mask_size)
        for block in layout.rows[:6]:
            coefficients = solve(primary_basis, tuple(row[:4] for row in block), p)
            images_by_coordinate = tuple(zip(*images, strict=True))
            rows.append(tuple(
                (*(dot(weights, column, p) for column in images_by_coordinate),
                 *((0,) * preceding), *row[4:], *suffix)
                for row, weights in zip(block, coefficients, strict=True)
            ))
        preceding += mask_size

    padding = (0,) * total_masks
    rows.extend(((*row, *padding),) for row in partition_rows(6, rng, p))
    layout = make_sharing(p, (*target, *padding), rows)
    n = len(rows)
    all_added = (*added, *(tuple(6 + j for j in d) for d in added))
    domains = tuple(map(mask, (*instance("disjoint", n), *all_added)))
    counts = Counter()
    for size in range(5):
        for group in masks(n, size):
            want = qualified(group, domains)
            if layout.leakage(group) != int(want):
                raise ValueError(f"incorrect access in glued layout for {members(group)}")
            counts["authorized" if want else "forbidden"] += 1
    mixed = 0
    minimal_fives = 0
    for group in masks(n, 5):
        if any(qualified(group ^ (1 << j), domains) for j in members(group)):
            continue
        if layout.leakage(group) != 1:
            raise ValueError(f"minimal five-set failed to reconstruct: {members(group)}")
        minimal_fives += 1
        mixed += len({j // 6 for j in members(group)}) > 1
    if (minimal_fives, mixed) != (28, 24):
        raise ValueError("the mixed minimal five-set fixture changed")
    sizes = tuple(map(len, layout.rows))
    if sizes[-6:] != (1,) * 6:
        raise ValueError("gluing increased an exterior width")
    return {"field": p, "participants": n, "core_domains_added": len(all_added),
            "projected_unauthorized_core_sets": projection_checks,
            "authorized_through_four": counts["authorized"],
            "forbidden_through_four": counts["forbidden"],
            "five_sets_classified": comb(n, 5), "minimal_fives_rank_checked": minimal_fives,
            "mixed_minimal_fives_rank_checked": mixed, "symbols": sum(sizes), "peak": max(sizes)}


def evaluate_form(coefficients, forms):
    return tuple(dot(coefficients, column, RISTRETTO_ORDER) for column in zip(*forms, strict=True))


def audited_transition(state, old, new, reconstruction, observed, variables, start):
    """Express the new encoding and observable source payload in common coordinates."""
    p = RISTRETTO_ORDER
    target, = new.targets
    pivot = next(i for i, coefficient in enumerate(target) if coefficient)
    scale = pow(target[pivot], -1, p)
    kernel = nullspace((target,), len(target), p)
    outgoing = []
    visible = []
    for sender, weights in reconstruction.items():
        old_rows = [evaluate_form(row, state) for row in old.rows[sender]]
        value = evaluate_form(weights, old_rows)
        coins = [tuple(int(k == start + j) for k in range(variables)) for j in range(len(kernel))]
        start += len(kernel)
        encoding = tuple(evaluate_form((scale if column == pivot else 0, *direction), (value, *coins))
                         for column, direction in enumerate(zip(*kernel, strict=True)))
        outgoing.append(encoding)
        # The observed source's old rows and coins determine every outgoing frame.
        if sender in observed:
            visible.extend(coins)
        for recipient in observed:
            visible.extend(evaluate_form(row, encoding) for row in new.rows[recipient])
    result = tuple(tuple(sum(values) % p for values in zip(*row_group, strict=True))
                   for row_group in zip(*outgoing, strict=True))
    for recipient in observed:
        visible.extend(evaluate_form(row, state) for row in old.rows[recipient])
        visible.extend(evaluate_form(row, result) for row in new.rows[recipient])
    return result, visible, start


def check_epoch_exposure(layouts):
    old, new, old_plan, new_plan = layouts["optimal"]
    initial_width = len(old.targets[0])
    variables = initial_width + 2 * len(QUORUM) * (len(new.targets[0]) - 1)
    initial = tuple(tuple(int(i == j) for j in range(variables)) for i in range(initial_width))
    secret = evaluate_form(old.targets[0], initial)
    cases = {
        "three_shares_in_common_epoch": ((0, 1), (1, 3), False),
        "four_shares_with_complete_domain": ((9, 10), (14, 15), False),
        "four_shares_in_authorized_quartet": ((0, 1), (3, 4), True),
    }
    reports = {}
    for name, (first, second, should_recover) in cases.items():
        middle, first_view, offset = audited_transition(
            initial, old, new, old_plan, first, variables, initial_width)
        final, second_view, end = audited_transition(middle, new, new, new_plan, second, variables, offset)
        if end != variables or any(evaluate_form(new.targets[0], state) != secret for state in (middle, final)):
            raise ValueError("the modeled transition changed the secret")
        view = (*first_view, *second_view)
        recovered = solve(view, (secret,), RISTRETTO_ORDER) is not None
        if recovered != should_recover:
            raise ValueError(f"unexpected joint transcript rank for {name}")
        if any(solve(part, (secret,), RISTRETTO_ORDER) is not None for part in (first_view, second_view)):
            raise ValueError("a single transition transcript reveals the secret")
        reports[name] = {"observers": [list(first), list(second)], "joint_view_recovers": recovered}
    return reports


class MemoryEndpoint:
    """Carry the original TLS harness records in memory for byte checks."""

    def __init__(self):
        self.pending = bytearray()
        self.peer = None

    def settimeout(self, _seconds):
        pass

    def sendall(self, payload):
        self.peer.pending.extend(payload)

    def recv(self, count):
        payload = bytes(self.pending[:count])
        del self.pending[:count]
        return payload


def check_transport(layouts, archive):
    count = archive["keys"]
    affine = layouts["affine"][1]
    optimal = layouts["optimal"][1]
    plans = {"affine_direct": (forwarding_plan(affine, "direct"), affine)}
    for name in archive["layouts"]:
        plans[name] = forwarding_plan(optimal, name), optimal
    transfers = {name: packets(plan, mask_groups(plan, layout.p))
                 for name, (plan, layout) in plans.items()}
    pairs = {name: {tuple(sorted((i, j))) for i, j, _ in frames} for name, frames in transfers.items()}
    links = {}
    with TemporaryDirectory(prefix="fault-domains-memory-tls-") as directory:
        tls_contexts = contexts(Path(directory))
        for edge in sorted(set().union(*pairs.values())):
            left, right = MemoryEndpoint(), MemoryEndpoint()
            left.peer, right.peer = right, left
            links[edge] = TlsLink((left, right), *tls_contexts)
    handshake = {edge: sum(link.sent) for edge, link in links.items()}
    reports = {}
    for epoch, (name, frames) in enumerate(transfers.items(), 1):
        used = pairs[name]
        before = sum(sum(links[edge].sent) for edge in used)
        for source, recipient, width in frames:
            rows = [list(range(width)) for _ in range(count)]
            if exchange(links, epoch, source, recipient, rows) != rows:
                raise ValueError("the TLS frame failed to round-trip")
        warm = sum(sum(links[edge].sent) for edge in used) - before
        setup = sum(handshake[edge] for edge in used)
        fields = sum(width for _, _, width in frames)
        row = {"field_elements_per_key": fields, "data_frames": len(frames), "tls_connections": len(used),
               "payload_bytes": fields * count * 32, "warm_tls_bytes": warm,
               "handshake_bytes_in_this_audit": setup, "with_setup_bytes_in_this_audit": warm + setup}
        if name in archive["layouts"]:
            archived = archive["layouts"][name]
            if any(row[key] != archived[key] for key in
                   ("field_elements_per_key", "data_frames", "tls_connections", "payload_bytes", "warm_tls_bytes")):
                raise ValueError("normalized TLS accounting differs from the loopback archive")
        reports[name] = row
    affine = reports["affine_direct"]
    if (affine["field_elements_per_key"], affine["warm_tls_bytes"]) != (292, 314800):
        raise ValueError("the connection-normalized affine baseline changed")
    return reports


def check_all():
    archive = json.loads((DATA / "tls-forwarding-four-edge-48.json").read_text())
    verify_forwarding_record(archive)
    layouts = configure(archive["participants"], archive["seed"])
    optimal = layouts["optimal"][1]
    return {"growing_connected_families": check_growing_families(),
            "four_source_star_upper": check_converging_star_upper(),
            "component_gluing": check_component_gluing(), "epoch_exposure": check_epoch_exposure(layouts),
            "forwarding_local_views": {mode: check_forwarding(optimal, forwarding_plan(optimal, mode))
                                       for mode in ("shared_links", "more_repairs")},
            "tls": {"medium": "in-memory TLS 1.3 with the archived framing", "keys": archive["keys"],
                    "modes": check_transport(layouts, archive)}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    report = json.dumps(check_all(), indent=2) + "\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
