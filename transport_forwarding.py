"""Measure private forwarding into the optimal four-edge path layout."""

import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import json
from math import ceil
from pathlib import Path
import random
import secrets
from tempfile import TemporaryDirectory
from time import perf_counter_ns

from linear import RISTRETTO_ORDER as P, dot
from redistribution_forwarding import check_forwarding, forwarding_plan, mask_groups
from signing_lab import Ristretto, scalar, secret_rows, sign, vector_for, weighted_points
from transport_four_edge import QUORUM, configure
from transport_lab import CHUNK, FRAME, TlsLink, contexts, local_pair, receive


MODES = ("direct", "shared_links", "more_repairs")


def packets(plan, groups):
    direct = tuple((sender, receiver, len(rows)) for sender in QUORUM
                   for receiver, rows in enumerate(plan.direct) if rows and sender != receiver)
    transfers = tuple((*pair, len(weights)) for pair, (weights, _) in groups.items())
    forwards = tuple((sender, receiver, width) for receiver, row_repairs in plan.repairs
                     for sender, width in Counter(h for terms in row_repairs for h, _ in terms).items())
    return (*direct, *transfers, *forwards)


def distribute(plan, groups, vectors, send):
    keys = len(vectors[QUORUM[0]])
    shares = [[[0] * len(rows) for _ in range(keys)] for rows in plan.direct]
    for sender, encodings in vectors.items():
        for receiver, rows in enumerate(plan.direct):
            if not rows:
                continue
            fragment = [[dot(r, v, P) for r in rows] for v in encodings]
            if sender != receiver:
                fragment = send(sender, receiver, fragment)
            shares[receiver] = [[(a + b) % P for a, b in zip(row, part, strict=True)]
                                for row, part in zip(shares[receiver], fragment, strict=True)]

    prepared = {}
    for receiver, row_repairs in plan.repairs:
        outgoing = defaultdict(list)
        for index, terms in enumerate(row_repairs):
            if len(terms) == 1:
                sender, coefficients = terms[0]
                outgoing[sender].append((index, 1, [dot(coefficients, row, P) for row in shares[sender]]))
                continue
            a, b = (h for h, _ in terms)
            weights, instructions = groups[a, b]
            if (a, b) not in prepared:
                pads = [[secrets.randbelow(P) for _ in weights] for _ in range(keys)]
                masked = [[(dot(w, row, P) + pad) % P for w, pad in zip(weights, key_pads, strict=True)]
                          for row, key_pads in zip(shares[a], pads, strict=True)]
                prepared[a, b] = pads, send(a, b, masked)
            pads, masked = prepared[a, b]
            left, right = instructions[receiver, index]
            outgoing[a].append((index, -1, [dot(left, pad, P) for pad in pads]))
            outgoing[b].append((index, 1, [(dot(left, v, P) + dot(right, row, P)) % P
                                           for v, row in zip(masked, shares[b], strict=True)]))

        recovered = [[0] * len(row_repairs) for _ in range(keys)]
        for sender, fragments in outgoing.items():
            values = tuple(zip(*(column for _, _, column in fragments), strict=True))
            received = send(sender, receiver, values)
            for row, batch in zip(recovered, received, strict=True):
                for (index, coefficient, _), value in zip(fragments, batch, strict=True):
                    row[index] = (row[index] + coefficient * value) % P
        shares[receiver] = [[dot(w, (*row, *extra), P) for w in plan.decode[receiver]]
                            for row, extra in zip(shares[receiver], recovered, strict=True)]
    return shares


def exchange(links, epoch, sender, receiver, values):
    link = links[tuple(sorted((sender, receiver)))]
    side = int(sender > receiver)
    keys, width = len(values), len(values[0])
    payload = b"".join(scalar(x) for row in values for x in row)
    header = (b"FS01", epoch, sender, receiver, keys, width, len(payload))
    rows = [[0] * width for _ in values]
    receive(link.send(FRAME.pack(*header) + payload, side), header, rows)
    ack = FRAME.pack(b"OK01", epoch, sender, receiver, keys, width, 0)
    if link.send(ack, 1 - side) != ack:
        raise ValueError("bad acknowledgement")
    return rows


def prepare(destination, keys):
    methods = {}
    for mode in MODES:
        plan = forwarding_plan(destination, mode)
        groups = mask_groups(plan, P)
        frames = packets(plan, groups)
        links = {tuple(sorted((sender, receiver))) for sender, receiver, _ in frames}
        fields = sum(width for _, _, width in frames)
        # A 22-byte TLS 1.3 overhead at the same framing as the direct experiment.
        tls = sum(FRAME.size * 2 + 32 * keys * width +
                  22 * (1 + ceil((FRAME.size + 32 * keys * width) / CHUNK)) for _, _, width in frames)
        stats = {"field_elements_per_key": fields, "data_frames": len(frames), "tls_connections": len(links),
                 "payload_bytes": 32 * keys * fields, "warm_tls_bytes": tls,
                 "checked_local_observations": check_forwarding(destination, plan)}
        methods[mode] = plan, groups, links, stats
    return methods


def experiment(n, keys, repetitions, seed, *, timings=False):
    old, new, src, dst = configure(n, seed)["optimal"]
    methods = prepare(new, keys)
    group = Ristretto()
    key_values = [1 + secrets.randbelow(P - 1) for _ in range(keys)]
    public = [group.base(x) for x in key_values]
    old_shares = [secret_rows(old, x) for x in key_values]
    schedule = random.Random(seed)
    draws = {mode: [] for mode in methods}
    durations = {mode: [] for mode in methods}
    with ExitStack() as stack:
        certs = Path(stack.enter_context(TemporaryDirectory(prefix="forwarding-transport-")))
        tls_contexts = contexts(certs)
        links = {}
        setup_durations = {}
        for pair in sorted(set().union(*(method[2] for method in methods.values()))):
            began = perf_counter_ns() if timings else 0
            sockets = local_pair("tcp")
            for sock in sockets:
                stack.enter_context(sock)
            links[pair] = TlsLink(sockets, *tls_contexts)
            if timings:
                setup_durations[pair] = perf_counter_ns() - began
        handshake = {pair: sum(link.sent) for pair, link in links.items()}
        epoch = 0

        def send(a, b, rows):
            return exchange(channels, epoch, a, b, rows)

        for repetition in range(repetitions + 1):
            vectors = {i: [vector_for(new, dot(w, shares[i], P)) for shares in old_shares] for i, w in src.items()}
            reference = None
            order = list(methods)
            schedule.shuffle(order)
            for mode in order:
                epoch += 1
                plan, groups, used, stats = methods[mode]
                channels = {pair: links[pair] for pair in used}
                before = sum(sum(link.sent) for link in channels.values())
                began = perf_counter_ns() if timings else 0
                out = distribute(plan, groups, vectors, send)
                if timings and repetition:
                    durations[mode].append(perf_counter_ns() - began)
                byte_count = sum(sum(link.sent) for link in channels.values()) - before
                if byte_count != stats["warm_tls_bytes"]:
                    raise ValueError(f"unexpected TLS record count for {mode}")
                if reference is None:
                    reference = out
                elif out != reference:
                    raise ValueError(f"destination shares differ for {mode}")
                for index, pk in enumerate(public):
                    shares = [batch[index] for batch in out]
                    verification = weighted_points(group, dst, {i: [group.base(x) for x in shares[i]] for i in dst})
                    if group.sum(verification.values()) != pk:
                        raise ValueError("forwarding changed the signing key")
                    sign(group, pk, b"four-edge-forwarding/" + epoch.to_bytes(4, "big"), dst, shares, verification)
                if repetition:
                    draws[mode].append(byte_count)
        results = {}
        for mode, (_, _, used, stats) in methods.items():
            setup = sum(handshake[pair] for pair in used)
            results[mode] = {**stats, "handshake_bytes": setup, "with_setup_bytes": stats["warm_tls_bytes"] + setup,
                             "same_key_signature_checks": (repetitions + 1) * keys, "draws": draws[mode]}
            if timings:
                results[mode]["elapsed_ns"] = {
                    "distribution_repetitions": durations[mode],
                    "sequential_socket_and_handshake": sum(setup_durations[pair] for pair in used),
                }
    return {"participants": n, "keys": keys, "repetitions": repetitions, "seed": seed,
            "policy_transition": "0->1->2->3 to 0->1->2->3->4",
            "transport": "TCP loopback, mutual TLS 1.3", "source_quorum": QUORUM,
            "total_shares": sum(map(len, new.rows)), "peak_shares_per_holder": max(map(len, new.rows)),
            "exact_output_batches_compared": repetitions + 1, "layouts": results}


def verify(record):
    n, keys, repetitions, seed = (record[k] for k in ("participants", "keys", "repetitions", "seed"))
    _, destination, _, _ = configure(n, seed)["optimal"]
    methods = prepare(destination, keys)
    if (record["total_shares"], record["peak_shares_per_holder"]) != (n + 24, 3):
        raise ValueError("incorrect destination capacity")
    if tuple(record["source_quorum"]) != QUORUM or record["layouts"].keys() != methods.keys():
        raise ValueError("inconsistent benchmark fixture")
    for name, (_, _, _, expected) in methods.items():
        row = record["layouts"][name]
        if any(row[field] != value for field, value in expected.items()):
            raise ValueError(f"incorrect traffic or rank check counts for {name}")
        if (row["draws"] != [row["warm_tls_bytes"]] * repetitions or row["handshake_bytes"] <= 0
                or row["with_setup_bytes"] != row["warm_tls_bytes"] + row["handshake_bytes"]
                or row["same_key_signature_checks"] != (repetitions + 1) * keys):
            raise ValueError(f"inconsistent repetitions or counters for {name}")
        if "elapsed_ns" in row:
            samples = row["elapsed_ns"]["distribution_repetitions"]
            if (len(samples) != repetitions or any(value <= 0 for value in samples)
                    or row["elapsed_ns"]["sequential_socket_and_handshake"] <= 0):
                raise ValueError(f"invalid timing counters for {name}")
    if record["exact_output_batches_compared"] != repetitions + 1:
        raise ValueError("inconsistent output comparison count")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--keys", type=int, default=32)
    parser.add_argument("--repetitions", type=int, default=11)
    parser.add_argument("--seed", type=int, default=270)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if not 21 <= args.n < 2**16 or args.n % 3 or not 0 < args.keys < 2**16 or args.repetitions < 1:
        parser.error("use complete sites, at least two exterior sites, and positive batch and repetition counts")
    if args.verify:
        record = json.loads(args.verify.read_text())
    else:
        record = experiment(args.n, args.keys, args.repetitions, args.seed)
    verify(record)
    if args.output:
        args.output.write_text(json.dumps(record, indent=2) + "\n")
    for mode, row in record["layouts"].items():
        print(mode, row["field_elements_per_key"], row["warm_tls_bytes"], row["with_setup_bytes"])


if __name__ == "__main__":
    main()
