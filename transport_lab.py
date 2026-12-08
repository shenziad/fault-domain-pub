"""Measure sent TLS records during honest redistribution on local socket pairs."""

import argparse
import contextlib
import json
import math
import platform
import random
import secrets
import socket
import ssl
import struct
import subprocess
import tempfile
import time
from pathlib import Path

from access import connected_domains, mask, qualified
from connected import local_connected, two_symbol
from linear import RISTRETTO_ORDER as L, dot
from signing_lab import Ristretto, coefficients, scalar, secret_rows, sign, summarize, weighted_points


FRAME = struct.Struct("!4sIHHHHI")
CHUNK = 16 * 1024
METHODS = {"two_symbol": two_symbol, "local_connected": local_connected}


def contexts(directory):
    paths = {}
    for label, usage in (("sender", "clientAuth"), ("receiver", "serverAuth")):
        certificate = directory / f"{label}.pem"
        key = directory / f"{label}.key"
        subprocess.run(["openssl", "req", "-new", "-x509", "-newkey", "ed25519", "-noenc", "-days", "2",
                        "-subj", f"/CN={label}.localhost", "-addext", f"subjectAltName=DNS:{label}.localhost",
                        "-addext", f"extendedKeyUsage={usage}", "-out", str(certificate), "-keyout", str(key)],
                       check=True, capture_output=True)
        paths[label] = certificate, key
    client = ssl.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    server = ssl.SSLContext(ssl.PROTOCOL_TLS_SERVER)
    server.verify_mode = ssl.CERT_REQUIRED
    server.num_tickets = 0
    for endpoint, label, peer in ((client, "sender", "receiver"), (server, "receiver", "sender")):
        endpoint.minimum_version = ssl.TLSVersion.TLSv1_3
        endpoint.maximum_version = ssl.TLSVersion.TLSv1_3
        endpoint.load_cert_chain(*paths[label])
        endpoint.load_verify_locations(cafile=str(paths[peer][0]))
    return client, server


def local_pair(transport):
    if transport == "unix":
        return socket.socketpair()
    with socket.socket() as listener:
        listener.bind(("127.0.0.1", 0))
        listener.listen(1)
        client = socket.create_connection(listener.getsockname(), timeout=5)
        try:
            server, _ = listener.accept()
        except OSError:
            client.close()
            raise
    for endpoint in (client, server):
        endpoint.setsockopt(socket.IPPROTO_TCP, socket.TCP_NODELAY, 1)
    return client, server


class TlsLink:
    def __init__(self, sockets, client, server):
        self.sockets = sockets
        for endpoint in sockets:
            endpoint.settimeout(5)
        self.inputs = (ssl.MemoryBIO(), ssl.MemoryBIO())
        self.outputs = (ssl.MemoryBIO(), ssl.MemoryBIO())
        self.tls = (client.wrap_bio(self.inputs[0], self.outputs[0], server_hostname="receiver.localhost"),
                    server.wrap_bio(self.inputs[1], self.outputs[1], server_side=True))
        self.sent = [0, 0]
        complete = [False, False]
        for _ in range(12):
            for side, endpoint in enumerate(self.tls):
                if not complete[side]:
                    try:
                        endpoint.do_handshake()
                        complete[side] = True
                    except ssl.SSLWantReadError:
                        pass
                self.transfer_records(side)
            if all(complete):
                return
        raise RuntimeError("TLS handshake did not complete")

    def transfer_records(self, side):
        data = self.outputs[side].read()
        if not data:
            return
        receiver = 1 - side
        self.sockets[side].sendall(data)
        self.sent[side] += len(data)
        left = len(data)
        while left:
            piece = self.sockets[receiver].recv(left)
            if not piece:
                raise EOFError("TLS socket closed during a frame")
            self.inputs[receiver].write(piece)
            left -= len(piece)

    def send(self, plaintext, side=0):
        received = bytearray()
        for start in range(0, len(plaintext), CHUNK):
            piece = plaintext[start:start + CHUNK]
            if self.tls[side].write(piece) != len(piece):
                raise ValueError("incomplete TLS write")
            self.transfer_records(side)
            left = len(piece)
            while left:
                block = self.tls[1 - side].read(left)
                if not block:
                    raise EOFError("incomplete TLS read")
                received.extend(block)
                left -= len(block)
        return received


def case_parameters(n, leaves):
    if leaves < 2:
        raise ValueError("the transport case adds a second or later domain")
    old_d = tuple(mask(d) for d in connected_domains(n, leaves - 1))
    new_d = tuple(mask(d) for d in connected_domains(n, leaves))
    old = (0, 1, 4, 3 * leaves)
    stable = (0, 1, 4, 5)
    if not (qualified(mask(old), old_d) and not qualified(mask(old), new_d)
            and qualified(mask(stable), new_d) and qualified(mask(stable), old_d)):
        raise ValueError("invalid demonstration quorum")
    return old, stable


def configure(n, leaves, seed, direction):
    old, stable = case_parameters(n, leaves)
    if direction == "add":
        before, after, src_q, dst_q = leaves - 1, leaves, old, stable
    else:
        before, after, src_q, dst_q = leaves, leaves - 1, stable, old
    cases = {}
    for label, build in METHODS.items():
        source = build(n, before, seed=seed)
        destination = build(n, after, seed=seed + 31)
        source_plan = coefficients(source, src_q)
        destination_plan = coefficients(destination, dst_q)
        blocked = coefficients(destination, old) if direction == "add" else coefficients(source, old)
        if source_plan is None or destination_plan is None or blocked is not None:
            raise ValueError("matrices disagree with the migration policy")
        cases[label] = source, destination, source_plan, destination_plan
    return cases, src_q, dst_q


def receive(frame, expected, totals):
    if FRAME.unpack_from(frame) != expected or len(frame) != FRAME.size + expected[-1]:
        raise ValueError("mismatched epoch, destination or frame size")
    view = memoryview(frame)[FRAME.size:]
    offset = 0
    for key_rows in totals:
        for j, total in enumerate(key_rows):
            incoming = int.from_bytes(view[offset:offset + 32], "little")
            if incoming >= L:
                raise ValueError("noncanonical scalar")
            key_rows[j] = (total + incoming) % L
            offset += 32


def transfer_batch(group, models, source_material, public_keys, links, epoch):
    source, dest, src, dst = models
    n_keys = len(public_keys)
    by_dest = [[[0] * len(rows) for _ in public_keys] for rows in dest.rows]
    before = tuple(sum(link.sent[side] for link in links.values()) for side in (0, 1))
    window = time.perf_counter_ns()
    plaintext, row_payload = 0, 0
    for dealer, weights in src.items():
        material = [secret_rows(dest, dot(weights, key[dealer], L)) for key in source_material]
        for party, rows in enumerate(dest.rows):
            width = len(rows)
            data = b"".join(scalar(s) for key in material for s in key[party])
            expected = (b"FS01", epoch, dealer, party, n_keys, width, n_keys * width * 32)
            if len(data) != expected[-1]:
                raise ValueError("unexpected input length")
            link = links[dealer, party]
            frame = link.send(FRAME.pack(*expected) + data)
            receive(frame, expected, by_dest[party])
            ack = FRAME.pack(b"OK01", epoch, dealer, party, n_keys, width, 0)
            if link.send(ack, side=1) != ack:
                raise ValueError("failed acknowledgement")
            row_payload += len(data)
            plaintext += len(frame) + len(ack)
    distribution = time.perf_counter_ns() - window
    after = tuple(sum(link.sent[side] for link in links.values()) for side in (0, 1))
    verification = time.perf_counter_ns()
    for i, public_key in enumerate(public_keys):
        shares = [party[i] for party in by_dest]
        points = {j: [group.base(value) for value in shares[j]] for j in dst}
        public = weighted_points(group, dst, points)
        if group.sum(public.values()) != public_key:
            raise ValueError("redistribution changed the public key")
        sign(group, public_key, b"transport-example/" + epoch.to_bytes(4, "big"), dst, shares, public)
    verification = time.perf_counter_ns() - verification
    return {"share_payload_bytes": row_payload, "plaintext_with_acks_bytes": plaintext,
            "tls_to_recipients_bytes": after[0] - before[0], "tls_ack_bytes": after[1] - before[1],
            "distribution_ns": distribution, "verification_ns": verification}


def measure_transfers(n, batches, repetitions, transport, seed, configure_case, *, directions=("add", "remove")):
    group = Ristretto()
    rng = random.Random(seed)
    keys = [1 + secrets.randbelow(L - 1) for _ in range(max(batches))]
    public_keys = [group.base(k) for k in keys]
    results = []
    with tempfile.TemporaryDirectory(prefix="sharing-transport-") as certs:
        pair = contexts(Path(certs))
        epoch = 0
        for direction in directions:
            models, source_q, dest_q = configure_case(direction)
            samples = {(batch, method): [] for batch in (batches if direction == "add" else (1,)) for method in models}
            material = {}
            old_shares = {}
            for label, (source, _, _, _) in models.items():
                source_id = id(source)
                if source_id not in old_shares:
                    old_shares[source_id] = [secret_rows(source, key) for key in keys]
                material[label] = old_shares[source_id]
            with contextlib.ExitStack() as stack:
                links = {}
                for i in source_q:
                    for j in range(n):
                        sockets = local_pair(transport)
                        for endpoint in sockets:
                            stack.enter_context(endpoint)
                        links[i, j] = TlsLink(sockets, *pair)
                handshake_bytes = sum(sum(link.sent) for link in links.values())
                for batch in sorted(set(k for k, _ in samples)):
                    for _ in range(repetitions + 1 if direction == "add" else 1):
                        order = list(models)
                        rng.shuffle(order)
                        for method in order:
                            epoch += 1
                            record = transfer_batch(group, models[method], material[method][:batch],
                                                    public_keys[:batch], links, epoch)
                            samples[batch, method].append(record)
                    for method in models:
                        collected = samples[batch, method]
                        measured = collected[1:] if direction == "add" else collected
                        data_keys = ("share_payload_bytes", "plaintext_with_acks_bytes", "tls_to_recipients_bytes", "tls_ack_bytes")
                        counts = {key: measured[0][key] for key in data_keys}
                        if any(row[key] != value for row in measured for key, value in counts.items()):
                            raise ValueError("batch record sizes were not deterministic")
                        _, layout, _, _ = models[method]
                        widths = list(map(len, layout.rows))
                        results.append({"direction": direction, "batch": batch, "layout": method,
                                        "old_quorum": source_q, "new_quorum": dest_q, "symbols": sum(widths),
                                        "peak_symbols_per_key": max(widths), "rows_per_participant": widths,
                                        "authenticated_connections": len(links), "common_handshake_bytes": handshake_bytes,
                                        "same_public_key_checks": batch * len(collected), **counts,
                                        "distribution": summarize([x["distribution_ns"] for x in measured]),
                                        "verification": summarize([x["verification_ns"] for x in measured]),
                                        "draws": measured})
    return {"transport": transport, "tls": "TLS 1.3", "local_workload": "sequential links on one host",
            "python": platform.python_version(), "ssl": ssl.OPENSSL_VERSION, "libsodium": group.version,
            "records": results}


def experiment(n, leaves, batches, repetitions, transport, seed):
    def configure_case(direction):
        return configure(n, leaves, seed, direction)

    measured = measure_transfers(n, batches, repetitions, transport, seed, configure_case)
    domain_count = len(connected_domains(n, leaves))
    forbidden = domain_count * (n - 3) - math.comb(leaves + 1, 2)
    return {"n": n, "leaves": leaves, "original_triples": n // 3, "slack_triples": n // 3 - leaves - 1,
            "seed": seed, "forbidden_fours": forbidden, "authorized_fours": math.comb(n, 4) - forbidden,
            **measured}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=48)
    parser.add_argument("--leaves", type=int, default=3)
    parser.add_argument("--batches", nargs="+", type=int, default=(1, 32))
    parser.add_argument("--repetitions", type=int, default=11)
    parser.add_argument("--transport", choices=("unix", "tcp"), default="unix")
    parser.add_argument("--seed", type=int, default=71)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if min(args.batches) < 1 or max(args.batches) >= 2**16 or args.n >= 2**16 or args.repetitions < 1:
        parser.error("positive repetitions and 16-bit participant/key counts required")
    record = experiment(args.n, args.leaves, args.batches, args.repetitions, args.transport, args.seed)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(record, indent=2) + "\n")
    print(args.output)


if __name__ == "__main__":
    main()
