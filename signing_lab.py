"""Standalone Ristretto arithmetic and honest-execution checks for the artifact."""

import ctypes as ct
import ctypes.util
import hashlib
import secrets
import statistics
import time

from access import mask
from linear import RISTRETTO_ORDER as L, dot


IDENTITY = bytes(32)


class Ristretto:
    def __init__(self):
        library = ct.util.find_library("sodium")
        if library is None:
            raise RuntimeError("libsodium with Ristretto255 support is required")
        lib = ct.CDLL(library)
        if lib.sodium_init() < 0:
            raise RuntimeError("libsodium initialization failed")
        lib.sodium_version_string.restype = ct.c_char_p
        self.version = lib.sodium_version_string().decode("ascii")
        self.base_multiply = lib.crypto_scalarmult_ristretto255_base
        self.multiply = lib.crypto_scalarmult_ristretto255
        self.add_points = lib.crypto_core_ristretto255_add
        for operation, arguments in [(self.base_multiply, 2), (self.multiply, 3), (self.add_points, 3)]:
            operation.argtypes = (ct.c_char_p,) * arguments
            operation.restype = ct.c_int

    @staticmethod
    def call(operation, *args):
        output = ct.create_string_buffer(32)
        if operation(output, *args):
            raise ValueError("libsodium rejected a group operation")
        return output.raw

    def base(self, n):
        return self.call(self.base_multiply, scalar(n)) if n % L else IDENTITY

    def mul(self, n, point):
        return self.call(self.multiply, scalar(n), point) if n % L and point != IDENTITY else IDENTITY

    def add(self, left, right):
        return self.call(self.add_points, left, right)

    def sum(self, points):
        total = IDENTITY
        for point in points:
            total = self.add(total, point)
        return total


def scalar(value):
    return (value % L).to_bytes(32, "little")


def challenge(label, *values):
    digest = hashlib.sha512(b"fault-domain-signing-lab/v1/" + label + b"\0")
    for value in values:
        digest.update(len(value).to_bytes(8, "little"))
        digest.update(value)
    return int.from_bytes(digest.digest(), "little") % L


def coefficients(layout, quorum):
    order = tuple(sorted(quorum))
    if len(set(order)) != len(order):
        raise ValueError("duplicate participant")
    weights = layout.weights(mask(order))
    if weights is None:
        return None
    values, = weights
    result, j = {}, 0
    for i in order:
        length = len(layout.rows[i])
        result[i] = values[j:j + length]
        j += length
    return result


def vector_for(layout, key):
    target, = layout.targets
    if layout.p != L:
        raise ValueError("Ristretto signing requires the matching scalar field")
    vector = [secrets.randbelow(L) for _ in target]
    pivot = next(j for j, value in enumerate(target) if value)
    difference = key - dot(target, vector, L)
    vector[pivot] = (vector[pivot] + difference * pow(target[pivot], -1, L)) % L
    return vector


def secret_rows(layout, key):
    vector = vector_for(layout, key)
    return [[dot(row, vector, L) for row in rows] for rows in layout.rows]


def deal(layout, key, group):
    shares = secret_rows(layout, key)
    return shares, [[group.base(value) for value in node] for node in shares]


def redistribute(source_shares, plan, destination):
    totals = [[0] * len(rows) for rows in destination.rows]
    for i, weights in plan.items():
        shares = secret_rows(destination, dot(weights, source_shares[i], L))
        for total, source in zip(totals, shares, strict=True):
            for l, value in enumerate(source):
                total[l] = (total[l] + value) % L
    return totals


def weighted_points(group, plan, points):
    public = {}
    for node, weights in plan.items():
        terms = [group.mul(w, point) for w, point in zip(weights, points[node], strict=True) if w]
        if not terms:
            raise ValueError("a participating signer has no reconstruction term")
        public[node] = terms[0] if len(terms) == 1 else group.sum(terms)
    return public


def verify_signature(group, key, message, signature):
    r, z = signature
    c = challenge(b"challenge", key, r, message)
    return group.base(z) == group.add(r, group.mul(c, key))


def sign(group, key, message, plan, shares, public):
    nonces = {i: (1 + secrets.randbelow(L - 1), 1 + secrets.randbelow(L - 1)) for i in plan}
    commitments = {i: (group.base(d), group.base(e)) for i, (d, e) in nonces.items()}
    ids = {i: i.to_bytes(4, "big") for i in plan}
    transcript = b"".join(ids[i] + d + e for i, (d, e) in commitments.items())
    binding = {i: challenge(b"binding", key, message, transcript, ids[i]) for i in plan}
    effective = {i: group.add(d, group.mul(binding[i], e)) for i, (d, e) in commitments.items()}
    r = group.sum(effective.values())
    c = challenge(b"challenge", key, r, message)
    responses = {}
    for i, weights in plan.items():
        share = dot(weights, shares[i], L)
        d, e = nonces[i]
        responses[i] = (d + binding[i] * e + c * share) % L
    for i, z in responses.items():
        if group.base(z) != group.add(effective[i], group.mul(c, public[i])):
            raise ValueError("signature share failed verification")
    signature = r, sum(responses.values()) % L
    if not verify_signature(group, key, message, signature):
        raise ValueError("aggregate signature failed verification")
    return signature


def summarize(samples):
    values = sorted(samples)
    return {"n": len(values), "median_us": statistics.median(values) / 1000,
            "p95_us": values[(95 * len(values) + 99) // 100 - 1] / 1000}


def measure(samples, operation, *args):
    start = time.thread_time_ns()
    output = operation(*args)
    samples.append(time.thread_time_ns() - start)
    return output
