"""Run the Kubernetes experiment and emit one JSON record per verified measurement."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
import hashlib
import json
import platform
import secrets
from threading import Condition, Event, Thread
from time import perf_counter_ns, sleep, time

from linear import RISTRETTO_ORDER as L
from signing_lab import Ristretto, challenge, coefficients, secret_rows, verify_signature

from .kube import Kubernetes
from .policy import (DEFAULT_LAYOUTS, LAYOUTS, SIGNERS, SOURCE, STAGES, digest, forbidden_fours, host, layout_for,
                     layout_wire, order_ranks, order_witness, path_from_grants, summary)
from .wire import call, tls_context


POLL = 0.10
NS_PER_MS = 1_000_000


def emit(kind, **fields):
    print(json.dumps({"record": kind, **fields}, separators=(",", ":")), flush=True)


class DataPlane:
    def __init__(self, tls):
        self.client = tls_context(tls)
        self.pool = ThreadPoolExecutor(max_workers=32)
        self.group = Ristretto()

    def close(self):
        self.pool.shutdown()

    def rpc(self, index, command, **values):
        return call(self.client, host(index), {"command": command, **values})

    def per_signer(self, command, numbers=range(SIGNERS), arguments=None, **values):
        def request(index):
            return self.rpc(index, command, **values, **(arguments(index) if arguments else {}))

        return list(self.pool.map(request, numbers))

    def initialize(self, epoch, layout, size):
        keys = [1 + secrets.randbelow(L - 1) for _ in range(size)]
        public = tuple(self.group.base(key) for key in keys)
        rows = [secret_rows(layout, key) for key in keys]
        keys[:] = [0] * size
        self.per_signer("initialize", epoch=epoch, arguments=lambda i: {"shares": [key[i] for key in rows]})
        for key in rows:
            for holder in key:
                holder[:] = [0] * len(holder)
        return public

    def prepare(self, epoch, layout, size):
        self.per_signer("prepare", epoch=epoch, keys=size, donors=SOURCE,
                        arguments=lambda i: {"width": len(layout.rows[i])})

    def distribute(self, old, epoch, old_plan, layout, size):
        dispatched = self.per_signer("donate", old_plan, old=old, epoch=epoch, layout=layout_wire(layout),
                                     arguments=lambda i: {"weights": old_plan[i]})
        totals = {name: sum(result[name] for result in dispatched) for name in dispatched[0]}
        expected = size * 32 * len(SOURCE) * sum(map(len, layout.rows))
        if totals["share_payload_bytes"] + totals["local_share_bytes"] != expected:
            raise ValueError("inconsistent share byte accounting")
        if totals["links"] != len(SOURCE) * (SIGNERS - 1):
            raise ValueError("unexpected number of remote source-recipient links")
        return totals

    def check_states(self, states, epoch, layout, size, *, only=False):
        for holder, (state, rows) in enumerate(zip(states, layout.rows, strict=True)):
            epochs = state["epochs"]
            want = epochs[str(epoch)]
            if not want["ready"] or (want["keys"], want["width"]) != (size, len(rows)):
                raise ValueError(f"incorrect stored generation at signer {holder}")
            if only and (len(epochs) != 1 or want["received"]):
                raise ValueError(f"retired or temporary state still present at signer {holder}")

    def signature(self, epoch, plan, key, key_id, message):
        request_id = secrets.token_hex(16)
        base = {"epoch": epoch, "key": key_id, "request_id": request_id}
        commits = self.per_signer("commit", plan, arguments=lambda i: {"weights": plan[i]}, **base)
        transcript = bytearray()
        nonces = {}
        public_shares = {}
        for index, commit in zip(plan, commits, strict=True):
            d, e = map(bytes.fromhex, commit["points"])
            public_shares[index] = bytes.fromhex(commit["weighted_public"])
            nonces[index] = (d, e)
            transcript.extend(index.to_bytes(4, "big") + d + e)
        if self.group.sum(tuple(public_shares.values())) != key:
            raise ValueError("the signers' weighted public points changed the key")
        binding = {i: challenge(b"binding", key, message, transcript, i.to_bytes(4, "big")) for i in plan}
        effective = {i: self.group.add(d, self.group.mul(binding[i], e)) for i, (d, e) in nonces.items()}
        nonce = self.group.sum(tuple(effective.values()))
        c = challenge(b"challenge", key, nonce, message)
        replies = self.per_signer("respond", plan, arguments=lambda i: {"binding": binding[i]},
                                  challenge=c, **base)
        responses = [entry["response"] for entry in replies]
        for index, z in zip(plan, responses, strict=True):
            if self.group.base(z) != self.group.add(effective[index], self.group.mul(c, public_shares[index])):
                raise ValueError("signature share verification failed")
        if not verify_signature(self.group, key, message, (nonce, sum(responses) % L)):
            raise ValueError("original public key rejected the aggregate signature")

    def verify_batch(self, epoch, plan, public):
        def verify(item):
            index, key = item
            self.signature(epoch, plan, key, index, f"reconfiguration/{epoch}/{index}".encode())

        with ThreadPoolExecutor(max_workers=6) as verifier:
            list(verifier.map(verify, enumerate(public)))


class Probe:
    """Send continuous, independently verified requests for a stable signing group."""

    def __init__(self, plane, epoch, plan, key):
        self.plane = plane
        self.key = key
        self.route = (epoch, plan)
        self.samples = []
        self.inflight = None
        self.guard = Condition()
        self.done = Event()
        self.thread = Thread(target=self.run, daemon=True)
        self.thread.start()

    def run(self):
        for number in range(1_000_000):
            start = perf_counter_ns()
            with self.guard:
                epoch, plan = self.route
                self.inflight = epoch
            error = None
            try:
                self.plane.signature(epoch, plan, self.key, 0, f"probe/{number}".encode())
            except (OSError, EOFError, RuntimeError, ValueError) as exc:
                error = str(exc)[:180]
            finish = perf_counter_ns()
            with self.guard:
                self.samples.append((start, finish, epoch, error))
                self.inflight = None
                self.guard.notify_all()
            if self.done.wait(max(0.0, POLL - (finish - start) / 1e9)):
                return

    def switch(self, epoch, plan):
        with self.guard:
            retired = self.route[0]
            self.route = (epoch, plan)
            self.guard.wait_for(lambda: self.inflight != retired)

    def observations(self, previous, start):
        with self.guard:
            samples = tuple(self.samples[previous:])
        clean = [finish for _, finish, _, error in samples if error is None]
        failures = [error for _, _, _, error in samples if error is not None]
        max_failure_window = 0
        unsuccessful = None
        for first, finish, _, error in samples:
            if error is not None:
                unsuccessful = first if unsuccessful is None else unsuccessful
                max_failure_window = max(max_failure_window, finish - unsuccessful)
            elif unsuccessful is not None:
                max_failure_window = max(max_failure_window, finish - unsuccessful)
                unsuccessful = None
        return {"interval_ms": POLL * 1000, "attempts": len(samples), "failed": len(failures),
                "max_failure_window_ms": max_failure_window / NS_PER_MS,
                "max_success_gap_ms": max((b - a for a, b in zip(clean, clean[1:])), default=0) / NS_PER_MS,
                "samples": [[(first - start) / NS_PER_MS, (finish - first) / NS_PER_MS, epoch, error]
                            for first, finish, epoch, error in samples]}

    def close(self):
        self.done.set()
        self.thread.join()


class Timer:
    def __init__(self):
        self.start = perf_counter_ns()
        self.phases = {}
        self.events = {}

    @contextmanager
    def phase(self, name):
        start = perf_counter_ns()
        yield
        self.phases[name] = (perf_counter_ns() - start) / NS_PER_MS

    def mark(self, name):
        self.events[name] = (perf_counter_ns() - self.start) / NS_PER_MS


class Experiment:
    def __init__(self, kube, plane, *, measure_rss=False):
        self.kube = kube
        self.plane = plane
        self.policies = set()
        self.status_options = {"measure_rss": True} if measure_rss else {}

    def remove_release_grants(self):
        for preview in (False, True):
            self.kube.change(0, STAGES[-1], preview, add=False)
            self.kube.wait_bindings(0, STAGES[-1], preview, granted=False)

    def start(self, size, method, trial, order):
        self.remove_release_grants()
        self.plane.per_signer("reset")
        live, live_queries = self.kube.snapshot(False)
        preview, preview_queries = self.kube.snapshot(True)
        model = path_from_grants(live)
        if preview != live or model.arcs:
            raise ValueError("the test trial did not start with independent sites")
        initial = 1 + secrets.randbelow((1 << 31) - len(STAGES) - 1)
        layout = layout_for(method, model)
        public = self.plane.initialize(initial, layout, size)
        self.plane.check_states(self.plane.per_signer("status"), initial, layout, size, only=True)
        self.plane.verify_batch(initial, coefficients(layout, SOURCE), public)
        fingerprint = hashlib.sha256(b"".join(public)).hexdigest()
        self.record_policy(model, live, live_queries, preview_queries)
        emit("baseline", trial=trial, order=order, layout=method, key_batch=size, epoch=initial,
             public_key_digest=fingerprint, keys_verified=len(public), stored_per_key=SIGNERS,
             matrix_sha256=digest(layout))
        return initial, model, public, fingerprint

    def record_policy(self, model, grants, live_queries, preview_queries):
        if model in self.policies:
            return
        self.policies.add(model)
        emit("policy", edges=len(model.arcs), grants=grants, live_queries=live_queries, preview_queries=preview_queries,
             **summary(model))

    def run_trial(self, size, method, trial, order, stages):
        generation, model, public, fingerprint = self.start(size, method, trial, order)
        probe = Probe(self.plane, generation, coefficients(layout_for(method, model), SOURCE), public[0])
        try:
            sleep(0.35)
            for k in stages:
                model = self.transition(generation, model, k, public, fingerprint, method, trial, order, probe)
                generation += 1
        finally:
            probe.close()

    def transition(self, old, old_model, k, public, fingerprint, method, trial, order, probe):
        previous = len(old_model.arcs)
        epoch = old + 1
        size = len(public)
        timer = Timer()
        retries_at_start = self.kube.transport_retries
        sample_start = len(probe.samples)
        old_layout = layout_for(method, old_model)
        old_plan = coefficients(old_layout, SOURCE)

        with timer.phase("preview_rbac"):
            self.kube.change(previous, k, True, add=True)
            preview_wait = self.kube.wait_bindings(previous, k, True, granted=True)
            grants, preview_queries = self.kube.snapshot(True)
        with timer.phase("policy_and_layout"):
            new_model = path_from_grants(grants)
            if len(new_model.arcs) != k or not set(old_model.arcs).issubset(new_model.arcs):
                raise ValueError("the effective permission graph is missing expected new grants")
            layout = layout_for(method, new_model)
            plan = coefficients(layout, SOURCE)
            before, witness = order_witness(old_model, new_model)
            old_witness = coefficients(old_layout, witness)
            if old_witness is None or coefficients(layout, witness) is not None or plan is None:
                raise ValueError("the layout does not implement the observed policy")
        timer.mark("preview_verified")

        def enable_live():
            with timer.phase("live_rbac"):
                timer.mark("live_bindings_requested")
                self.kube.change(previous, k, False, add=True)
                wait_checks = self.kube.wait_bindings(previous, k, False, granted=True)
                actual, checks = self.kube.snapshot(False)
                if actual != grants or path_from_grants(actual) != new_model:
                    raise ValueError("live and preview effective permissions differ")
                timer.mark("live_policy_verified")
                return checks, wait_checks

        with timer.phase("old_witness_sign"):
            self.plane.signature(old, old_witness, public[0], 0, f"old-group/{old}".encode())
        early_old_readable = None
        if order == "early":
            live_queries, live_wait = enable_live()
            old_states = self.plane.per_signer("status")
            self.plane.check_states(old_states, old, old_layout, size, only=True)
            early_old_readable = sum(str(old) in node["epochs"] for node in old_states)
            timer.mark("old_generation_present_after_grant")
        with timer.phase("prepare"):
            self.plane.prepare(epoch, layout, size)
        with timer.phase("redistribute"):
            bytes_sent = self.plane.distribute(old, epoch, old_plan, layout, size)
        with timer.phase("verify_staged"):
            staged = self.plane.per_signer("status", **self.status_options)
            self.plane.check_states(staged, old, old_layout, size)
            self.plane.check_states(staged, epoch, layout, size)
            self.plane.verify_batch(epoch, plan, public)
        widths = [sum(value["width"] for value in node["epochs"].values()) for node in staged]
        timer.mark("new_shares_verified")
        with timer.phase("drain_and_erase"):
            probe.switch(epoch, plan)
            timer.mark("signing_route_switched")
            retired = self.plane.per_signer("retain", epoch=epoch, **self.status_options)
            self.plane.check_states(retired, epoch, layout, size, only=True)
            timer.mark("old_and_temporary_state_cleared")
        if order == "safe":
            live_queries, live_wait = enable_live()
        timer.mark("finished")

        # Yield several probes at the new route so each measurement includes recovery evidence.
        sleep(0.35)
        visibility = order_ranks(old_layout, layout, old_plan, before, witness)
        timings = probe.observations(sample_start, timer.start)
        if not any(sample[2] == epoch and sample[3] is None for sample in timings["samples"]):
            raise ValueError("no continuous-service probe verified under the new route")
        self.record_policy(new_model, grants, live_queries, preview_queries)
        memory = {}
        if self.status_options:
            memory["staged_rss_kib"] = [state["rss_kib"] for state in staged]
            memory["retained_rss_kib"] = [state["rss_kib"] for state in retired]
        emit("transition", order=order, trial=trial, layout=method, key_batch=size, epoch=epoch,
             from_edges=previous, edges=k, matrix_sha256=digest(layout), public_key_digest=fingerprint,
             keys_verified=len(public), stable_quorum=SOURCE, witness_old_verified=True,
             witness_new_forbidden=True, withdrawn_four=len(forbidden_fours(new_model) - forbidden_fours(old_model)),
             rank_witness=visibility, early_old_signers=early_old_readable, erase_acks=len(retired),
             steady_symbols=sum(map(len, layout.rows)), steady_peak=max(map(len, layout.rows)),
             staging_symbols=sum(widths), staging_peak=max(widths), counts=bytes_sent,
             preview_reviews=preview_queries + preview_wait, live_reviews=live_queries + live_wait,
             elapsed_ms=timer.events["finished"], phases_ms=timer.phases, event_ms=timer.events, service=timings,
             api_transport_retries=self.kube.transport_retries - retries_at_start,
             **memory)
        return new_model


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tls", default="/tls")
    parser.add_argument("--repetitions", type=int, default=10)
    parser.add_argument("--keys", nargs="+", type=int, default=[1, 32])
    parser.add_argument("--layouts", nargs="+", choices=LAYOUTS, default=list(DEFAULT_LAYOUTS))
    parser.add_argument("--last", choices=STAGES[1:], type=int, default=12)
    parser.add_argument("--order-controls", action="store_true")
    parser.add_argument("--reviews-workers", type=int, default=16)
    parser.add_argument("--measure-rss", action="store_true",
                        help="record signer VmRSS at staged and retained checkpoints")
    args = parser.parse_args()
    if args.repetitions < 1 or any(size < 1 or size > 32 for size in args.keys):
        parser.error("use positive repetitions and key batches in [1, 32]")
    kube = Kubernetes(args.reviews_workers)
    plane = DataPlane(args.tls)
    experiment = Experiment(kube, plane, measure_rss=args.measure_rss)
    started = time()
    stages = tuple(k for k in STAGES[1:] if k <= args.last)
    planned = args.repetitions * len(args.keys) * len(args.layouts) * len(stages)
    controls = len(args.layouts) * len(stages) if args.order_controls else 0
    try:
        inventory = kube.inventory()
        emit("start", safe_planned=planned, early_planned=controls, start_unix=started,
             sites=SIGNERS // 3, signers=SIGNERS, preview_deployments=sum(len(site) for site in inventory[16:]),
             key_batches=args.keys, layouts=args.layouts, transitions=stages, repetitions=args.repetitions,
             python=platform.python_version(), libsodium=plane.group.version, reviews_workers=args.reviews_workers,
             **({"measure_rss": True} if args.measure_rss else {}))
        for rep in range(1, args.repetitions + 1):
            # Counterbalance method ordering within each pair of trials.
            methods = args.layouts if rep % 2 else list(reversed(args.layouts))
            for size in args.keys:
                for method in methods:
                    experiment.run_trial(size, method, rep, "safe", stages)
        if args.order_controls:
            for method in args.layouts:
                experiment.run_trial(1, method, 1, "early", stages)
        experiment.remove_release_grants()
        plane.per_signer("reset")
        emit("complete", safe=planned, early=controls, wall_seconds=time() - started,
             api_transport_retries=kube.transport_retries,
             test_shares_and_release_grants_removed=True)
    except Exception as exc:
        emit("failed", error=repr(exc))
        try:
            experiment.remove_release_grants()
            plane.per_signer("reset")
        except Exception as cleanup:
            emit("cleanup_failed", error=repr(cleanup))
        raise
    finally:
        kube.close()
        plane.close()


if __name__ == "__main__":
    main()
