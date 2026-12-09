"""Replay live-run logs, audit the deployed matrices, and summarize paired runs."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import combinations, product
import json
from math import comb
import secrets
from pathlib import Path
from statistics import median
from time import perf_counter

from access import mask
from constructions import make_sharing
from linear import RISTRETTO_ORDER as L, dot, rref
from signing_lab import coefficients, secret_rows
from verify_internal_review import audited_transition, evaluate_form
from verify_permission_timeline import view_ranks
from transport_lab import FRAME

from .policy import (SIGNERS, SOURCE, digest, forbidden_fours, layout_for, order_ranks,
                     order_witness, path_from_grants, summary)
from .wire import LENGTH


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_records(file):
    return [json.loads(line) for line in file.read_text().splitlines() if line.strip()]


def trial_id(row):
    return row["order"], row["layout"], row["key_batch"], row["trial"]


def expected_trials(start):
    trials = {("safe", method, keys, rep) for method, keys, rep in product(
        start["layouts"], start["key_batches"], range(1, start["repetitions"] + 1))}
    if start["early_planned"]:
        trials.update(("early", method, 1, 1) for method in start["layouts"])
    return trials


def models_from_log(records, start):
    policies = [record for record in records if record["record"] == "policy"]
    result = {}
    for row in policies:
        model = path_from_grants(row["grants"])
        require(len(model.arcs) == row["edges"] and row["edges"] not in result, "incorrect policy manifest")
        normalized = json.loads(json.dumps(summary(model)))
        require(all(row[k] == value for k, value in normalized.items()), "permission count mismatch")
        require(row["live_queries"] == row["preview_queries"] == 2688, "incomplete named authorization review")
        result[row["edges"]] = model
    require(set(result) == {0, *start["transitions"]}, "missing effective epoch")
    return result


def check_transition(row, before, models):
    old_k, k = row["from_edges"], row["edges"]
    method, keys = row["layout"], row["key_batch"]
    old, new = (layout_for(method, models[index]) for index in (old_k, k))
    require(row["matrix_sha256"] == digest(new), "matrix digest mismatch")
    require(row["public_key_digest"] == before["public_key_digest"] and row["keys_verified"] == keys,
            "missing signatures under the original key")
    require(row["epoch"] == before["epoch"] + 1, "generation discontinuity")
    require(row["preview_reviews"] >= 2688 and row["live_reviews"] >= 2688, "incomplete authorization review")
    require(tuple(row["stable_quorum"]) == SOURCE and row["witness_old_verified"] and row["witness_new_forbidden"],
            "missing stable or withdrawn signing witness")
    withdrawn = forbidden_fours(models[k]) - forbidden_fours(models[old_k])
    require(row["withdrawn_four"] == len(withdrawn) == 176, "unexpected withdrawn quartets")
    widths, old_widths = tuple(map(len, new.rows)), tuple(map(len, old.rows))
    require((row["steady_symbols"], row["steady_peak"]) == (sum(widths), max(widths)), "steady storage mismatch")
    require((row["staging_symbols"], row["staging_peak"]) ==
            (sum(widths) + sum(old_widths), max(a + b for a, b in zip(widths, old_widths))),
            "staging storage mismatch")
    counts = row["counts"]
    links = len(SOURCE) * (SIGNERS - 1)
    local = sum(widths[i] for i in SOURCE) * keys * 32
    remote = sum(widths) * len(SOURCE) * keys * 32 - local
    framed = remote + links * 2 * (FRAME.size + LENGTH.size)
    require(counts["links"] == links and counts["local_share_bytes"] == local and
            counts["share_payload_bytes"] == remote and counts["framed_plaintext_bytes"] == framed and
            counts["tls_data_bytes"] >= framed and counts["tls_handshake_bytes"] > 0, "incorrect wire accounting")
    for phase in ("staged_rss_kib", "retained_rss_kib"):
        if phase in row:
            require(len(row[phase]) == SIGNERS and all(type(x) is int and x > 0 for x in row[phase]),
                    "incorrect signer RSS checkpoint")
    stamps = row["event_ms"]
    require(row["erase_acks"] == SIGNERS and stamps["new_shares_verified"] <= stamps["signing_route_switched"] <=
            stamps["old_and_temporary_state_cleared"], "missing installation or erasure confirmation")
    require(stamps["finished"] == row["elapsed_ms"] and all(ms >= 0 for ms in row["phases_ms"].values()),
            "incorrect phase timing")
    if row["order"] == "safe":
        require(stamps["old_and_temporary_state_cleared"] <= stamps["live_bindings_requested"] <=
                stamps["live_policy_verified"] and row["early_old_signers"] is None, "safe grant gate released early")
    else:
        require(stamps["live_policy_verified"] <= stamps["old_generation_present_after_grant"] <=
                stamps["new_shares_verified"] and row["early_old_signers"] == SIGNERS, "missing early-grant witness")
    a, b = order_witness(models[old_k], models[k])
    ranks = order_ranks(old, new, coefficients(old, SOURCE), a, b)
    require(json.loads(json.dumps(ranks)) == row["rank_witness"], "joint-view rank replay mismatch")
    probe = row["service"]
    samples = probe["samples"]
    require(probe["attempts"] == len(samples) and probe["failed"] == sum(s[3] is not None for s in samples) and
            any(s[0] >= stamps["live_policy_verified"] and s[2] == row["epoch"] and s[3] is None for s in samples),
            "missing verified signing probe after the effective grant")


def verify(records):
    require(records and records[0]["record"] == "start" and records[-1]["record"] == "complete",
            "the Kubernetes job did not finish")
    start, complete = records[0], records[-1]
    require(start["signers"] == start["preview_deployments"] == SIGNERS and start["sites"] == SIGNERS // 3,
            "unexpected live or preview inventory")
    require(complete["test_shares_and_release_grants_removed"], "missing cleanup")
    models = models_from_log(records, start)
    baselines = {}
    transitions = defaultdict(list)
    for row in records:
        if row["record"] == "baseline":
            trial = trial_id(row)
            require(trial not in baselines, "duplicate trial")
            require(row["stored_per_key"] == SIGNERS and row["keys_verified"] == row["key_batch"] and
                    row["matrix_sha256"] == digest(layout_for(row["layout"], models[0])), "invalid baseline")
            baselines[trial] = row
        elif row["record"] == "transition":
            transitions[trial_id(row)].append(row)
    require(set(baselines) == set(transitions) == expected_trials(start), "missing trials")
    orders = Counter()
    for key, rows in transitions.items():
        require([row["edges"] for row in rows] == start["transitions"], "incomplete trial")
        for before, row, old_k in zip((baselines[key], *rows[:-1]), rows, (0, *start["transitions"][:-1]), strict=True):
            require(row["from_edges"] == old_k, "wrong previous policy")
            check_transition(row, before, models)
            orders[row["order"]] += 1
    for order in ("safe", "early"):
        require(complete[order] == orders[order] == start[f"{order}_planned"], f"incomplete {order} experiments")
    return models, [row for trial in transitions.values() for row in trial]


def shamir_controls(models):
    controls = {}
    for t in (4, 5):
        target = (1,) + (0,) * (t - 1)
        controls[t] = make_sharing(L, target, (((i ** d for d in range(t)),)
                                              for i in range(1, SIGNERS + 1)))
    result = []
    for k, model in sorted(models.items()):
        forbidden = min(forbidden_fours(model))
        bad = tuple(i for i in range(SIGNERS) if (1 << i) & forbidden)
        new_key = 1 + secrets.randbelow(L - 1)
        def reconstructs(layout, people):
            material = secret_rows(layout, new_key)
            weights = coefficients(layout, people)
            if weights is None:
                return False
            return sum(dot(weights[i], material[i], L) for i in people) % L == new_key

        wrong_accept = reconstructs(controls[4], bad)
        valid = mask(SOURCE)
        respects_four = reconstructs(controls[5], SOURCE)
        accepts_five = reconstructs(controls[5], (*SOURCE, SIGNERS - 1))
        require(valid not in forbidden_fours(model) and wrong_accept and not respects_four and accepts_five,
                "the Shamir controls no longer have the intended policy mismatch")
        result.append({"edges": k, "example_forbidden_four": bad, "shamir_4_reconstructed_test_key": wrong_accept,
                       "example_authorized_four": SOURCE, "shamir_5_reconstructed_from_four": respects_four,
                       "shamir_5_reconstructed_from_five": accepts_five, **{
                           name: summary(model)[name] for name in ("shamir_4_false_accepts", "shamir_5_false_rejects")}})
    return result


def longitudinal_trace(method, models, activation, *, early):
    edges = sorted(models)
    before, after = order_witness(models[edges[edges.index(activation) - 1]], models[activation])
    layouts = [layout_for(method, models[k]) for k in edges]
    start = len(layouts[0].targets[0])
    variables = start + len(SOURCE) * sum(len(layout.targets[0]) - 1 for layout in layouts[1:])
    state = tuple(tuple(int(i == j) for j in range(variables)) for i in range(start))
    target = evaluate_form(layouts[0].targets[0], state)
    observations = []
    for k, old, new in zip(edges[1:], layouts[:-1], layouts[1:], strict=True):
        in_transition = after if (k > activation or (early and k == activation)) else before
        state, exposed, start = audited_transition(
            state, old, new, coefficients(old, SOURCE), in_transition, variables, start)
        observations.extend(exposed)
        after_switch = after if k >= activation else before
        observations.extend(evaluate_form(row, state) for row in new.group_rows(mask(after_switch)))
    require(start == variables and evaluate_form(layouts[-1].targets[0], state) == target,
            "the multi-epoch replay changed the target")
    return view_ranks(observations, target, L)


def privacy_controls(models, methods):
    rows = []
    for method, activation in product(methods, sorted(models)[1:]):
        safe = longitudinal_trace(method, models, activation, early=False)
        early = longitudinal_trace(method, models, activation, early=True)
        require(not safe["recovers_key"] and early["recovers_key"], "unexpected multi-epoch observation ranks")
        rows.append({"layout": method, "first_granted_before_edges": activation, "safe": safe, "early": early})
    return rows


def contains_target(layout, people):
    rows = tuple(row for i in people for row in layout.rows[i])
    matrix, pivots = rref(rows, L)
    target = layout.targets[0]
    return all((value - sum(target[pivot] * row[column] for pivot, row in zip(pivots, matrix))) % L == 0
               for column, value in enumerate(target) if column not in pivots)


def field_audit(task):
    method, k, model = task
    started = perf_counter()
    layout = layout_for(method, model)
    denied = forbidden_fours(model)
    counts = [0, 0]
    for size in range(5):
        for people in combinations(range(SIGNERS), size):
            authorized = size == 4 and mask(people) not in denied
            if contains_target(layout, people) != authorized:
                raise ValueError(f"{method}/{k}: rank disagrees with the policy for {people}")
            counts[authorized] += 1
    fives_checked = 0
    if method == "affine":
        for group in combinations((1 << i for i in range(SIGNERS)), 5):
            full = sum(group)
            if all((full ^ bit) in denied for bit in group):
                raise ValueError("a valid five-set contains no validated four-set")
        fives_checked = comb(SIGNERS, 5)
    return {"layout": method, "edges": k, "matrix_sha256": digest(layout),
            "five_sets_checked": fives_checked, "seconds": perf_counter() - started,
            "forbidden_checked": counts[0], "authorized_checked": counts[1],
            "symbols": sum(map(len, layout.rows)), "max": max(map(len, layout.rows))}


def check_matrices(models, args, methods=("affine", "exact")):
    arguments = [("affine", k, model) for k, model in models.items()]
    arguments += [(method, k, model) for method in methods if method != "affine"
                  for k, model in models.items() if k]
    checkpoint = args.rank_checkpoints
    if checkpoint:
        checkpoint.mkdir(parents=True, exist_ok=True)
    reports = {}
    pending = []
    for method, k, model in arguments:
        sha = digest(layout_for(method, model))
        file = checkpoint / f"{method}-{k}-{sha}.json" if checkpoint else None
        if file and file.exists():
            reports[method, k] = json.loads(file.read_text())
        else:
            pending.append(((method, k, model), file))
    if pending:
        with ProcessPoolExecutor(max_workers=args.jobs) as pool:
            work = {pool.submit(field_audit, arguments): path for arguments, path in pending}
            for future in as_completed(work):
                report = future.result()
                method, k = report["layout"], report["edges"]
                reports[method, k] = report
                if work[future]:
                    path = work[future]
                    scratch = path.with_suffix(".tmp")
                    scratch.write_text(json.dumps(report) + "\n")
                    scratch.replace(path)
                print(f"Rank audit {method}/{k}: {report['seconds']:.1f}s", flush=True)
    return [reports[method, k] for method, k, _ in arguments]


def distribution(values):
    return {"min": min(values), "median": median(values), "max": max(values)}


def summarize(records, rows):
    safe = [row for row in rows if row["order"] == "safe"]
    cells = defaultdict(list)
    pairs = defaultdict(dict)
    for row in safe:
        key = row["key_batch"], row["edges"]
        cells[(*key, row["layout"])].append(row)
        pairs[(*key, row["trial"])][row["layout"]] = row
    summary_rows = []
    for (keys, k, layout), group in sorted(cells.items()):
        summary_rows.append({"key_batch": keys, "edges": k, "layout": layout, "n": len(group),
                             "elapsed_ms": distribution([row["elapsed_ms"] for row in group]),
                             "phases_ms": {name: distribution([row["phases_ms"][name] for row in group])
                                           for name in group[0]["phases_ms"]},
                             "storage": group[0]["steady_symbols"], "staging_storage": group[0]["staging_symbols"],
                             "staging_peak": group[0]["staging_peak"],
                             "counts": {name: distribution([row["counts"][name] for row in group])
                                        for name in group[0]["counts"]},
                             "tls_total_bytes": distribution([row["counts"]["tls_data_bytes"] +
                                                              row["counts"]["tls_handshake_bytes"] for row in group]),
                             "probe_attempts": sum(row["service"]["attempts"] for row in group),
                             "probe_failures": sum(row["service"]["failed"] for row in group),
                             "max_probe_failure_window_ms": max(row["service"]["max_failure_window_ms"] for row in group),
                             "worst_probe_success_gap_ms": max(row["service"]["max_success_gap_ms"] for row in group)})
    effects = {base: defaultdict(list) for base in ("affine", "rootward", "peak2")}
    for (keys, k, _), paired in pairs.items():
        for base, comparisons in effects.items():
            if base not in paired or "exact" not in paired:
                continue
            a, b = paired[base], paired["exact"]
            fields = {"elapsed_ms": a["elapsed_ms"] - b["elapsed_ms"],
                      "redistribute_ms": a["phases_ms"]["redistribute"] - b["phases_ms"]["redistribute"],
                      "tls_total_bytes": (a["counts"]["tls_data_bytes"] + a["counts"]["tls_handshake_bytes"] -
                                          b["counts"]["tls_data_bytes"] - b["counts"]["tls_handshake_bytes"]),
                      }
            comparisons[(keys, k)].append(fields)
    result = {"safe": records[-1]["safe"], "early": records[-1]["early"],
              "wall_seconds": records[-1]["wall_seconds"], "cells": summary_rows}
    for base, comparisons in effects.items():
        if comparisons or base == "affine":
            result[f"{base}_minus_exact_paired"] = [
                {"key_batch": keys, "edges": k, "n": len(values),
                 **{name: distribution([row[name] for row in values]) for name in values[0]}}
                for (keys, k), values in sorted(comparisons.items())]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--summary", type=Path)
    parser.add_argument("--ranks", type=Path)
    parser.add_argument("--jobs", type=int, default=7)
    parser.add_argument("--rank-checkpoints", type=Path)
    args = parser.parse_args()
    records = read_records(args.log)
    models, rows = verify(records)
    result = summarize(records, rows)
    result["shamir_policy_controls"] = shamir_controls(models)
    result["longitudinal_order_controls"] = privacy_controls(models, records[0]["layouts"])
    if args.summary:
        args.summary.write_text(json.dumps(result, indent=2) + "\n")
    if args.ranks:
        reports = check_matrices(models, args, methods=records[0]["layouts"])
        args.ranks.write_text(json.dumps(reports, indent=2) + "\n")
    print(f"Verified {result['safe']} safe and {result['early']} early transitions")


if __name__ == "__main__":
    main()
