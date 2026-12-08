#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$PWD:$PWD/research"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
experiment=results/kubernetes-policy-reconfiguration-20261203

proof() {
    bash submission/internal-20261205-r11/verify.sh
    python3 research/verify_r9_sparse_ranks.py
    python3 research/verify_r9_anchor_compression.py
    python3 research/verify_r9_path_interface.py --output "$work/path-interface.json"
    cmp "$work/path-interface.json" results/r9_path_interface.json
    python3 research/verify_r9_path_templates.py --output "$work/path-templates.json"
    cmp "$work/path-templates.json" results/r9_path_templates.json
    bash submission/internal-20261202-r6/verify.sh vector
}

deployment() {
    sha256sum -c --quiet "$experiment/runtime-source.sha256"
    python3 -m experiments.policy_reconfiguration.audit \
        "$experiment/full.jsonl" --summary "$work/kubernetes-summary.json"
    cmp "$work/kubernetes-summary.json" "$experiment/summary.json"
    bash submission/internal-20261202-r6/verify.sh policy
    bash submission/internal-20261202-r6/verify.sh transport
}

case "$*" in
    "") proof; deployment ;;
    proof) proof ;;
    deployment) deployment ;;
    *) printf 'Usage: bash verify.sh [proof|deployment]\n' >&2; exit 2 ;;
esac
printf 'Verification passed.\n'
