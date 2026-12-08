#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/../.."
export PYTHONDONTWRITEBYTECODE=1

run() {
    printf '\n$ %s\n' "$*"
    "$@"
}

run python3 research/verify_r10_components_independent.py
run python3 research/verify_r10_path_independent.py
run python3 research/verify_r10_path_independent.py --ristretto
run python3 research/verify_r10_path_geometry_independent.py
run python3 research/verify_r10_trees_independent.py --max-sites 5
