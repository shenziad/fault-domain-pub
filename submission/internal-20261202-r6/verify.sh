#!/usr/bin/env bash
set -euo pipefail

if [[ $# -gt 1 ]]; then
    printf 'Usage: bash %s [all|paths|trees|vector|policy|transport]\n' "$0" >&2
    exit 2
fi

cd "$(dirname "${BASH_SOURCE[0]}")/../.."
export PYTHONDONTWRITEBYTECODE=1
export PYTHONPATH="$PWD"
reports=$(mktemp -d)
trap 'rm -rf -- "$reports"' EXIT

compare() {
    local script="$1" record="$2"
    shift 2
    printf 'Checking %s\n' "$record"
    python3 "$script" --output "$reports/$record" "$@"
    cmp "$reports/$record" "results/$record"
}

paths() {
    compare research/check_path_width_language.py path_width_language_20261202.json --max-sites 64
    compare research/verify_path_interfaces.py path_interfaces_independent_20261202.json
    compare research/verify_five_edge_path.py path_five_edge_20261202.json
    compare research/verify_six_edge_path.py path_six_edge_20261202.json
    compare research/verify_seven_eight_edge_paths.py path_seven_eight_edge_20261202.json
    printf 'Checking path representatives and projected examples\n'
    local runner=research/verify_repeated_path_layout.py
    python3 "$runner" --output "$reports/rational.json"
    python3 "$runner" --ristretto --output "$reports/ristretto.json"
    python3 "$runner" --examples --output "$reports/examples.json"
    python3 - "$reports" <<'PYTHON'
from json import loads
from pathlib import Path
import sys

root = Path(sys.argv[1])
archive = loads(Path("results/path_repeated_layout_20261202.json").read_text())
for mode in ("rational", "ristretto", "examples"):
    actual = loads((root / f"{mode}.json").read_text())
    if actual != archive[mode]:
        raise SystemExit(f"Mismatch in repeated path check ({mode})")
PYTHON
}

trees() {
    compare verify_components.py component_capacity.json
    compare verify_connected_separation.py acns_connected_separation_20261201.json
    compare research/verify_discounted_rootward_trees.py degree_matched_connected_gap_20261202.json
}

vector() {
    compare research/verify_r5_foundations.py r5_foundations_independent_20261202.json
    compare research/verify_homogeneous_sums.py r5_homogeneous_rank_sums_20261202.json
    compare research/verify_vector_single_edge.py vector_single_edge_peak_20261202.json
}

policy() {
    python3 jctas_certificate.py --verify results/jctas_four_edge.json
    compare verify_comparisons.py acns_comparisons_20261130_r2.json
    compare verify_permission_timeline.py acns_permission_timeline_20261201_r5.json
}

transport() {
    python3 transport_forwarding.py --verify results/tls-forwarding-four-edge-48.json
    python3 - <<'PYTHON'
from json import loads
from pathlib import Path
from statistics import median

from transport_forwarding import verify

archive = loads(Path("results/tls-forwarding-scaling-20261202.json").read_text())
cells = archive["completed_cells"]
assert [(c["raw"]["participants"], c["raw"]["keys"]) for c in cells] == [
    tuple(pair) for pair in archive["requested_grid"]
]
for cell in cells:
    verify(cell["raw"])
    layouts = cell["raw"]["layouts"]
    for name, layout in layouts.items():
        stats = cell["summary"][name]
        timings = layout["elapsed_ns"]
        assert stats["distribution_median_ms"] == median(timings["distribution_repetitions"]) / 1e6
        assert stats["sequential_socket_and_handshake_ms"] == timings["sequential_socket_and_handshake"] / 1e6
        for metric, column in (("warm", "warm_tls_bytes"), ("with_setup", "with_setup_bytes")):
            reduction = 100 * (1 - layout[column] / layouts["direct"][column])
            assert stats[f"{metric}_byte_saving_pct"] == reduction
print(f"Verified {len(cells)} archived TCP loopback measurements")
PYTHON
}

case "${1:-all}" in
    all) paths; trees; vector; policy; transport ;;
    paths|trees|vector|policy|transport) "$1" ;;
    *) printf 'Unknown check group: %s\n' "$1" >&2; exit 2 ;;
esac
