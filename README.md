# Reproduction artifact

## R12 preprint artifact

For *The Cost of Overlap: Exact Storage in Linear Secret Sharing for
Fault-Domain Policies*, see [the R12 reproduction guide](r12/README.md).
It covers the additional matched-tree comparisons, branching-tree and
path deployment checks, and editable diagrams. The original proof
and deployment inputs remain at the repository root.

## Original proof and deployment artifact

This artifact accompanies *Linear Secret Sharing for Overlapping Fault
Domains: Exact Path Costs and a Separation for Degree-Matched Trees*.
It contains the rank certificates, matrix inputs, and synthetic testbed
records needed for the checks below.

## Run the checks

Use Bash, Python 3.10 or later, GNU coreutils, and libsodium for the
signature and transport modules. All commands here run from the root of
the extracted artifact. The replay of the archived traces is local.

```sh
sha256sum -c --quiet SHA256SUMS
bash verify.sh
```

Use `bash verify.sh proof` or `bash verify.sh deployment` for a smaller
run. The proof group runs the independent checks, the archived certificate
sums, the two cut-closure and representative checks, and the vector checks.
The deployment group checks the archived runtime source checksums,
regenerates the Kubernetes summary, and replays the policy and loopback
records.

| Manuscript result | Inputs and checks |
| --- | --- |
| Theorem 1 and Appendix K | `research/verify_r10_components_independent.py` checks the vector mixed-view witness. `results/component_capacity.json` holds the earlier component fixtures. |
| Appendices D–E | `results/r9_sparse_rank_certificates.json`, `results/r9_anchor_compression.json`, `results/path_seven_extra_bounds.json` and `results/path_geometry_bounds.json`. The R9 and independent geometry checks verify the positive rank sums. |
| Theorem 2 and Appendix V | `results/path_four_edge.json`, `results/path_repeated_lifts_20261202.json`, `results/path_repeated_layout_20261202.json`, and `results/r9_path_interface.json`. The independent cut replay and the archived cut checker both run over the rationals and the Ristretto255 scalar field. |
| Theorem 3 and Appendices W–X | `results/degree_matched_connected_gap_20261202.json` and `research/verify_r10_trees_independent.py`. The independent code enumerates marked small trees and checks quartet summaries. |
| Theorem 4 and Appendix Y | `results/r5_homogeneous_rank_sums_20261202.json` and `results/vector_single_edge_peak_20261202.json`. |
| Appendix M | `results/jctas_four_edge.json` and `jctas_certificate.py`. |
| Appendices O–R | `results/tls-forwarding-scaling-20261202.json` and `results/kubernetes-policy-reconfiguration-20261203/`. The Kubernetes summary uses the 120 normal runs and six early-grant controls in `full.jsonl`. |

To replay the earlier path and tree verifiers, run the archived driver
with the `paths` or `trees` group.

```sh
bash submission/internal-20261202-r6/verify.sh trees
```

## Optional full deployed-matrix replay

The full rank replay covers every coalition through size four for each
archived instance and checks the five-set boundary. It is separate from
the faster check of the experiment log.

```sh
scratch=$(mktemp -d)
PYTHONPATH=.:research python3 -m experiments.policy_reconfiguration.audit \
  results/kubernetes-policy-reconfiguration-20261203/full.jsonl \
  --summary "$scratch/summary.json" --ranks "$scratch/matrix-ranks.json" \
  --rank-checkpoints "$scratch/ranks"
```

Compare the rank output with the archived `matrix-ranks.json` after
removing each record's `seconds` field. The recorded deployment used
directly scoped grants and a single physical host. The privacy argument is
for honest execution, passive observation and timely erasure.
