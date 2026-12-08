#!/usr/bin/env bash
set -euo pipefail
experiment_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
artifact_dir=$(cd -- "$experiment_dir/../.." && pwd)
context_dir=${1:?supply a new or empty build context directory}
mkdir -p "$context_dir"/{research,results,experiments/policy_reconfiguration}
cp "$artifact_dir"/*.py "$context_dir/"
cp "$artifact_dir"/research/*.py "$context_dir/research/"
cp "$artifact_dir"/results/{path_two_edge,path_three_edge,path_four_edge,path_seven_eight_edge_20261202,path_repeated_lifts_20261202}.json "$context_dir/results/"
cp "$experiment_dir"/*.py "$context_dir/experiments/policy_reconfiguration/"
cp "$experiment_dir/Dockerfile" "$context_dir/"
