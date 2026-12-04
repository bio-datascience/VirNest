#!/usr/bin/env bash
# Example 1: VirNest-MG on a small synthetic protein network with 4 planted groups.
# Run from the repository root with the VirNest environment activated:
#     bash examples/01_minimal/run.sh
set -euo pipefail

EXAMPLE_DIR="examples/01_minimal"
OUT_DIR="${EXAMPLE_DIR}/output"

if [[ ! -d "${EXAMPLE_DIR}" ]]; then
    echo "Run this script from the repository root (${EXAMPLE_DIR} not found)." >&2
    exit 1
fi

export MPLBACKEND=Agg
# The input is committed in data/; make_input.py regenerates it (same files, fixed seed).
python "${EXAMPLE_DIR}/make_input.py"
# run-network refuses a non-empty output directory, so the results of a previous
# run of this example (and only those) are removed first.
rm -rf "${OUT_DIR}"

mkdir -p "${OUT_DIR}"

run() {  # run <name> <options...>
    local name="$1"; shift
    local start=${SECONDS}
    virnest run-network "${EXAMPLE_DIR}/data/network.m8" "${EXAMPLE_DIR}/data/mapping.csv" \
        "${OUT_DIR}/${name}" "$@" > "${OUT_DIR}/${name}.log" 2>&1
    echo "${name}: virnest run-network finished in $((SECONDS - start)) s (log: ${OUT_DIR}/${name}.log)"
}

# VirNest-MG (the default mode), t = 0.1. The synthetic protein families have only
# 5-12 proteins each, so the minimum protein-component size is lowered from 60 to 5.
run virnest_mg --multigraph --distance-type unifrac_unweighted --votu-thresholds 0.1 \
    --min-protein-component-size 5 --seed 42
# VirNest (single protein hierarchy), t = 0.8, for comparison
run virnest --no-multigraph --distance-type unifrac_unweighted --votu-thresholds 0.8 \
    --min-protein-component-size 5 --seed 42

python "${EXAMPLE_DIR}/check_recovery.py" "${OUT_DIR}/virnest_mg"
echo
python "${EXAMPLE_DIR}/check_recovery.py" "${OUT_DIR}/virnest"
