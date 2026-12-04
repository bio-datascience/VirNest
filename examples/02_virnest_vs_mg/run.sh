#!/usr/bin/env bash
# Example 2: VirNest vs VirNest-MG (UniFrac and Jaccard) on a 405-contig IBD subset.
# Run from the repository root with the VirNest environment activated:
#     bash examples/02_virnest_vs_mg/run.sh
set -euo pipefail

EXAMPLE_DIR="examples/02_virnest_vs_mg"
DATA_DIR="tests/regression/data/ibd_subset"
OUT_DIR="${EXAMPLE_DIR}/output"
NETWORK="${DATA_DIR}/protein_network.tab.gz"
MAPPING="${DATA_DIR}/protein_mapping.csv.gz"

if [[ ! -f "${NETWORK}" ]]; then
    echo "Run this script from the repository root (${NETWORK} not found)." >&2
    exit 1
fi

export MPLBACKEND=Agg
# run-network refuses a non-empty output directory, so the results of a previous
# run of this example (and only those) are removed first.
rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"

run() {  # run <name> <options...>
    local name="$1"; shift
    echo "== ${name}: virnest run-network <network> <mapping> ${OUT_DIR}/${name} $*"
    local start=${SECONDS}
    virnest run-network "${NETWORK}" "${MAPPING}" "${OUT_DIR}/${name}" "$@" \
        > "${OUT_DIR}/${name}.log" 2>&1
    echo "   finished in $((SECONDS - start)) s (log: ${OUT_DIR}/${name}.log)"
}

# VirNest: one protein hierarchy, one distance matrix, gene-sharing network at t = 0.8
run virnest_unifrac   --no-multigraph --distance-type unifrac_unweighted --votu-thresholds 0.8 --seed 42
run virnest_jaccard   --no-multigraph --distance-type jaccard            --votu-thresholds 0.8 --seed 42
# VirNest-MG: one distance matrix per protein component, multigraph at t = 0.1
run virnestmg_unifrac --multigraph    --distance-type unifrac_unweighted --votu-thresholds 0.1 --seed 42
run virnestmg_jaccard --multigraph    --distance-type jaccard            --votu-thresholds 0.1 --seed 42

python "${EXAMPLE_DIR}/compare.py" "${OUT_DIR}" "${MAPPING}"
