#!/usr/bin/env bash
# Example 3: VirNest-MG from contig sequences (Prodigal + MMseqs2) on 425 real IBD virome
# contigs, with a contig abundance matrix that is aggregated to vOTUs.
# Run from the repository root with the VirNest environment activated:
#     bash examples/03_real_virome/run.sh
set -euo pipefail

EXAMPLE_DIR="examples/03_real_virome"
OUT_DIR="${EXAMPLE_DIR}/output"
CONTIGS="${EXAMPLE_DIR}/data/contigs.fasta.gz"
ABUNDANCE="${EXAMPLE_DIR}/data/abundance.tsv.gz"

if [[ ! -f "${CONTIGS}" ]]; then
    echo "Run this script from the repository root (${CONTIGS} not found)." >&2
    exit 1
fi

export MPLBACKEND=Agg
# run-pipeline re-uses (skips) steps whose outputs already exist in the output directory,
# so the results of a previous run of this example (and only those) are removed first.
rm -rf "${OUT_DIR}"
mkdir -p "${OUT_DIR}"

start=${SECONDS}
virnest run-pipeline "${CONTIGS}" "${OUT_DIR}" \
    --multigraph \
    --distance-type unifrac_unweighted \
    --votu-thresholds 0.1 \
    --abundance-matrix "${ABUNDANCE}" \
    --seed 42 \
    > "${OUT_DIR}/run.log" 2>&1
echo "virnest run-pipeline finished in $((SECONDS - start)) s (log: ${OUT_DIR}/run.log)"

python "${EXAMPLE_DIR}/summarize.py" "${OUT_DIR}" "${EXAMPLE_DIR}/data/source_groups.csv"
