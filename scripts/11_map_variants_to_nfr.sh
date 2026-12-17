#!/usr/bin/env bash
# Run from the project folder with the Histrader conda environment active.
set -euo pipefail
CONFIG="${1:-resources/project.cfg}"
STAGE="${2:-map}"
[[ -f "${CONFIG}" ]] || { echo "FATAL: missing ${CONFIG}" >&2; exit 1; }
source "${CONFIG}"
: "${CONDA_PREFIX:?Activate the Histrader conda environment}"
: "${RESULTS:?}" "${RESOURCES:?}" "${ANTIBODY:?}" "${TREAT_LABEL:?}" "${CTRL_LABEL:?}" "${CHROM_SIZES:?}"
: "${VARIANT_LEAD:?Add the variant settings to project.cfg}"
: "${VARIANT_LOCUS:?}" "${VARIANT_ASSEMBLY:?}"
[[ "${TREAT_LABEL}" != "${CTRL_LABEL}" ]] || { echo 'FATAL: condition labels must differ' >&2; exit 1; }
[[ "${STAGE}" =~ ^(all|map)$ ]] || { echo 'Usage: bash scripts/11_map_variants_to_nfr.sh [config] [map|all]' >&2; exit 1; }
PYTHON="${CONDA_PREFIX}/bin/python"
OUT="${RESULTS}/07_variants"
LD="${VARIANT_LD_TSV:-${RESOURCES}/rs339331_ld.tsv}"
NFR_DIR="${VARIANT_NFR_DIR:-${RESULTS}/03_histrader}"
H3_DIR="${VARIANT_H3_DIR:-${RESULTS}/02_macs2}"
ATAC_DIR="${VARIANT_ATAC_DIR:-${RESULTS}/01b_nfcore_atacseq/bwa/merged_replicate/bigwig}"
R2_MIN="${VARIANT_R2_MIN:-0.8}"
H3_ARGS=(); ATAC_ARGS=(); NFR_ARGS=()
for C in "${TREAT_LABEL}" "${CTRL_LABEL}"; do
  H3_ARGS+=(--h3 "${C}=${H3_DIR}/${ANTIBODY}_${C}.condition.spmr.bw")
  ATAC_ARGS+=(--atac "${C}=${ATAC_DIR}/ATAC_${C}.mRp.clN.bigWig")
  NFR_ARGS+=(--nfr "${C}=${NFR_DIR}/${ANTIBODY}_${C}.all.nfr.bed")
done
mkdir -p "${OUT}"
if [[ "${STAGE}" == all || "${STAGE}" == map ]]; then
  "${PYTHON}" scripts/11_map_variants_to_nfr.py \
    --variants "${LD}" --lead "${VARIANT_LEAD}" --assembly "${VARIANT_ASSEMBLY}" \
    --locus "${VARIANT_LOCUS}" --chrom-sizes "${CHROM_SIZES}" \
    "${NFR_ARGS[@]}" "${H3_ARGS[@]}" "${ATAC_ARGS[@]}" \
    --r2-min "${R2_MIN}" \
    --h3-depletion-min "${VARIANT_H3_DEPLETION_MIN:-1}" \
    --atac-enrichment-min "${VARIANT_ATAC_ENRICHMENT_MIN:-1}" \
    --out "${OUT}"
fi
