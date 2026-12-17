#!/usr/bin/env bash
# Group NFRs by H3K27ac change (gained, lost, shared; protocol steps 27-32).
set -e

source resources/project.cfg
HT="${RESULTS}/03_histrader"
DB="${RESULTS}/04_simple_h3k27ac_change"
OUT="${RESULTS}/05_nfr_sets"; mkdir -p "${OUT}"
BEDTOOLS="${CONDA_PREFIX}/bin/bedtools"

# --- condition-level NFR sets -------------------------------------------
# HisTrader was run once per condition using the canonical condition-level
# peaks and signal selected in steps 12-17.
for COND in "${CTRL_LABEL}" "${TREAT_LABEL}"; do
  for MODE in all maxvalley; do
    cp "${HT}/${ANTIBODY}_${COND}.${MODE}.nfr.bed" \
       "${OUT}/${COND}.${MODE}.nfr.condition.bed"
  done
done

# --- assign NFRs to gained / lost / background --------------------------
# Gained and shared peaks are represented by treated-condition NFRs. Lost
# peaks are control-specific, so their NFRs must come from the control
# HisTrader call. -f 1.0: the NFR must lie entirely inside the region.
"${BEDTOOLS}" intersect -u -f 1.0 \
    -a "${OUT}/${TREAT_LABEL}.maxvalley.nfr.condition.bed" \
    -b "${DB}/gained_peaks.bed" \
  > "${OUT}/nfr.gained.bed"

"${BEDTOOLS}" intersect -u -f 1.0 \
    -a "${OUT}/${CTRL_LABEL}.maxvalley.nfr.condition.bed" \
    -b "${DB}/lost_peaks.bed" \
  > "${OUT}/nfr.lost.bed"

"${BEDTOOLS}" intersect -u -f 1.0 \
    -a "${OUT}/${TREAT_LABEL}.maxvalley.nfr.condition.bed" \
    -b "${DB}/background_peaks.bed" \
  > "${OUT}/nfr.background.bed"

for CAT in gained lost background; do
  if [ ! -s "${OUT}/nfr.${CAT}.bed" ]; then
    echo "ERROR: no ${CAT} NFRs were found" >&2
    exit 1
  fi
  echo -e "${CAT}\t$(wc -l < "${OUT}/nfr.${CAT}.bed")"
done

# --- treated-specific / shared / control-specific NFR overlap -----------
"${BEDTOOLS}" intersect -v -a "${OUT}/${TREAT_LABEL}.all.nfr.condition.bed" \
  -b "${OUT}/${CTRL_LABEL}.all.nfr.condition.bed" > "${OUT}/venn.${TREAT_LABEL}_only.bed"
"${BEDTOOLS}" intersect -v -a "${OUT}/${CTRL_LABEL}.all.nfr.condition.bed" \
  -b "${OUT}/${TREAT_LABEL}.all.nfr.condition.bed" > "${OUT}/venn.${CTRL_LABEL}_only.bed"
"${BEDTOOLS}" intersect -u -a "${OUT}/${TREAT_LABEL}.all.nfr.condition.bed" \
  -b "${OUT}/${CTRL_LABEL}.all.nfr.condition.bed" > "${OUT}/venn.shared.bed"
wc -l "${OUT}"/venn.*.bed

# --- optional: NFR sequences for other motif tools (not used later) -----
for CAT in gained background; do
  "${BEDTOOLS}" getfasta -fi "${GENOME_FA}" -bed "${OUT}/nfr.${CAT}.bed" \
    -fo "${OUT}/nfr.${CAT}.fa"
done

echo "NFR sets are in ${OUT}/"
