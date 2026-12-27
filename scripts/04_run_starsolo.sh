#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <sample_id>" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/osdr_params.env"
source "${SCRIPT_DIR}/common.sh"

load_sample_row "$1"
OUT_PREFIX="${PROJECT_ROOT}/results/starsolo/${SAMPLE_ID}/${SAMPLE_ID}_"
mkdir -p "$(dirname "${OUT_PREFIX}")"

# OSDR GL-DPPD-7111 Step 3a: STARsolo with CellRanger4-matching parameters
# Note: --readFilesIn order is <cDNA_R2> <Barcode_UMI_R1>
SAM_ARGS=(--outSAMtype "${OUT_SAM_TYPE}")
if [[ "${OUT_SAM_TYPE}" != "None" ]]; then
  SAM_ARGS+=(--outSAMattributes NH HI nM AS CR UR GX GN sS sQ sM)
fi

echo "[OSDR Step 3a] Running STARsolo for ${SAMPLE_ID} (expected_cells=${EXPECTED_CELLS}, UMI_len=${SOLO_UMI_LEN})..."
run_tool STAR \
  --runThreadN "${THREADS}" \
  --genomeDir "${STAR_INDEX_DIR}" \
  --soloType CB_UMI_Simple \
  --clipAdapterType CellRanger4 \
  --outFilterScoreMin 30 \
  --soloCBmatchWLtype 1MM_multi_Nbase_pseudocounts \
  --soloUMIfiltering MultiGeneUMI_CR \
  --soloUMIdedup 1MM_CR \
  --soloUMIlen "${SOLO_UMI_LEN}" \
  --soloBarcodeReadLength 0 \
  --soloCellFilter EmptyDrops_CR "${EXPECTED_CELLS}" 0.99 10 45000 90000 500 0.01 20000 0.01 10000 \
  --soloMultiMappers EM \
  "${SAM_ARGS[@]}" \
  --soloFeatures Gene GeneFull \
  --readFilesCommand gzip -cd \
  --soloCBwhitelist "${WHITELIST_FILE}" \
  --outFileNamePrefix "${OUT_PREFIX}" \
  --readFilesIn "${R2_LOCAL}" "${R1_LOCAL}"

MATRIX_CHECK="${OUT_PREFIX}Solo.out/Gene/filtered/matrix.mtx"
if [[ ! -f "${MATRIX_CHECK}" ]]; then
  echo "ERROR: Expected STARsolo output missing: ${MATRIX_CHECK}" >&2
  exit 1
fi

echo "STARsolo completed for ${SAMPLE_ID}. Summary:"
cat "${OUT_PREFIX}Solo.out/Gene/Summary.csv"

if [[ "${CLEANUP_RAW_FASTQ}" == "true" ]]; then
  echo "CLEANUP_RAW_FASTQ=true: removing ${R1_LOCAL} and ${R2_LOCAL} to free disk space."
  rm -f "${R1_LOCAL}" "${R2_LOCAL}"
fi
