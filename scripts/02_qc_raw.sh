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
FASTQC_OUT="${PROJECT_ROOT}/results/fastqc/${SAMPLE_ID}"
MULTIQC_OUT="${PROJECT_ROOT}/results/multiqc"
mkdir -p "${FASTQC_OUT}" "${MULTIQC_OUT}"

echo "[OSDR Step 1a] Running FastQC for ${SAMPLE_ID}..."
run_tool fastqc \
  -t "${THREADS}" \
  -o "${FASTQC_OUT}" \
  "${R1_LOCAL}" "${R2_LOCAL}"

echo "[OSDR Step 1b] Compiling MultiQC raw report..."
run_tool multiqc \
  --interactive --force \
  -n raw_multiqc \
  -o "${MULTIQC_OUT}" \
  "${PROJECT_ROOT}/results/fastqc"
