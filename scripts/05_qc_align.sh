#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/osdr_params.env"
source "${SCRIPT_DIR}/common.sh"

MULTIQC_OUT="${PROJECT_ROOT}/results/multiqc"
mkdir -p "${MULTIQC_OUT}"

echo "[OSDR Step 3b] Compiling STAR alignment MultiQC report..."
run_tool multiqc \
  --interactive --force \
  -n align_multiqc \
  -o "${MULTIQC_OUT}" \
  "${PROJECT_ROOT}/results/starsolo"
