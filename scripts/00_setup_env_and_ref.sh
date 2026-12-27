#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/osdr_params.env"

mkdir -p "${PROJECT_ROOT}/data/raw" "${REF_DIR}" "${STAR_INDEX_DIR}" \
         "${PROJECT_ROOT}/results/fastqc" "${PROJECT_ROOT}/results/multiqc" \
         "${PROJECT_ROOT}/results/starsolo" "${PROJECT_ROOT}/results/downstream"

echo "[1/4] Checking native tools (STAR, FastQC, MultiQC)..."
for tool_bin in "${PROJECT_ROOT}/.bin/STAR" "${PROJECT_ROOT}/.bin/FastQC/fastqc" "${PROJECT_ROOT}/.bin/multiqc"; do
  if [[ ! -x "${tool_bin}" ]]; then
    echo "ERROR: Missing tool binary: ${tool_bin}" >&2
    exit 1
  fi
done
echo "[2/4] Native tools verified."

echo "[3/4] Downloading Arabidopsis thaliana TAIR10 FASTA & GTF (Ensembl Plants release 59)..."
FASTA_URL="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz"
GTF_URL="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/gtf/arabidopsis_thaliana/Arabidopsis_thaliana.TAIR10.59.gtf.gz"

if [[ ! -f "${GENOME_FASTA}" ]]; then
  curl -fL "${FASTA_URL}" -o "${GENOME_FASTA}.gz"
  gunzip -f "${GENOME_FASTA}.gz"
else
  echo "  -> FASTA already exists: ${GENOME_FASTA}"
fi

if [[ ! -f "${GENOME_GTF}" ]]; then
  curl -fL "${GTF_URL}" -o "${GENOME_GTF}.gz"
  gunzip -f "${GENOME_GTF}.gz"
else
  echo "  -> GTF already exists: ${GENOME_GTF}"
fi

echo "[4/4] Downloading 10x Chromium v3/v3.1 barcode whitelist (3M-february-2018.txt)..."
WHITELIST_URL="https://github.com/f0t1h/3M-february-2018/raw/master/3M-february-2018.txt.gz"
if [[ ! -f "${WHITELIST_FILE}" ]]; then
  curl -fL "${WHITELIST_URL}" -o "${WHITELIST_FILE}.gz"
  gunzip -f "${WHITELIST_FILE}.gz"
else
  echo "  -> Whitelist already exists: ${WHITELIST_FILE}"
fi

echo "Setup complete."
