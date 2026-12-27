#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/osdr_params.env"
source "${SCRIPT_DIR}/common.sh"

mkdir -p "${STAR_INDEX_DIR}"

if [[ -f "${STAR_INDEX_DIR}/SAindex" && -f "${STAR_INDEX_DIR}/Genome" ]]; then
  echo "STAR index already exists at ${STAR_INDEX_DIR}. Skipping."
  exit 0
fi

echo "Building STAR index for TAIR10 (threads=${THREADS}, SAindex=${SA_INDEX_NBASES}, overhang=${SJDB_OVERHANG})..."
run_tool STAR \
  --runThreadN "${THREADS}" \
  --runMode genomeGenerate \
  --limitGenomeGenerateRAM "${STAR_GENOME_RAM_LIMIT}" \
  --genomeSAindexNbases "${SA_INDEX_NBASES}" \
  --genomeDir "${STAR_INDEX_DIR}" \
  --genomeFastaFiles "${GENOME_FASTA}" \
  --sjdbGTFfile "${GENOME_GTF}" \
  --sjdbOverhang "${SJDB_OVERHANG}"

echo "STAR index built at ${STAR_INDEX_DIR}"
