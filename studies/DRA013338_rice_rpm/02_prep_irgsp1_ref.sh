#!/usr/bin/env bash
# Download Oryza sativa Japonica IRGSP-1.0 (Ensembl Plants release 59) and build STAR index.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# shellcheck source=../../integration/config/bulk_params.env
source "${REPO_ROOT}/integration/config/bulk_params.env"
# shellcheck source=../../scripts/common.sh
source "${REPO_ROOT}/scripts/common.sh"

mkdir -p "${IRGSP1_REF_DIR}" "${IRGSP1_STAR_INDEX}"

BASE_URL="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-${ENSEMBL_PLANTS_RELEASE}"
FASTA_URL="${BASE_URL}/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz"
GTF_URL="${BASE_URL}/gtf/oryza_sativa/Oryza_sativa.IRGSP-1.0.${ENSEMBL_PLANTS_RELEASE}.gtf.gz"

if [[ ! -f "${IRGSP1_FASTA}" ]]; then
  echo "[IRGSP-1.0] Downloading genome FASTA..."
  curl -L --fail -o "${IRGSP1_FASTA}.gz" "${FASTA_URL}"
  gunzip -f "${IRGSP1_FASTA}.gz"
fi

if [[ ! -f "${IRGSP1_GTF}" ]]; then
  echo "[IRGSP-1.0] Downloading GTF annotation..."
  curl -L --fail -o "${IRGSP1_GTF}.gz" "${GTF_URL}"
  gunzip -f "${IRGSP1_GTF}.gz"
fi

if [[ ! -f "${IRGSP1_STAR_INDEX}/SA" ]]; then
  echo "[IRGSP-1.0] Building STAR genome index (threads=${THREADS})..."
  run_docker "${STAR_IMAGE}" STAR \
    --runMode genomeGenerate \
    --runThreadN "${THREADS}" \
    --genomeDir "${IRGSP1_STAR_INDEX}" \
    --genomeFastaFiles "${IRGSP1_FASTA}" \
    --sjdbGTFfile "${IRGSP1_GTF}" \
    --sjdbOverhang "${IRGSP1_SJDB_OVERHANG}" \
    --genomeSAindexNbases "${IRGSP1_SA_INDEX_NBASES}" \
    --limitGenomeGenerateRAM "${STAR_GENOME_RAM_LIMIT}"
else
  echo "[IRGSP-1.0] STAR index already exists at ${IRGSP1_STAR_INDEX}"
fi
