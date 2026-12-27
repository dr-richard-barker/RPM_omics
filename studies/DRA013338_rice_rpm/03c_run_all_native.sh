#!/usr/bin/env bash
# Driver: build IRGSP-1.0 reference (native STAR) if needed, then stream all DRA013338 runs one at a time,
# then aggregate STAR GeneCounts into a count matrix and run MultiQC.
# Resumable: completed runs (ReadsPerGene.out.tab present) are skipped.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
# shellcheck source=../../integration/config/bulk_params.env
source "${REPO_ROOT}/integration/config/bulk_params.env"
# shellcheck source=../../scripts/common.sh
source "${REPO_ROOT}/scripts/common.sh"

LOG_DIR="${SCRIPT_DIR}/logs"; mkdir -p "${LOG_DIR}"

# ---- Reference (native STAR) ----
mkdir -p "${IRGSP1_REF_DIR}" "${IRGSP1_STAR_INDEX}"
BASE_URL="https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-${ENSEMBL_PLANTS_RELEASE}"
if [[ ! -f "${IRGSP1_FASTA}" ]]; then
  curl -fL --retry 5 -o "${IRGSP1_FASTA}.gz" "${BASE_URL}/fasta/oryza_sativa/dna/Oryza_sativa.IRGSP-1.0.dna.toplevel.fa.gz"
  gunzip -f "${IRGSP1_FASTA}.gz"
fi
if [[ ! -f "${IRGSP1_GTF}" ]]; then
  curl -fL --retry 5 -o "${IRGSP1_GTF}.gz" "${BASE_URL}/gtf/oryza_sativa/Oryza_sativa.IRGSP-1.0.${ENSEMBL_PLANTS_RELEASE}.gtf.gz"
  gunzip -f "${IRGSP1_GTF}.gz"
fi
shasum -a 256 "${IRGSP1_FASTA}" "${IRGSP1_GTF}" > "${SCRIPT_DIR}/metadata/irgsp1_reference.sha256"

if [[ ! -f "${IRGSP1_STAR_INDEX}/SA" ]]; then
  echo "[IRGSP-1.0] Building STAR index..."
  run_tool STAR --runMode genomeGenerate --runThreadN "${THREADS}" \
    --genomeDir "${IRGSP1_STAR_INDEX}" --genomeFastaFiles "${IRGSP1_FASTA}" \
    --sjdbGTFfile "${IRGSP1_GTF}" --sjdbOverhang "${IRGSP1_SJDB_OVERHANG}" \
    --genomeSAindexNbases "${IRGSP1_SA_INDEX_NBASES}" --limitGenomeGenerateRAM "${STAR_GENOME_RAM_LIMIT}" \
    --outFileNamePrefix "${IRGSP1_STAR_INDEX}/"
fi

# ---- Per-run streaming ----
# (macOS ships bash 3.2: no mapfile; run IDs contain no whitespace so word-splitting is safe)
RUNS=( $(python3 -c 'import csv,sys; [print(r["run_accession"]) for r in csv.DictReader(open(sys.argv[1]))]' \
  "${SCRIPT_DIR}/metadata/samplesheet.csv" | sort) )
FAILED=()
for RUN in "${RUNS[@]}"; do
  if ! bash "${SCRIPT_DIR}/03b_native_stream_run.sh" "${RUN}" > "${LOG_DIR}/${RUN}.log" 2>&1; then
    echo "[WARN] ${RUN} failed; see ${LOG_DIR}/${RUN}.log"; FAILED+=("${RUN}")
  else
    tail -n 1 "${LOG_DIR}/${RUN}.log"
  fi
done

# ---- Aggregate + MultiQC ----
(cd "${REPO_ROOT}" && uv run --quiet python "${SCRIPT_DIR}/03d_aggregate_genecounts.py")
run_tool multiqc -f -q -o "${SCRIPT_DIR}/results/qc" -n DRA013338_multiqc.html \
  "${SCRIPT_DIR}/results/qc" "${SCRIPT_DIR}/results/align"

if (( ${#FAILED[@]} > 0 )); then
  echo "Completed with failures: ${FAILED[*]} (re-run this script to resume)."; exit 1
fi
echo "All ${#RUNS[@]} DRA013338 runs processed."
