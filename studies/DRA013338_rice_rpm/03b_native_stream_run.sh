#!/usr/bin/env bash
# Native (no Docker) streaming pipeline for ONE DRA013338 run via NCBI Open Data S3 (25+ MB/s):
#   curl .sra (AWS S3) -> fasterq-dump --split-files -> FastQC raw -> cutadapt (Trim Galore defaults:
#   Illumina universal adapter, Q20, min length 20) -> FastQC trimmed -> STAR --quantMode GeneCounts
#   (no BAM kept) -> cleanup of .sra, raw, and trimmed FASTQs.
#
# Usage: bash 03b_native_stream_run.sh DRR337916
set -euo pipefail

RUN_ID="${1:?Usage: $0 <DRR run accession>}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
# shellcheck source=../../integration/config/bulk_params.env
source "${REPO_ROOT}/integration/config/bulk_params.env"
# shellcheck source=../../scripts/common.sh
source "${REPO_ROOT}/scripts/common.sh"

FASTERQ="${REPO_ROOT}/.bin/sratoolkit/bin/fasterq-dump"
VDB_VALIDATE="${REPO_ROOT}/.bin/sratoolkit/bin/vdb-validate"
RAW_DIR="${SCRIPT_DIR}/data/raw/${RUN_ID}"
TRIM_DIR="${SCRIPT_DIR}/data/trimmed/${RUN_ID}"
QC_DIR="${SCRIPT_DIR}/results/qc"
ALIGN_DIR="${SCRIPT_DIR}/results/align/${RUN_ID}"
DONE_FLAG="${ALIGN_DIR}/${RUN_ID}_ReadsPerGene.out.tab"
LOG_DIR="${SCRIPT_DIR}/logs"
mkdir -p "${RAW_DIR}" "${TRIM_DIR}" "${QC_DIR}/fastqc_raw" "${QC_DIR}/fastqc_trim" "${QC_DIR}/cutadapt" "${ALIGN_DIR}" "${LOG_DIR}"
trap 'rm -rf "${RAW_DIR}" "${TRIM_DIR}"' EXIT

if [[ -s "${DONE_FLAG}" ]]; then
  echo "[${RUN_ID}] Already quantified (${DONE_FLAG}); skipping."
  exit 0
fi
if [[ ! -f "${IRGSP1_STAR_INDEX}/SA" ]]; then
  echo "ERROR: IRGSP-1.0 STAR index missing; run 03c_run_all_native.sh first." >&2
  exit 1
fi

SRA_FILE="${RAW_DIR}/${RUN_ID}.sra"
S3_URL="https://sra-pub-run-odp.s3.amazonaws.com/sra/${RUN_ID}/${RUN_ID}"
R1="${RAW_DIR}/${RUN_ID}_1.fastq"
R2="${RAW_DIR}/${RUN_ID}_2.fastq"

# --- 1. Download .sra from NCBI Open Data S3 ----------------------------------------------------
if [[ ! -s "${R1}" || ! -s "${R2}" ]]; then
  if [[ ! -s "${SRA_FILE}" ]]; then
    echo "[${RUN_ID}] Downloading from NCBI S3..."
    curl -fL --retry 5 --retry-delay 10 -C - -o "${SRA_FILE}" "${S3_URL}"
  fi
  echo "[${RUN_ID}] Validating .sra integrity..."
  "${VDB_VALIDATE}" "${SRA_FILE}" 2>&1 | tail -n 3
  echo "[${RUN_ID}] Extracting paired FASTQs with fasterq-dump..."
  "${FASTERQ}" --split-files -e "${THREADS}" --temp "${TRIM_DIR}" -O "${RAW_DIR}" -f "${SRA_FILE}"
  rm -f "${SRA_FILE}"
fi

# --- 2. Raw FastQC ------------------------------------------------------------------------------
echo "[${RUN_ID}] Running raw FastQC..."
run_tool fastqc -q -t 4 -o "${QC_DIR}/fastqc_raw" "${R1}" "${R2}"

# --- 3. Trimming (cutadapt; Trim Galore defaults, uncompressed temp FASTQ for speed) ------------
T1="${TRIM_DIR}/${RUN_ID}_1.trim.fastq"
T2="${TRIM_DIR}/${RUN_ID}_2.trim.fastq"
echo "[${RUN_ID}] Trimming with cutadapt..."
(cd "${REPO_ROOT}" && uv run --quiet cutadapt \
  -j "${THREADS}" -q "${TRIM_QUALITY}" -m "${TRIM_MIN_LENGTH}" \
  -a "${ILLUMINA_ADAPTER}" -A "${ILLUMINA_ADAPTER}" \
  -o "${T1}" -p "${T2}" "${R1}" "${R2}") > "${QC_DIR}/cutadapt/${RUN_ID}.cutadapt.log"
[[ "${CLEANUP_RAW_BULK}" == "true" ]] && rm -f "${R1}" "${R2}"

echo "[${RUN_ID}] Running trimmed FastQC..."
run_tool fastqc -q -t 4 -o "${QC_DIR}/fastqc_trim" "${T1}" "${T2}"

# --- 4. STAR alignment + GeneCounts (no BAM retained) -------------------------------------------
echo "[${RUN_ID}] Aligning with STAR + GeneCounts..."
run_tool STAR \
  --runThreadN "${THREADS}" \
  --genomeDir "${IRGSP1_STAR_INDEX}" \
  --readFilesIn "${T1}" "${T2}" \
  --outFilterType BySJout \
  --outFilterMultimapNmax 20 \
  --alignSJoverhangMin 8 --alignSJDBoverhangMin 1 \
  --outFilterMismatchNmax 999 --outFilterMismatchNoverReadLmax 0.04 \
  --alignIntronMin 20 --alignIntronMax 1000000 --alignMatesGapMax 1000000 \
  --outSAMtype None \
  --quantMode GeneCounts \
  --outFileNamePrefix "${ALIGN_DIR}/${RUN_ID}_"

# --- 5. Cleanup ---------------------------------------------------------------------------------
[[ "${CLEANUP_INTERMEDIATE_BULK}" == "true" ]] && rm -f "${T1}" "${T2}"
rm -rf "${RAW_DIR}" "${TRIM_DIR}"
echo "[${RUN_ID}] Done: $(grep 'Uniquely mapped reads %' "${ALIGN_DIR}/${RUN_ID}_Log.final.out" | tr -s ' \t' ' ')"
