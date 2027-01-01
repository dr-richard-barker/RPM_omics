#!/usr/bin/env bash
# Native macOS STAR (--quantMode GeneCounts) reprocessing pipeline for:
#   - CRA028515 (PRJCA043886): Arabidopsis Col-0 root 3D clinostat vs 1g RNA-seq (6 paired-end runs)
#   - CRA028542 (PRJCA044033): Arabidopsis Col-0 root 3D clinostat vs 1g Ribo-seq (6 R1 RPF runs)
#
# Streams one run at a time (download -> MD5 verify -> STAR GeneCounts -> remove raw FASTQ)
# to stay well within local disk headroom while preserving full STAR logs and gene count tables.

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

STAR_BIN="${REPO_ROOT}/.bin/STAR"
STAR_INDEX="${REPO_ROOT}/data/ref/star_index_tair10"
THREADS="${THREADS:-8}"

RAW_DIR="${SCRIPT_DIR}/data/raw_tmp"
ALIGN_RNA="${SCRIPT_DIR}/results/align_rnaseq"
ALIGN_RIBO="${SCRIPT_DIR}/results/align_riboseq"

mkdir -p "${RAW_DIR}" "${ALIGN_RNA}" "${ALIGN_RIBO}"

if [[ ! -x "${STAR_BIN}" ]]; then
  echo "ERROR: STAR binary not found at ${STAR_BIN}" >&2
  exit 1
fi
if [[ ! -d "${STAR_INDEX}" ]]; then
  echo "ERROR: TAIR10 STAR index not found at ${STAR_INDEX}" >&2
  exit 1
fi

download_and_verify() {
  local url="$1"
  local expected_md5="$2"
  local dest="$3"
  # Prefer official BIG/NGDC FTP mirror (sustained ~2.5+ MB/s, far more stable than HTTPS)
  local ftp_url="${url/https:\/\/download.cncb.ac.cn/ftp://download.big.ac.cn}"
  local attempt=1
  local max_attempts=50

  while [[ ${attempt} -le ${max_attempts} ]]; do
    echo "[$(date '+%H:%M:%S')] Downloading via FTP (attempt ${attempt}/${max_attempts}): ${ftp_url}"
    if curl -fL --connect-timeout 30 --speed-time 60 --speed-limit 20480 --continue-at - "${ftp_url}" -o "${dest}"; then
      local got_md5
      got_md5="$(md5 -q "${dest}")"
      if [[ "${got_md5}" == "${expected_md5}" ]]; then
        echo "[$(date '+%H:%M:%S')] MD5 OK (${got_md5}): $(basename "${dest}")"
        return 0
      else
        echo "[$(date '+%H:%M:%S')] WARNING: MD5 mismatch for ${dest} (got ${got_md5}, expected ${expected_md5}); re-downloading." >&2
        rm -f "${dest}"
      fi
    else
      echo "[$(date '+%H:%M:%S')] WARNING: FTP transfer interrupted on attempt ${attempt}; resuming in 10s..." >&2
      sleep 10
    fi
    attempt=$((attempt + 1))
  done

  echo "ERROR: Failed to download and verify ${ftp_url}" >&2
  return 1
}

process_riboseq() {
  local sheet="${SCRIPT_DIR}/metadata/samplesheet_riboseq.csv"
  echo "============================================================"
  echo "PHASE 1: CRA028542 Ribo-seq (R1 TruSeq Small RNA 3' adapter)"
  echo "============================================================"

  tail -n +2 "${sheet}" | while IFS=, read -r run_acc exp_acc title cond layout r1_url r1_md5 r2_url r2_md5; do
    local out_prefix="${ALIGN_RIBO}/${run_acc}_"
    local counts_file="${out_prefix}ReadsPerGene.out.tab"
    if [[ -s "${counts_file}" ]]; then
      echo "[SKIP] ${run_acc} (${title}) already aligned -> ${counts_file}"
      continue
    fi

    local r1_local="${RAW_DIR}/${run_acc}_r1.fq.gz"
    download_and_verify "${r1_url}" "${r1_md5}" "${r1_local}"

    echo "[$(date '+%H:%M:%S')] Aligning Ribo-seq ${run_acc} (${title}) with STAR..."
    "${STAR_BIN}" \
      --runThreadN "${THREADS}" \
      --genomeDir "${STAR_INDEX}" \
      --readFilesIn "${r1_local}" \
      --readFilesCommand gzcat \
      --clip3pAdapterSeq TGGAATTCTCGGGTGCCAAGG \
      --clip3pAdapterMMp 0.1 \
      --outFilterMatchNmin 20 \
      --outFilterMismatchNmax 2 \
      --outFilterMultimapNmax 20 \
      --alignEndsType Local \
      --quantMode GeneCounts \
      --outSAMtype None \
      --outFileNamePrefix "${out_prefix}"

    rm -f "${r1_local}"
    echo "[$(date '+%H:%M:%S')] Done Ribo-seq ${run_acc} (${title})."
  done
}

process_rnaseq() {
  local sheet="${SCRIPT_DIR}/metadata/samplesheet.csv"
  echo "============================================================"
  echo "PHASE 2: CRA028515 RNA-seq (paired-end)"
  echo "============================================================"

  tail -n +2 "${sheet}" | while IFS=, read -r run_acc exp_acc title cond layout r1_url r1_md5 r2_url r2_md5; do
    local out_prefix="${ALIGN_RNA}/${run_acc}_"
    local counts_file="${out_prefix}ReadsPerGene.out.tab"
    if [[ -s "${counts_file}" ]]; then
      echo "[SKIP] ${run_acc} (${title}) already aligned -> ${counts_file}"
      continue
    fi

    local r1_local="${RAW_DIR}/${run_acc}_r1.fq.gz"
    local r2_local="${RAW_DIR}/${run_acc}_r2.fq.gz"
    download_and_verify "${r1_url}" "${r1_md5}" "${r1_local}"
    download_and_verify "${r2_url}" "${r2_md5}" "${r2_local}"

    echo "[$(date '+%H:%M:%S')] Aligning RNA-seq ${run_acc} (${title}) with STAR..."
    "${STAR_BIN}" \
      --runThreadN "${THREADS}" \
      --genomeDir "${STAR_INDEX}" \
      --readFilesIn "${r1_local}" "${r2_local}" \
      --readFilesCommand gzcat \
      --clip3pAdapterSeq AGATCGGAAGAGCACACGTCT AGATCGGAAGAGCGTCGTGT \
      --quantMode GeneCounts \
      --outSAMtype None \
      --outFileNamePrefix "${out_prefix}"

    rm -f "${r1_local}" "${r2_local}"
    echo "[$(date '+%H:%M:%S')] Done RNA-seq ${run_acc} (${title})."
  done
}

MODE="${1:-all}"
case "${MODE}" in
  riboseq) process_riboseq ;;
  rnaseq)  process_rnaseq ;;
  all)
    process_riboseq
    process_rnaseq
    ;;
  *)
    echo "Usage: $0 [riboseq|rnaseq|all]" >&2
    exit 1
    ;;
esac

echo "[$(date '+%H:%M:%S')] ALL REQUESTED STAR ALIGNMENTS COMPLETE."
