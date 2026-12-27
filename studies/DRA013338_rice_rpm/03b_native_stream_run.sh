#!/usr/bin/env bash
# Native (no Docker) streaming pipeline for ONE DRA013338 run, designed to keep disk usage low:
#   download (ENA HTTPS, MD5-verified) -> FastQC raw -> cutadapt (Trim Galore-equivalent: Illumina
#   adapter, Q20, min length 20) -> FastQC trimmed -> STAR 2-pass-free alignment with --quantMode
#   GeneCounts (no BAM kept) -> optional cleanup of raw/trimmed FASTQs.
#
# Deviation from OSDR GL-DPPD-7101 (documented for peer review): gene-level counts come from STAR
# GeneCounts (union-exon, htseq-count-like) rather than RSEM, because Docker/RSEM are unavailable on
# this host. Strandedness is resolved downstream from the three GeneCounts columns.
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

SAMPLESHEET="${SCRIPT_DIR}/metadata/samplesheet.csv"
RAW_DIR="${SCRIPT_DIR}/data/raw/${RUN_ID}"
TRIM_DIR="${SCRIPT_DIR}/data/trimmed/${RUN_ID}"
QC_DIR="${SCRIPT_DIR}/results/qc"
ALIGN_DIR="${SCRIPT_DIR}/results/align/${RUN_ID}"
DONE_FLAG="${ALIGN_DIR}/${RUN_ID}_ReadsPerGene.out.tab"
LOG_DIR="${SCRIPT_DIR}/logs"
mkdir -p "${RAW_DIR}" "${TRIM_DIR}" "${QC_DIR}/fastqc_raw" "${QC_DIR}/fastqc_trim" "${QC_DIR}/cutadapt" "${ALIGN_DIR}" "${LOG_DIR}"

if [[ -s "${DONE_FLAG}" ]]; then
  echo "[${RUN_ID}] Already quantified (${DONE_FLAG}); skipping."
  exit 0
fi
if [[ ! -f "${IRGSP1_STAR_INDEX}/SA" ]]; then
  echo "ERROR: IRGSP-1.0 STAR index missing; run 02_prep_irgsp1_ref.sh first." >&2
  exit 1
fi

# --- 1. Download + MD5 -------------------------------------------------------------------------
read -r FTPS MD5S < <(python3 - "${SAMPLESHEET}" "${RUN_ID}" <<'PY'
import csv, sys
for r in csv.DictReader(open(sys.argv[1])):
    if r["run_accession"] == sys.argv[2]:
        print(r["fastq_ftp"], r["fastq_md5"]); break
else:
    sys.exit(f"{sys.argv[2]} not in samplesheet")
PY
)
IFS=';' read -r -a URLS <<< "${FTPS}"
IFS=';' read -r -a SUMS <<< "${MD5S}"

LOCAL=()
for i in "${!URLS[@]}"; do
  url="${URLS[$i]}"; [[ "${url}" == http* ]] || url="https://${url}"
  dest="${RAW_DIR}/$(basename "${url}")"
  LOCAL+=("${dest}")
  if [[ -f "${dest}" ]] && [[ "$(md5 -q "${dest}")" == "${SUMS[$i]}" ]]; then
    echo "[${RUN_ID}] $(basename "${dest}") already verified."
    continue
  fi
  echo "[${RUN_ID}] Downloading $(basename "${dest}")..."
  curl -fL --retry 5 --retry-delay 20 -C - -o "${dest}" "${url}"
  got="$(md5 -q "${dest}")"
  if [[ "${got}" != "${SUMS[$i]}" ]]; then
    echo "ERROR: MD5 mismatch for ${dest} (expected ${SUMS[$i]}, got ${got})" >&2
    rm -f "${dest}"; exit 1
  fi
done
R1="${LOCAL[0]}"; R2="${LOCAL[1]}"

# --- 2. Raw FastQC ------------------------------------------------------------------------------
run_tool fastqc -q -t 4 -o "${QC_DIR}/fastqc_raw" "${R1}" "${R2}"

# --- 3. Trimming (cutadapt; Trim Galore defaults) -----------------------------------------------
T1="${TRIM_DIR}/${RUN_ID}_1.trim.fastq.gz"; T2="${TRIM_DIR}/${RUN_ID}_2.trim.fastq.gz"
(cd "${REPO_ROOT}" && uv run --quiet cutadapt \
  -j "${THREADS}" -q "${TRIM_QUALITY}" -m "${TRIM_MIN_LENGTH}" \
  -a "${ILLUMINA_ADAPTER}" -A "${ILLUMINA_ADAPTER}" \
  -o "${T1}" -p "${T2}" "${R1}" "${R2}") > "${QC_DIR}/cutadapt/${RUN_ID}.cutadapt.log"
run_tool fastqc -q -t 4 -o "${QC_DIR}/fastqc_trim" "${T1}" "${T2}"

# --- 4. STAR alignment + GeneCounts (no BAM retained) -------------------------------------------
run_tool STAR \
  --runThreadN "${THREADS}" \
  --genomeDir "${IRGSP1_STAR_INDEX}" \
  --readFilesIn "${T1}" "${T2}" \
  --readFilesCommand gzip -cd \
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
[[ "${CLEANUP_RAW_BULK}" == "true" ]] && rm -f "${R1}" "${R2}"
echo "[${RUN_ID}] Done: $(grep 'Uniquely mapped reads %' "${ALIGN_DIR}/${RUN_ID}_Log.final.out" | tr -s ' \t' ' ')"
