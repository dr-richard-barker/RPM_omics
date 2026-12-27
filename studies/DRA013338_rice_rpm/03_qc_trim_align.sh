#!/usr/bin/env bash
# OSDR-harmonized bulk RNA-seq QC, Trim Galore trimming, STAR alignment, featureCounts, and MultiQC for DRA013338.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"

# shellcheck source=../../integration/config/bulk_params.env
source "${REPO_ROOT}/integration/config/bulk_params.env"
# shellcheck source=../../scripts/common.sh
source "${REPO_ROOT}/scripts/common.sh"

SAMPLESHEET="${SCRIPT_DIR}/metadata/samplesheet.csv"
RAW_DIR="${SCRIPT_DIR}/data/raw"
TRIM_DIR="${SCRIPT_DIR}/data/trimmed"
ALIGN_DIR="${SCRIPT_DIR}/results/align"
QC_DIR="${SCRIPT_DIR}/results/qc"
COUNTS_DIR="${SCRIPT_DIR}/results/counts"

mkdir -p "${TRIM_DIR}" "${ALIGN_DIR}" "${QC_DIR}/fastqc_raw" "${QC_DIR}/fastqc_trim" "${COUNTS_DIR}"

if [[ ! -f "${SAMPLESHEET}" ]]; then
  echo "ERROR: Missing ${SAMPLESHEET}. Run 01_fetch_dra013338.py first." >&2
  exit 1
fi

# bash 3.2 compatible (no mapfile)
RUN_IDS=( $(python3 -c '
import pandas as pd, sys
df = pd.read_csv(sys.argv[1])
for r in df["run_accession"].astype(str):
    print(r)
' "${SAMPLESHEET}") )

BAMS=()
IS_PAIRED="false"

for RUN_ID in "${RUN_IDS[@]}"; do
  RUN_RAW="${RAW_DIR}/${RUN_ID}"
  FASTQS=( "${RUN_RAW}"/*.fastq.gz )
  if [[ ! -e "${FASTQS[0]}" ]]; then
    echo "ERROR: No FASTQs found in ${RUN_RAW}" >&2
    exit 1
  fi

  echo "[DRA013338][${RUN_ID}] Step 1: FastQC (raw)..."
  run_docker "${FASTQC_IMAGE}" fastqc -t "${THREADS}" -o "${QC_DIR}/fastqc_raw" "${FASTQS[@]}"

  echo "[DRA013338][${RUN_ID}] Step 2: Trim Galore..."
  mkdir -p "${TRIM_DIR}/${RUN_ID}"
  if [[ "${#FASTQS[@]}" -eq 2 ]]; then
    IS_PAIRED="true"
    run_docker "${TRIM_GALORE_IMAGE}" trim_galore \
      --paired --quality 20 --length 20 --cores 4 --fastqc \
      --fastqc_args "-o ${QC_DIR}/fastqc_trim" \
      -o "${TRIM_DIR}/${RUN_ID}" "${FASTQS[0]}" "${FASTQS[1]}"
    TRIMMED=( "${TRIM_DIR}/${RUN_ID}"/*_val_1.fq.gz "${TRIM_DIR}/${RUN_ID}"/*_val_2.fq.gz )
  else
    run_docker "${TRIM_GALORE_IMAGE}" trim_galore \
      --quality 20 --length 20 --cores 4 --fastqc \
      --fastqc_args "-o ${QC_DIR}/fastqc_trim" \
      -o "${TRIM_DIR}/${RUN_ID}" "${FASTQS[0]}"
    TRIMMED=( "${TRIM_DIR}/${RUN_ID}"/*_trimmed.fq.gz )
  fi

  echo "[DRA013338][${RUN_ID}] Step 3: STAR alignment..."
  OUT_PREFIX="${ALIGN_DIR}/${RUN_ID}_"
  run_docker "${STAR_IMAGE}" STAR \
    --runThreadN "${THREADS}" \
    --genomeDir "${IRGSP1_STAR_INDEX}" \
    --readFilesIn "${TRIMMED[@]}" \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --quantMode GeneCounts \
    --outFileNamePrefix "${OUT_PREFIX}"

  BAMS+=( "${OUT_PREFIX}Aligned.sortedByCoord.out.bam" )
done

echo "[DRA013338] Step 4: featureCounts gene-level quantification..."
FC_PAIRED_FLAG=""
if [[ "${IS_PAIRED}" == "true" ]]; then
  FC_PAIRED_FLAG="-p --countReadPairs"
fi

run_docker "${SUBREAD_IMAGE}" featureCounts \
  -T "${THREADS}" \
  ${FC_PAIRED_FLAG} \
  -t exon -g gene_id \
  -a "${IRGSP1_GTF}" \
  -o "${COUNTS_DIR}/DRA013338_featureCounts.txt" \
  "${BAMS[@]}"

echo "[DRA013338] Step 5: MultiQC..."
run_docker "${MULTIQC_IMAGE}" multiqc \
  -f -o "${QC_DIR}" -n "DRA013338_multiqc.html" \
  "${QC_DIR}/fastqc_raw" "${QC_DIR}/fastqc_trim" "${ALIGN_DIR}" "${COUNTS_DIR}"

echo "[DRA013338] Pipeline complete. MultiQC: ${QC_DIR}/DRA013338_multiqc.html"
