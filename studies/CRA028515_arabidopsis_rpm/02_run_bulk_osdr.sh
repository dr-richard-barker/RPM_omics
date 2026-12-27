#!/usr/bin/env bash
# OSDR-harmonized bulk RNA-seq pipeline for CRA028515 (Arabidopsis thaliana, TAIR10).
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

if [[ ! -d "${STAR_INDEX_DIR}" ]]; then
  echo "ERROR: TAIR10 STAR index not found at ${STAR_INDEX_DIR}. Run root scripts/03_build_star_index.sh first." >&2
  exit 1
fi

# bash 3.2 compatible (no mapfile)
RUN_IDS=( $(python3 -c '
import pandas as pd, sys
df = pd.read_csv(sys.argv[1])
for r in df["run_accession"].astype(str):
    print(r)
' "${SAMPLESHEET}") )

if [[ "${#RUN_IDS[@]}" -eq 0 ]]; then
  echo "ERROR: ${SAMPLESHEET} has 0 runs. Populate it from NGDC GSA CRA028515 first." >&2
  exit 1
fi

BAMS=()
IS_PAIRED="false"

for RUN_ID in "${RUN_IDS[@]}"; do
  FASTQS=( "${RAW_DIR}/${RUN_ID}"/*.fastq.gz )
  run_docker "${FASTQC_IMAGE}" fastqc -t "${THREADS}" -o "${QC_DIR}/fastqc_raw" "${FASTQS[@]}"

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

  OUT_PREFIX="${ALIGN_DIR}/${RUN_ID}_"
  run_docker "${STAR_IMAGE}" STAR \
    --runThreadN "${THREADS}" \
    --genomeDir "${STAR_INDEX_DIR}" \
    --readFilesIn "${TRIMMED[@]}" \
    --readFilesCommand zcat \
    --outSAMtype BAM SortedByCoordinate \
    --quantMode GeneCounts \
    --outFileNamePrefix "${OUT_PREFIX}"

  BAMS+=( "${OUT_PREFIX}Aligned.sortedByCoord.out.bam" )
done

FC_PAIRED_FLAG=""
[[ "${IS_PAIRED}" == "true" ]] && FC_PAIRED_FLAG="-p --countReadPairs"

run_docker "${SUBREAD_IMAGE}" featureCounts \
  -T "${THREADS}" ${FC_PAIRED_FLAG} \
  -t exon -g gene_id \
  -a "${GENOME_GTF}" \
  -o "${COUNTS_DIR}/CRA028515_featureCounts.txt" \
  "${BAMS[@]}"

run_docker "${MULTIQC_IMAGE}" multiqc \
  -f -o "${QC_DIR}" -n "CRA028515_multiqc.html" \
  "${QC_DIR}/fastqc_raw" "${QC_DIR}/fastqc_trim" "${ALIGN_DIR}" "${COUNTS_DIR}"
