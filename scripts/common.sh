#!/usr/bin/env bash
# Shared helper functions for RPM_omics pipeline scripts

load_sample_row() {
  local sample_id="$1"
  local samples_csv="${PROJECT_ROOT}/config/samples.csv"
  local row
  row=$(awk -F',' -v sid="${sample_id}" 'NR>1 && $1==sid {print; exit}' "${samples_csv}")
  if [[ -z "${row}" ]]; then
    echo "ERROR: Sample '${sample_id}' not found in ${samples_csv}" >&2
    exit 1
  fi
  IFS=',' read -r SAMPLE_ID CONDITION EXPECTED_CELLS R1_SOURCE R2_SOURCE <<< "${row}"
  SAMPLE_RAW_DIR="${PROJECT_ROOT}/data/raw/${SAMPLE_ID}"
  R1_LOCAL="${SAMPLE_RAW_DIR}/${SAMPLE_ID}_R1.fastq.gz"
  R2_LOCAL="${SAMPLE_RAW_DIR}/${SAMPLE_ID}_R2.fastq.gz"
}

run_tool() {
  JAVA_HOME="${PROJECT_ROOT}/.bin/jre/Contents/Home" \
  PATH="${PROJECT_ROOT}/.bin:${PROJECT_ROOT}/.bin/FastQC:${PROJECT_ROOT}/.bin/jre/Contents/Home/bin:${PATH}" \
  "$@"
}
