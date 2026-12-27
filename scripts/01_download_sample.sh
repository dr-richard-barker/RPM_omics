#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 1 ]]; then
  echo "Usage: $0 <sample_id>" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/osdr_params.env"
source "${SCRIPT_DIR}/common.sh"

load_sample_row "$1"
mkdir -p "${SAMPLE_RAW_DIR}"

fetch_file() {
  local src="$1"
  local dest="$2"
  if [[ -f "${dest}" ]]; then
    echo "Already present: ${dest}"
    return 0
  fi
  if [[ "${src}" == PLACEHOLDER* ]]; then
    echo "ERROR: Replace placeholder URL/path in config/samples.csv for ${SAMPLE_ID}" >&2
    exit 1
  fi
  if [[ "${src}" =~ ^(https?|ftp):// ]]; then
    echo "Downloading ${src} -> ${dest}"
    curl -fL --retry 3 --continue-at - "${src}" -o "${dest}.part"
    mv "${dest}.part" "${dest}"
  elif [[ -f "${src}" ]]; then
    echo "Linking local file ${src} -> ${dest}"
    ln -sf "$(cd "$(dirname "${src}")" && pwd)/$(basename "${src}")" "${dest}"
  else
    echo "ERROR: Source not found: ${src}" >&2
    exit 1
  fi
}

fetch_file "${R1_SOURCE}" "${R1_LOCAL}"
fetch_file "${R2_SOURCE}" "${R2_LOCAL}"
ls -lh "${R1_LOCAL}" "${R2_LOCAL}"
