#!/usr/bin/env bash
# Validate repository readiness for Zenodo deposition and generate MANIFEST.sha256.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

echo "[Zenodo] Validating CITATION.cff and .zenodo.json..."
python3 - <<'PY'
import json, pathlib, yaml

zenodo = json.loads(pathlib.Path(".zenodo.json").read_text())
assert zenodo.get("title") and zenodo.get("license"), ".zenodo.json missing required fields"
cff = yaml.safe_load(pathlib.Path("CITATION.cff").read_text())
assert cff.get("cff-version") and cff.get("title"), "CITATION.cff missing required fields"
print("Metadata validation passed.")
PY

echo "[Zenodo] Generating MANIFEST.sha256 (excluding raw FASTQs, BAMs, and STAR indices)..."
find . -type f \
  ! -path "./.git/*" \
  ! -path "./.venv/*" \
  ! -path "./.bin/*" \
  ! -path "./logs/*" \
  ! -path "./data/raw/*" \
  ! -path "./data/ref/*" \
  ! -path "./studies/*/data/raw/*" \
  ! -path "./studies/*/data/trimmed/*" \
  ! -path "./studies/*/results/align/*.bam*" \
  ! -name "*.fastq.gz" \
  ! -name "*.fq.gz" \
  ! -name "*.rds" \
  ! -name ".DS_Store" \
  ! -name "MANIFEST.sha256" \
  -print0 \
  | sort -z \
  | xargs -0 shasum -a 256 > MANIFEST.sha256

echo "[Zenodo] Verifying MANIFEST.sha256..."
shasum -a 256 -c MANIFEST.sha256 > /dev/null
echo "[Zenodo] Done. $(wc -l < MANIFEST.sha256 | tr -d ' ') files checksummed in MANIFEST.sha256."
