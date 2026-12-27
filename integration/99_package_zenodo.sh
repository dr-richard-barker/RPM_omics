#!/usr/bin/env bash
# Validate FAIR/Zenodo readiness and regenerate MANIFEST.sha256.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
cd "${REPO_ROOT}"

echo "[Zenodo] Validating LICENSE, CITATION.cff, .zenodo.json, and docs/data/summary_metrics.json..."
python3 - <<'PY'
import json, pathlib, yaml

assert pathlib.Path("LICENSE").is_file(), "Root LICENSE file missing"
assert pathlib.Path("studies/cara_modelling/PROVENANCE.md").is_file(), "CARA provenance file missing"

zenodo = json.loads(pathlib.Path(".zenodo.json").read_text())
for field in ("title", "license", "creators", "description", "related_identifiers"):
    assert zenodo.get(field), f".zenodo.json missing required field: {field}"

cff = yaml.safe_load(pathlib.Path("CITATION.cff").read_text())
for field in ("cff-version", "title", "authors", "license", "repository-code"):
    assert cff.get(field), f"CITATION.cff missing required field: {field}"

metrics = json.loads(pathlib.Path("docs/data/summary_metrics.json").read_text())
for key in ("physiospace_summary", "osdr_concordance", "auxin_and_phenomics"):
    assert key in metrics, f"summary_metrics.json missing key: {key}"

print("FAIR & Zenodo metadata validation passed.")
PY

echo "[Zenodo] Generating MANIFEST.sha256 (excluding raw FASTQs, BAMs, STAR indices, .rds, and tool caches)..."
find . -type f \
  ! -path "./.git/*" \
  ! -path "./.venv/*" \
  ! -path "./.bin/*" \
  ! -path "./.src/*" \
  ! -path "./logs/*" \
  ! -path "./data/raw/*" \
  ! -path "./data/ref/*" \
  ! -path "./results/starsolo/*" \
  ! -path "./results/fastqc/*" \
  ! -path "./studies/*/data/raw/*" \
  ! -path "./studies/*/data/trimmed/*" \
  ! -path "./studies/*/data/*/processed/*" \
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
