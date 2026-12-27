#!/usr/bin/env python3
"""Fetch ENA metadata, sample sheet, and optional FASTQs for DDBJ DRA013338 (Kuya et al., 2023)."""

from __future__ import annotations

import argparse
import hashlib
import pathlib
import sys
import urllib.request

import pandas as pd
import requests

ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = ",".join(
    [
        "run_accession",
        "sample_accession",
        "experiment_accession",
        "study_accession",
        "sample_alias",
        "sample_title",
        "library_layout",
        "library_strategy",
        "instrument_model",
        "read_count",
        "fastq_ftp",
        "fastq_md5",
        "fastq_bytes",
    ]
)


def md5sum(path: pathlib.Path) -> str:
    """Compute hex MD5 checksum of a local file."""
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def download_with_md5(url: str, dest: pathlib.Path, expected_md5: str) -> None:
    """Download a file via HTTPS if missing or checksum-mismatched."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and expected_md5 and md5sum(dest) == expected_md5:
        print(f"  [skip] {dest.name} already verified (md5={expected_md5})")
        return

    https_url = url if url.startswith("http") else f"https://{url}"
    print(f"  [download] {https_url} -> {dest}")
    urllib.request.urlretrieve(https_url, dest)
    if expected_md5:
        actual = md5sum(dest)
        if actual != expected_md5:
            raise RuntimeError(f"MD5 mismatch for {dest}: expected {expected_md5}, got {actual}")


def fetch_ena_table(accession: str) -> pd.DataFrame:
    """Query ENA Portal API for run-level metadata."""
    resp = requests.get(
        ENA_API,
        params={"accession": accession, "result": "read_run", "fields": FIELDS, "format": "tsv"},
        timeout=60,
    )
    resp.raise_for_status()
    lines = [ln for ln in resp.text.splitlines() if ln.strip()]
    if len(lines) < 2:
        raise RuntimeError(f"No ENA read_run records returned for {accession}")
    from io import StringIO

    return pd.read_csv(StringIO(resp.text), sep="\t")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", default="DRA013338", help="DDBJ/ENA study or DRA accession")
    parser.add_argument("--download-fastqs", action="store_true", help="Download and MD5-verify FASTQs")
    parser.add_argument("--limit", type=int, default=0, help="Optional max runs to download (0 = all)")
    args = parser.parse_args()

    study_dir = pathlib.Path(__file__).resolve().parent
    meta_dir = study_dir / "metadata"
    raw_dir = study_dir / "data" / "raw"
    meta_dir.mkdir(parents=True, exist_ok=True)

    df = fetch_ena_table(args.accession)
    samplesheet_path = meta_dir / "samplesheet.csv"
    df.to_csv(samplesheet_path, index=False)
    print(f"[DRA013338] Wrote {len(df)} runs to {samplesheet_path}")

    if not args.download_fastqs:
        print("[DRA013338] Metadata-only mode. Pass --download-fastqs to download raw reads.")
        return 0

    rows = df.head(args.limit) if args.limit > 0 else df
    for _, row in rows.iterrows():
        run_acc = str(row["run_accession"])
        ftps = [x for x in str(row.get("fastq_ftp", "")).split(";") if x and x != "nan"]
        md5s = [x for x in str(row.get("fastq_md5", "")).split(";") if x and x != "nan"]
        for idx, ftp_url in enumerate(ftps):
            fname = pathlib.Path(ftp_url).name
            expected = md5s[idx] if idx < len(md5s) else ""
            download_with_md5(ftp_url, raw_dir / run_acc / fname, expected)

    print("[DRA013338] FASTQ download & MD5 verification complete.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
