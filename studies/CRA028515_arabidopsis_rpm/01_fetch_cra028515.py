#!/usr/bin/env python3
"""Fetch NGDC GSA metadata and optional FASTQs for CRA028515 (Arabidopsis seedling root clinostat RNA-seq)."""

from __future__ import annotations

import argparse
import pathlib
import sys
import urllib.request

import pandas as pd
import requests

GSA_SEARCH_URL = "https://ngdc.cncb.ac.cn/gsa/browse/CRA028515"
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"


def try_ena_mirror(accession: str) -> pd.DataFrame | None:
    """Attempt ENA lookup in case CRA028515 is mirrored via BioProject/INSDC."""
    try:
        resp = requests.get(
            ENA_API,
            params={
                "accession": accession,
                "result": "read_run",
                "fields": "run_accession,sample_accession,sample_title,library_layout,fastq_ftp,fastq_md5",
                "format": "tsv",
            },
            timeout=30,
        )
        if resp.status_code == 200 and len(resp.text.splitlines()) >= 2:
            from io import StringIO

            return pd.read_csv(StringIO(resp.text), sep="\t")
    except requests.RequestException:
        pass
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accession", default="CRA028515", help="NGDC GSA accession")
    parser.add_argument("--download-fastqs", action="store_true", help="Download FASTQs when URLs are present")
    args = parser.parse_args()

    study_dir = pathlib.Path(__file__).resolve().parent
    meta_dir = study_dir / "metadata"
    raw_dir = study_dir / "data" / "raw"
    meta_dir.mkdir(parents=True, exist_ok=True)
    samplesheet = meta_dir / "samplesheet.csv"

    df = try_ena_mirror(args.accession)
    if df is not None and not df.empty:
        df.to_csv(samplesheet, index=False)
        print(f"[{args.accession}] Retrieved {len(df)} runs from ENA mirror -> {samplesheet}")
    else:
        if not samplesheet.exists():
            template = pd.DataFrame(
                columns=[
                    "run_accession",
                    "sample_accession",
                    "sample_title",
                    "condition",
                    "library_layout",
                    "fastq_url",
                    "fastq_md5",
                ]
            )
            template.to_csv(samplesheet, index=False)
        print(
            f"[{args.accession}] Not mirrored in ENA; download run table from {GSA_SEARCH_URL} "
            f"into {samplesheet} (columns: run_accession, sample_title, condition, fastq_url)."
        )
        return 0

    if args.download_fastqs:
        for _, row in df.iterrows():
            run_acc = str(row["run_accession"])
            urls = [u for u in str(row.get("fastq_ftp", row.get("fastq_url", ""))).split(";") if u and u != "nan"]
            for url in urls:
                https_url = url if url.startswith("http") else f"https://{url}"
                dest = raw_dir / run_acc / pathlib.Path(https_url).name
                dest.parent.mkdir(parents=True, exist_ok=True)
                if not dest.exists():
                    print(f"  [download] {https_url} -> {dest}")
                    urllib.request.urlretrieve(https_url, dest)
    return 0


if __name__ == "__main__":
    sys.exit(main())
