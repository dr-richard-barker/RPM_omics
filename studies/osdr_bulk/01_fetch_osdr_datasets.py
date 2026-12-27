#!/usr/bin/env python3
"""Query NASA OSDR Developer API for plant clinostat/RPM/spaceflight metadata & processed tables."""

from __future__ import annotations

import argparse
import json
import pathlib
import subprocess
import sys

import pandas as pd
import requests

OSDR_META_URL = "https://osdr.nasa.gov/osdr/data/osd/meta/{osd_num}"
OSDR_FILES_URL = "https://osdr.nasa.gov/osdr/data/osd/files/{osd_num}"
OSDR_FILE_BASE = "https://osdr.nasa.gov"
DEFAULT_STUDIES = ["OSD-45", "OSD-144", "OSD-251", "OSD-480", "OSD-565", "OSD-120", "OSD-193", "OSD-208"]


def osd_number(osd_id: str) -> str:
    return osd_id.upper().replace("OSD-", "").replace("GLDS-", "").strip()


def fetch_json(url: str) -> dict:
    try:
        resp = requests.get(url, timeout=45)
        resp.raise_for_status()
        return resp.json()
    except Exception:
        res = subprocess.run(
            ["/usr/bin/curl", "-fSL", "--retry", "3", "--max-time", "45", url],
            capture_output=True,
            text=True,
            check=True,
        )
        return json.loads(res.stdout)


def download_with_curl(url: str, dest: pathlib.Path) -> None:
    tmp = dest.with_suffix(dest.suffix + ".part")
    subprocess.run(
        ["/usr/bin/curl", "-fSL", "--retry", "3", url, "-o", str(tmp)],
        check=True,
    )
    tmp.replace(dest)


def fetch_study(osd_id: str, out_dir: pathlib.Path, download_processed: bool) -> dict:
    num = osd_number(osd_id)
    study_out = out_dir / f"OSD-{num}"
    study_out.mkdir(parents=True, exist_ok=True)

    meta_json = fetch_json(OSDR_META_URL.format(osd_num=num))
    (study_out / f"OSD-{num}_meta.json").write_text(json.dumps(meta_json, indent=2))

    files_json = fetch_json(OSDR_FILES_URL.format(osd_num=num))
    (study_out / f"OSD-{num}_files.json").write_text(json.dumps(files_json, indent=2))

    study_files = (
        files_json.get("studies", {})
        .get(f"OSD-{num}", {})
        .get("study_files", [])
    )
    rows = []
    for f in study_files:
        fname = f.get("file_name", "")
        remote = f.get("remote_url", "")
        cat = f.get("category", "")
        rows.append({"file_name": fname, "category": cat, "file_size": f.get("file_size", 0), "remote_url": remote})

        fname_low = fname.lower()
        if (
            download_processed
            and "rrnarm" not in fname_low
            and any(
                k in fname_low
                for k in ("differential_expression", "normalized_counts", "unnormalized_counts", "sampletable", "contrasts")
            )
        ):
            dest = study_out / "processed" / fname
            dest.parent.mkdir(parents=True, exist_ok=True)
            if not dest.exists() and remote:
                url = remote if remote.startswith("http") else f"{OSDR_FILE_BASE}{remote}"
                print(f"  [download] {url} -> {dest}")
                download_with_curl(url, dest)

    pd.DataFrame(rows).to_csv(study_out / f"OSD-{num}_file_manifest.csv", index=False)
    return {"osd_id": f"OSD-{num}", "num_files": len(rows)}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--studies", nargs="+", default=DEFAULT_STUDIES, help="OSDR IDs (e.g., OSD-45 OSD-144)")
    parser.add_argument("--download-processed", action="store_true", help="Download OSDR processed DE/count tables")
    args = parser.parse_args()

    out_dir = pathlib.Path(__file__).resolve().parent / "data"
    out_dir.mkdir(parents=True, exist_ok=True)

    summary = []
    for osd in args.studies:
        try:
            info = fetch_study(osd, out_dir, args.download_processed)
            summary.append(info)
            print(f"[OSDR] {info['osd_id']}: {info['num_files']} files indexed.")
        except Exception as exc:
            print(f"[OSDR] WARNING: Failed to fetch {osd}: {exc}", file=sys.stderr)
            summary.append({"osd_id": osd, "num_files": -1, "error": str(exc)})

    pd.DataFrame(summary).to_csv(out_dir / "osdr_fetch_summary.csv", index=False)
    return 0


if __name__ == "__main__":
    sys.exit(main())
