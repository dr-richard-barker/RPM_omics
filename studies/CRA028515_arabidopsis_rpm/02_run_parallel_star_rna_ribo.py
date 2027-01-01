#!/usr/bin/env python3
"""Parallel FTP downloader (6 concurrent streams, auto-resume, MD5-verified) +
serialized native STAR (--quantMode GeneCounts) alignment queue for:
  - CRA028542 (PRJCA044033): 6 Ribo-seq R1 runs (TruSeq Small RNA 3' adapter)
  - CRA028515 (PRJCA043886): 6 RNA-seq paired-end runs

Disk-safe: deletes raw FASTQs immediately after each run passes STAR alignment.
Resumable: skips runs with existing ReadsPerGene.out.tab and resumes partial downloads.
"""

from __future__ import annotations

import concurrent.futures
import csv
import hashlib
import pathlib
import subprocess
import sys
import threading
import time

SCRIPT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = SCRIPT_DIR.parent.parent
STAR_BIN = REPO_ROOT / ".bin" / "STAR"
STAR_INDEX = REPO_ROOT / "data" / "ref" / "star_index_tair10"
GTF_FILE = REPO_ROOT / "data" / "ref" / "Arabidopsis_thaliana.TAIR10.59.gtf"
RAW_DIR = SCRIPT_DIR / "data" / "raw_tmp"
ALIGN_RIBO = SCRIPT_DIR / "results" / "align_riboseq"
ALIGN_RNA = SCRIPT_DIR / "results" / "align_rnaseq"

STAR_LOCK = threading.Lock()
PRINT_LOCK = threading.Lock()


def log(msg: str) -> None:
    with PRINT_LOCK:
        print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


def md5_file(path: pathlib.Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def to_ftp(url: str) -> str:
    return url.replace("https://download.cncb.ac.cn", "ftp://download.big.ac.cn")


def download_and_verify(url: str, expected_md5: str, dest: pathlib.Path, max_attempts: int = 80) -> pathlib.Path:
    ftp_url = to_ftp(url)
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1_000_000_000:
        got = md5_file(dest)
        if got == expected_md5:
            log(f"[CACHED MD5 OK] {dest.name} ({dest.stat().st_size / 1e9:.2f} GB, md5={got[:10]}...)")
            return dest
    for attempt in range(1, max_attempts + 1):
        cmd = [
            "curl", "-sS", "-fL",
            "--connect-timeout", "30",
            "--speed-time", "90",
            "--speed-limit", "10240",
            "--continue-at", "-",
            ftp_url,
            "-o", str(dest),
        ]
        if attempt == 1:
            size_mb = dest.stat().st_size / 1e6 if dest.exists() else 0.0
            log(f"[DL] Start/resume {dest.name} (existing {size_mb:.1f} MB)")
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode == 0 and dest.exists():
            got = md5_file(dest)
            if got == expected_md5:
                log(f"[MD5 OK] {dest.name} ({dest.stat().st_size / 1e9:.2f} GB, md5={got[:10]}...)")
                return dest
            log(f"[WARN] MD5 mismatch on {dest.name} (got {got}, exp {expected_md5}); removing and retrying.")
            dest.unlink(missing_ok=True)
        else:
            size_mb = dest.stat().st_size / 1e6 if dest.exists() else 0.0
            err = (res.stderr or "").strip().splitlines()[-1:] or ["unknown"]
            log(f"[RETRY {attempt}/{max_attempts}] {dest.name} at {size_mb:.1f} MB ({err[0]})")
            time.sleep(10)
    raise RuntimeError(f"Failed to download {ftp_url} after {max_attempts} attempts")


def run_star_with_retry(cmd: list[str], out_prefix: str, label: str, max_attempts: int = 5) -> None:
    import shutil
    for attempt in range(1, max_attempts + 1):
        shutil.rmtree(f"{out_prefix}_STARtmp", ignore_errors=True)
        res = subprocess.run(cmd)
        if res.returncode == 0 and pathlib.Path(f"{out_prefix}ReadsPerGene.out.tab").exists():
            return
        log(f"[STAR-RETRY {attempt}/{max_attempts}] {label} exited with code {res.returncode}; retrying in 3s...")
        time.sleep(3)
    raise RuntimeError(f"STAR failed for {label} after {max_attempts} attempts")


def run_star_riboseq(run_acc: str, title: str, r1: pathlib.Path, threads: int = 8) -> None:
    out_prefix = str(ALIGN_RIBO / f"{run_acc}_")
    with STAR_LOCK:
        log(f"[STAR-RIBO] Aligning {run_acc} ({title})...")
        cmd = [
            str(STAR_BIN),
            "--runThreadN", str(threads),
            "--genomeDir", str(STAR_INDEX),
            "--sjdbGTFfile", str(GTF_FILE),
            "--readFilesIn", str(r1),
            "--readFilesCommand", "gzcat",
            "--clip3pAdapterSeq", "TGGAATTCTCGGGTGCCAAGG",
            "--clip3pAdapterMMp", "0.1",
            "--outFilterMatchNmin", "20",
            "--outFilterMismatchNmax", "2",
            "--outFilterMultimapNmax", "20",
            "--alignEndsType", "Local",
            "--quantMode", "GeneCounts",
            "--outSAMtype", "None",
            "--outFileNamePrefix", out_prefix,
        ]
        run_star_with_retry(cmd, out_prefix, f"RIBO {run_acc}")
    r1.unlink(missing_ok=True)
    log(f"[DONE-RIBO] {run_acc} ({title}) aligned and temp FASTQ removed.")


def run_star_rnaseq(run_acc: str, title: str, r1: pathlib.Path, r2: pathlib.Path, threads: int = 8) -> None:
    out_prefix = str(ALIGN_RNA / f"{run_acc}_")
    with STAR_LOCK:
        log(f"[STAR-RNA] Aligning {run_acc} ({title})...")
        cmd = [
            str(STAR_BIN),
            "--runThreadN", str(threads),
            "--genomeDir", str(STAR_INDEX),
            "--sjdbGTFfile", str(GTF_FILE),
            "--readFilesIn", str(r1), str(r2),
            "--readFilesCommand", "gzcat",
            "--clip3pAdapterSeq", "AGATCGGAAGAGCACACGTCT", "AGATCGGAAGAGCGTCGTGT",
            "--clip3pAdapterMMp", "0.1", "0.1",
            "--quantMode", "GeneCounts",
            "--outSAMtype", "None",
            "--outFileNamePrefix", out_prefix,
        ]
        run_star_with_retry(cmd, out_prefix, f"RNA {run_acc}")
    r1.unlink(missing_ok=True)
    r2.unlink(missing_ok=True)
    log(f"[DONE-RNA] {run_acc} ({title}) aligned and temp FASTQs removed.")


def process_riboseq(max_workers: int = 6) -> None:
    ALIGN_RIBO.mkdir(parents=True, exist_ok=True)
    sheet = SCRIPT_DIR / "metadata" / "samplesheet_riboseq.csv"
    rows = list(csv.DictReader(sheet.open()))
    log(f"=== PHASE 1: CRA028542 Ribo-seq ({len(rows)} runs, {max_workers} parallel FTP streams) ===")

    def worker(row: dict[str, str]) -> str:
        run_acc = row["run_accession"]
        title = row["sample_title"]
        if (ALIGN_RIBO / f"{run_acc}_ReadsPerGene.out.tab").exists():
            log(f"[SKIP-RIBO] {run_acc} ({title}) already complete.")
            return run_acc
        r1 = download_and_verify(row["fastq_r1_url"], row["fastq_r1_md5"], RAW_DIR / f"{run_acc}_r1.fq.gz")
        run_star_riboseq(run_acc, title, r1)
        return run_acc

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(worker, r) for r in rows]
        for f in concurrent.futures.as_completed(futs):
            f.result()
    log("=== PHASE 1 COMPLETE: All 6 CRA028542 Ribo-seq runs aligned! ===")


def process_rnaseq(max_workers: int = 3) -> None:
    # 3 runs x 2 mates = 6 concurrent FTP streams, max ~19 GB temp disk
    ALIGN_RNA.mkdir(parents=True, exist_ok=True)
    sheet = SCRIPT_DIR / "metadata" / "samplesheet.csv"
    rows = list(csv.DictReader(sheet.open()))
    log(f"=== PHASE 2: CRA028515 RNA-seq ({len(rows)} paired-end runs, {max_workers * 2} parallel FTP streams) ===")

    def worker(row: dict[str, str]) -> str:
        run_acc = row["run_accession"]
        title = row["sample_title"]
        if (ALIGN_RNA / f"{run_acc}_ReadsPerGene.out.tab").exists():
            log(f"[SKIP-RNA] {run_acc} ({title}) already complete.")
            return run_acc
        with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pair_ex:
            f1 = pair_ex.submit(download_and_verify, row["fastq_r1_url"], row["fastq_r1_md5"], RAW_DIR / f"{run_acc}_r1.fq.gz")
            f2 = pair_ex.submit(download_and_verify, row["fastq_r2_url"], row["fastq_r2_md5"], RAW_DIR / f"{run_acc}_r2.fq.gz")
            r1, r2 = f1.result(), f2.result()
        run_star_rnaseq(run_acc, title, r1, r2)
        return run_acc

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as ex:
        futs = [ex.submit(worker, r) for r in rows]
        for f in concurrent.futures.as_completed(futs):
            f.result()
    log("=== PHASE 2 COMPLETE: All 6 CRA028515 RNA-seq runs aligned! ===")


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "all"
    RAW_DIR.mkdir(parents=True, exist_ok=True)
    if mode in ("riboseq", "all"):
        process_riboseq(max_workers=6)
    if mode in ("rnaseq", "all"):
        process_rnaseq(max_workers=3)
    log("ALL PHASES COMPLETE.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
