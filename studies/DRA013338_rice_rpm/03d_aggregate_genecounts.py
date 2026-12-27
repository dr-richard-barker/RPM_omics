#!/usr/bin/env python3
"""Aggregate STAR ReadsPerGene.out.tab files for DRA013338 into one count matrix.

STAR GeneCounts columns: 2 = unstranded, 3 = read strand matches gene (fr-secondstrand),
4 = reverse (fr-firststrand, e.g. dUTP/TruSeq stranded). The library strandedness is inferred
per sample from the column with the most assigned reads relative to the others, and a single
consensus column is used for all samples (reported in strandedness_report.tsv).
"""

from __future__ import annotations

import pathlib

import pandas as pd

STUDY = pathlib.Path(__file__).resolve().parent
ALIGN = STUDY / "results" / "align"
OUT = STUDY / "results" / "counts"
OUT.mkdir(parents=True, exist_ok=True)

COLS = {1: "unstranded", 2: "forward", 3: "reverse"}

tables, report = {}, []
for tab in sorted(ALIGN.glob("*/*_ReadsPerGene.out.tab")):
    run = tab.name.split("_ReadsPerGene")[0]
    df = pd.read_csv(tab, sep="\t", header=None, index_col=0)
    genes = df[~df.index.str.startswith("N_")]
    tot = genes.sum()
    fwd, rev = tot[2], tot[3]
    frac_rev = rev / max(fwd + rev, 1)
    call = "reverse" if frac_rev > 0.8 else "forward" if frac_rev < 0.2 else "unstranded"
    report.append({"run_accession": run, "assigned_unstranded": tot[1], "assigned_forward": fwd,
                   "assigned_reverse": rev, "frac_reverse": round(frac_rev, 4), "call": call,
                   "N_unmapped": int(df.loc["N_unmapped", 1]), "N_multimapping": int(df.loc["N_multimapping", 1]),
                   "N_noFeature_used": None})
    tables[run] = genes

if not tables:
    raise SystemExit("No ReadsPerGene.out.tab files found yet.")

rep = pd.DataFrame(report)
consensus = rep["call"].mode().iat[0]
col_idx = {v: k for k, v in COLS.items()}[consensus]
rep["consensus_column"] = consensus
rep.to_csv(OUT / "strandedness_report.tsv", sep="\t", index=False)

mat = pd.DataFrame({run: t[col_idx] for run, t in tables.items()})
mat.index.name = "gene_id"
mat.to_csv(OUT / "DRA013338_STAR_GeneCounts.tsv", sep="\t")
print(f"[DRA013338] {mat.shape[1]} runs x {mat.shape[0]} genes aggregated (strandedness: {consensus}).")
