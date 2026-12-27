# RPM_omics: Arabidopsis Root Tip scRNA-seq Reanalysis (CRA032965)

Reproducible single-cell RNA-seq pipeline modeled on the **NASA Open Science Data Repository (OSDR) / GeneLab `GL-DPPD-7111`** 10x Chromium 3' consensus workflow, applied to *Arabidopsis thaliana* (Col-0) root tips under normal gravity (`Col_CK`) vs. 3D-clinostat simulated microgravity (`Col_3D`) from **Xu et al. (2026)** (`GSA: CRA032965`).

## Directory Layout

- `config/osdr_params.env` — Centralized pipeline settings (threads, genome, STARsolo flags, BAM retention).
- `config/samples.csv` — Sample sheet (`sample_id,condition,expected_cells,r1_url_or_path,r2_url_or_path`).
- `scripts/00_setup_env_and_ref.sh` — Pulls Docker bioinformatics container (`fastqc`, `multiqc`, `star`, `samtools`) and downloads TAIR10 FASTA, GTF, and 10x v3.1 barcode whitelist.
- `scripts/01_download_sample.sh` — Downloads raw FASTQs for a single sample (sequentially to conserve disk space).
- `scripts/02_qc_raw.sh` — Runs FastQC and MultiQC (`raw_multiqc.html`) per OSDR Step 1.
- `scripts/03_build_star_index.sh` — Builds the TAIR10 STAR genome index per OSDR Step 2.
- `scripts/04_run_starsolo.sh` — Runs STARsolo with OSDR `GL-DPPD-7111` CellRanger4-matching parameters (10x v3.1, `--soloUMIlen 12`).
- `scripts/05_qc_align.sh` — Compiles STAR `Log.final.out` alignment metrics with MultiQC (`align_multiqc.html`) per OSDR Step 3b.
- `scripts/06_downstream_seurat.R` — Seurat QC, integration, clustering, root marker annotation, DEGs, GO/KEGG enrichment, and pseudotime trajectory analysis.

## Quick Start

```bash
# 1. Pull Docker tools & download TAIR10 reference + 10x v3.1 whitelist
bash scripts/00_setup_env_and_ref.sh

# 2. Build STAR index (~2-4 GB RAM)
bash scripts/03_build_star_index.sh

# 3. Populate config/samples.csv with CRA032965 FASTQ URLs or local paths, then run per sample:
bash scripts/01_download_sample.sh Col_CK
bash scripts/02_qc_raw.sh Col_CK
bash scripts/04_run_starsolo.sh Col_CK

# Repeat for Col_3D, then compile alignment QC and run downstream R analysis:
bash scripts/05_qc_align.sh
Rscript scripts/06_downstream_seurat.R
```
