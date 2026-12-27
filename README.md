# RPM_omics: *Arabidopsis* Root-Tip Spaceflight & Clinostat Multi-Omics

[![License: MIT](https://img.shields.io/badge/Code_License-MIT-blue.svg)](LICENSE)
[![CARA Derivatives: CC0-1.0](https://img.shields.io/badge/CARA_Derivatives-CC0--1.0-lightgrey.svg)](studies/cara_modelling/PROVENANCE.md)
[![Live Showcase](https://img.shields.io/badge/GitHub_Pages-Live_Showcase-0f766e.svg)](https://dr-richard-barker.github.io/RPM_omics/)
[![Virtual Root](https://img.shields.io/badge/Model-Virtual_Root-d97706.svg)](https://dr-richard-barker.github.io/virtual-root/)

FAIR, Zenodo-ready, **NASA OSDR `GL-DPPD-7111`**-harmonized pipeline reanalyzing the *Arabidopsis thaliana* root-tip 3D-clinostat scRNA-seq dataset ([`CRA032965`](https://ngdc.cncb.ac.cn/gsa/browse/CRA032965); Xu et al., 2026) and integrating it with:

- **NASA OSDR intact bulk datasets:** `OSD-120` (CARA, 36 root-tip samples), `OSD-193` (APEX-03-2 ISS roots), `OSD-208` (Zone I vs. Zone II spatial benchmark), `OSD-251` (ISS Ler-0), `OSD-565` (2D clinostat), plus `CRA028515`/`CRA028542`.
- **`Plant PhysioSpace` stress autodecoder:** 20-axis `AT_Stress_Space` projection across all 9 scRNA-seq root lineages and 11 bulk contrasts.
- **`CARA_GeneLab_AWG` auxin modelling & root phenomics:** *PIN3*/*PIN7* → [Virtual Root](https://dr-richard-barker.github.io/virtual-root/) parameterisation (`pin37 = 0.59` bulk Col-0 Dark vs. `pin37 = 0.52` scRNA-seq Columella) and validation against calibrated `OSD-121`, ABRS, RootNav RSML, and 18-way skew morphometrics.

**Interactive Showcase:** https://dr-richard-barker.github.io/RPM_omics/  
**Draft Manuscript PDF:** https://dr-richard-barker.github.io/RPM_omics/assets/main.pdf

---

## FAIR Repository Layout

| Path | Purpose |
|---|---|
| `config/` | Pipeline configuration (`osdr_params.env`, `samples.csv`) |
| `scripts/` | OSDR `GL-DPPD-7111` primary processing (`FastQC`, `MultiQC`, `STARsolo`), Seurat 6, and Slingshot scripts (`00`–`07`) |
| `integration/` | Cross-platform harmonization, NNLS deconvolution, variance partitioning, `Plant PhysioSpace` (`05`), auxin/phenomics bridge (`06`), and Zenodo packager (`99`) |
| `studies/cara_modelling/` | Imported `CARA_GeneLab_AWG` auxin tables, morphometrics CSV, Virtual Root scripts, model figures, and [`PROVENANCE.md`](studies/cara_modelling/PROVENANCE.md) (`CC0-1.0`) |
| `studies/pathway_atlas/` | Curated `plant-pathway-atlas` YAML specs (`PPA-05`, `09`, `10`, `14`) and [`PROVENANCE.md`](studies/pathway_atlas/PROVENANCE.md) (`CC-BY-4.0`) |
| `studies/redox_decoder/` | Quantitative `Redox_decoder` CVAE tables (`Table_S6`, `spaceflight_study_stats.csv`) and [`PROVENANCE.md`](studies/redox_decoder/PROVENANCE.md) (`CC-BY-4.0`) |
| `studies/osdr_bulk/` | Scripts for fetching and processing NASA OSDR bulk RNA-seq datasets |
| `results/` | Compact MultiQC HTML reports and downstream DEG / GO / pseudotime CSVs (raw FASTQs, BAMs, and `.rds` excluded) |
| `latex_scrnaseq/` | Combined draft manuscript LaTeX sources, tables, figures, and compiled `main.pdf` |
| `docs/` | Static GitHub Pages interactive showcase (`.nojekyll`, `index.html`, `styles.css`, `app.js`, `data/summary_metrics.json`, `assets/`) |
| `CITATION.cff` / `.zenodo.json` / `LICENSE` | Machine-readable citation, Zenodo deposit metadata, and MIT license |
| `MANIFEST.sha256` | SHA-256 checksum manifest verified by `integration/99_package_zenodo.sh` |

---

## Reproduce

```bash
# 1. OSDR GL-DPPD-7111 scRNA-seq pipeline (requires CRA032965 FASTQs)
bash scripts/00_setup_env_and_ref.sh
bash scripts/03_build_star_index.sh
bash scripts/02_qc_raw.sh Col_CK && bash scripts/04_run_starsolo.sh Col_CK
bash scripts/02_qc_raw.sh Col_3D && bash scripts/04_run_starsolo.sh Col_3D
bash scripts/05_qc_align.sh
Rscript scripts/06_downstream_seurat.R
Rscript scripts/07_enrichment_and_pseudotime.R

# 2. Cross-platform OSDR, PhysioSpace, and CARA auxin/phenomics integration
Rscript integration/00_standardize_contrasts.R
Rscript integration/02_bulk_meta_analysis.R
Rscript integration/03_scrnaseq_celltype_scoring.R
Rscript integration/04_cara_osdr_deconvolution.R
Rscript integration/05_physiospace_autodecoder.R
Rscript integration/06_cara_auxin_and_phenomics.R

# 3. Compile manuscript & validate Zenodo FAIR package
make -C latex_scrnaseq
bash integration/99_package_zenodo.sh
```

---

## Zenodo Archival & Citation

1. Confirm creators, ORCIDs, and acknowledgements in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json).
2. Run `bash integration/99_package_zenodo.sh` to validate metadata, JSON assets, `LICENSE`, and `MANIFEST.sha256`.
3. Enable `dr-richard-barker/RPM_omics` in [Zenodo](https://zenodo.org/) → create a GitHub release (e.g., `v1.0.0`) to mint a persistent DOI.

**Data & License Note:** Original `RPM_omics` code is licensed under [`MIT`](LICENSE). Imported derivative tables, scripts, and model figures in `studies/cara_modelling/` retain their upstream `CC0-1.0` dedication. Raw NASA OSDR and NGDC GSA sequencing/imaging data remain governed by their source repositories.
