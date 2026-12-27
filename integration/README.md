# Multi-Study Plant RPM/Clinostat Bulk & Cross-Species Integration

This directory extends the root `RPM_omics` *Arabidopsis* root-tip scRNA-seq pipeline (`CRA032965`) with OSDR-harmonized bulk RNA-seq reanalyses and cross-species integration:

- `studies/DRA013338_rice_rpm/` — *Oryza sativa* root-tip 3D clinostat + gravistimulation time-series RNA-seq (Kuya et al., 2023; `10.3389/fpls.2023.1193042`).
- `studies/CRA028515_arabidopsis_rpm/` — *Arabidopsis thaliana* seedling root clinostat RNA-seq (Zhang et al., 2026).
- `studies/osdr_bulk/` — NASA OSDR API fetcher for `OSD-45`, `OSD-144`, `OSD-251`, `OSD-480`, and `OSD-565`.
- `integration/` — Rice-to-*Arabidopsis* ortholog mapping (`01_ortholog_mapping.R`), bulk meta-analysis (`02_bulk_meta_analysis.R`), scRNA-seq cell-type signature scoring (`03_scrnaseq_celltype_scoring.R`), automated tests (`tests/test_outputs.R`), and Zenodo packaging (`99_package_zenodo.sh`).

## Execution Order

```bash
# 1. Fetch metadata & FASTQs for DRA013338 (use --download-fastqs when ready)
uv run python studies/DRA013338_rice_rpm/01_fetch_dra013338.py --download-fastqs

# 2. Prepare IRGSP-1.0 reference & run OSDR-style bulk pipeline
bash studies/DRA013338_rice_rpm/02_prep_irgsp1_ref.sh
bash studies/DRA013338_rice_rpm/03_qc_trim_align.sh
Rscript studies/DRA013338_rice_rpm/04_deseq2_analysis.R

# 3. Fetch NASA OSDR studies & reanalyze CRA028515
uv run python studies/osdr_bulk/01_fetch_osdr_datasets.py
uv run python studies/CRA028515_arabidopsis_rpm/01_fetch_cra028515.py --download-fastqs
bash studies/CRA028515_arabidopsis_rpm/02_run_bulk_osdr.sh
Rscript studies/CRA028515_arabidopsis_rpm/03_deseq2_analysis.R

# 4. Ortholog mapping, bulk meta-analysis, scRNA-seq scoring, and Zenodo packaging
Rscript integration/01_ortholog_mapping.R
Rscript integration/02_bulk_meta_analysis.R
Rscript integration/03_scrnaseq_celltype_scoring.R
Rscript integration/tests/test_outputs.R
bash integration/99_package_zenodo.sh
```
