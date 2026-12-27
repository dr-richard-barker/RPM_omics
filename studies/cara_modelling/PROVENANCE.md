# Provenance: CARA Auxin Modelling & Root Phenomics (`CARA_GeneLab_AWG`)

Imported into `RPM_omics` on `2026-12-27` to integrate quantitative auxin-transport modelling (`PIN3`/`PIN7` → Virtual Root) and calibrated root morphometrics validation (`OSD-121`, `ABRS`, `RootNav RSML`, `18-way skew`) into the combined manuscript, figures, and GitHub Pages showcase.

- **Upstream Repository:** https://github.com/dr-richard-barker/CARA_GeneLab_AWG
- **Upstream Commit SHA:** `21de323`
- **Upstream License:** `CC0-1.0` (Public Domain Dedication)
- **Related Repositories:**
  - Virtual Root simulator: https://github.com/dr-richard-barker/virtual-root (live: https://dr-richard-barker.github.io/virtual-root/)
  - Morphometrics & image analysis: https://github.com/dr-richard-barker/image-analysis-software-and-R-codes
- **Source Datasets:**
  - NASA OSDR `OSD-120` (CARA *Arabidopsis* root-tip spaceflight RNA-seq)
  - NASA OSDR `OSD-121` (seedling morphometrics & calibration dishes)
  - ABRS time-lapse root imaging & 18-way skew ground RSML baseline

## Imported Files

| Local Path | Upstream Path |
|---|---|
| `data/OSD120_auxin_machinery_flight_vs_ground.csv` | `results/OSD120_auxin_machinery_flight_vs_ground.csv` |
| `data/cara_root_morphometrics_summary.csv` | Structured CSV derived from `results/model_vs_morphometrics_validation.md` |
| `scripts/03_pin37_to_model.R` | `reanalysis/scripts/03_pin37_to_model.R` |
| `scripts/04_make_figures.py` | `reanalysis/scripts/04_make_figures.py` |
| `scripts/05_hypoxic_root.py` | `reanalysis/scripts/05_hypoxic_root.py` |
| `scripts/06_growth_model.py` | `reanalysis/scripts/06_growth_model.py` |
| `figures/*.png` | `figures/*.png` (`fig1a`, `fig1b`, `fig2`, `fig3`, `fig3c`, `fig4`, `fig5`) |

## Attribution Note

Raw NASA OSDR and NGDC GSA data are public domain / open-access under their respective repository terms. All imported `CARA_GeneLab_AWG` derivative tables, scripts, and model figures retain their upstream **`CC0-1.0`** dedication. Original `RPM_omics` pipeline, integration, and manuscript code are licensed under **`MIT`** (see root `LICENSE`).
