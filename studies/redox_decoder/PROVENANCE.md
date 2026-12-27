# Provenance: Arabidopsis ROS Decoder (`Redox_decoder`)

Quantitative CVAE outputs imported into `RPM_omics` on `2026-12-27` to evaluate tissue-specific root-tip redox responses under simulated microgravity (`CRA032965`, `CRA028515`, `CRA028542`, `OSD-565`) versus true orbital spaceflight (`OSD-120` CARA Light/Dark, `OSD-193`, `OSD-251`).

- **Upstream Repository:** https://github.com/dr-richard-barker/Redox_decoder
- **Upstream Commit SHA:** `3151915`
- **Upstream Licenses:** Code `MIT`; data and tables `CC-BY-4.0`

## Imported Files

| Local Path | Upstream Path | Description |
|---|---|---|
| `data/Table_S6_spaceflight_responsive_genes.csv` | `Table_S6_spaceflight_responsive_genes.csv` | 20,869 TAIR10 AGI genes with CVAE `err_spaceflight`, `err_ground`, and `err_ratio` |
| `data/spaceflight_study_stats.csv` | `spaceflight_study_stats.csv` | Study-level CVAE reconstruction error and latent shifts across 38 NASA OSDR studies |
| `data/spaceflight_summary.json` | `spaceflight_summary.json` | Global baseline summary (879 spaceflight vs. 3,453 ground samples) |

## Note

Only these real quantitative CVAE tables are used in `integration/08_redox_decoder_analysis.R`; the placeholder mock scoring logic in `Redox_decoder/web_app.py` is excluded.
