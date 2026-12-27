# Provenance: Plant Pathway Atlas (`plant-pathway-atlas`)

Selected declarative pathway map specifications imported into `RPM_omics` on `2026-12-27` to project `OSD-120` CARA (`Col-0 Dark` flight vs. ground) and `CRA032965` scRNA-seq (`LRC` / `Columella`) expression profiles onto standardized, colorblind-safe (Okabe-Ito) vector diagrams.

- **Upstream Repository:** https://github.com/dr-richard-barker/plant-pathway-atlas
- **Upstream Commit SHA:** `9e1be27`
- **Upstream Licenses:** Code `MIT`; curated pathway maps & ontologies `CC-BY-4.0`

## Selected Maps & Measured Coverage (`OSD-120` CARA Col-0 Dark)

| Map ID | Title | Nodes Covered | CARA Dark Loci | `CRA032965` LRC / Columella DEGs |
|---|---|---:|---:|---:|
| `PPA-09` | Phytohormone Networks & Crosstalk | 12 / 12 (100%) | 23 / 25 | 14 / 10 |
| `PPA-14` | Root Radial Transport & Casparian Strip Barrier | 14 / 14 (100%) | 24 / 24 | 7 / 9 |
| `PPA-10` | Biotic & Abiotic Stress Pathways | 12 / 12 (100%) | 20 / 22 | 12 / 7 |
| `PPA-05` | Reactive Oxygen Species (ROS) & Redox Homeostasis | 13 / 15 (87%) | 35 / 36 | 10 / 14 |

## Attribution Note

The map YAML files in `studies/pathway_atlas/maps/` retain their upstream **`CC-BY-4.0`** license. Projected SVG outputs are regenerated reproducibly by `integration/07_project_pathway_atlas.py` (which uses the `plantpath` package from `plant-pathway-atlas`).
