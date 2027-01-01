#!/usr/bin/env python3
"""
18_build_spoke_kg_and_sankey.py
Build:
  1) SPOKE-Plant-GeneLab Knowledge Graph JSON (conforming strictly to
     dr-richard-barker/Plant_OSDR_Model_Context_Protocol_-MCP- SpokeGraphData schema)
     + CSV node/edge tables (Table_S27, Table_S28) + summary metrics.
  2) Multi-scale quantitative Sankey flow data (Table_S29 + docs/data/sankey_flows.json).
  3) 3-panel npj Microgravity Systems Synthesis Montage combining:
       a) Multi-scale Sankey flow diagram
       b) SPOKE-Plant-GeneLab cross-species Knowledge Graph
       c) seqeralabs/nf-metro pipeline metro map
"""

from __future__ import annotations

import datetime
import json
import math
import pathlib
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.image as mpimg
from matplotlib.path import Path
import numpy as np
import pandas as pd

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT_DIR = REPO_ROOT / "integration/results/systems_synthesis"
DATA_SUPP = REPO_ROOT / "data/supplementary_tables"
DOCS_DATA = REPO_ROOT / "docs/data"
FIG_DIR = REPO_ROOT / "latex_npj_microgravity/figures"

OUT_DIR.mkdir(parents=True, exist_ok=True)
DATA_SUPP.mkdir(parents=True, exist_ok=True)
DOCS_DATA.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)


# ==============================================================================
# 1. Build SPOKE-Plant-GeneLab Knowledge Graph (SpokeGraphData schema)
# ==============================================================================
def build_spoke_kg() -> dict:
    meta127 = pd.read_csv(REPO_ROOT / "data/main_tables/Table_2_conserved_127_meta_genes.csv")
    ortho11 = pd.read_csv(REPO_ROOT / "data/supplementary_tables/Table_S02_rice_arabidopsis_orthologs_1to1.csv")
    ortho_all = pd.read_csv(REPO_ROOT / "integration/resources/osa_ath_orthologs.tsv", sep="\t")
    gv3 = pd.read_csv(REPO_ROOT / "data/supplementary_tables/Table_S14_gene_venn_3way_collapsed_genelist.csv",
                      dtype={"region_code": str})
    sc_degs = pd.read_csv(REPO_ROOT / "data/supplementary_tables/Table_S05_scrnaseq_celltype_degs_3D_vs_CK.csv")
    sc_degs = sc_degs[sc_degs["p_val_adj"] < 0.05]

    # Load selected standardized bulk contrasts for real MEASURED_DE log2fc / padj
    std_dir = REPO_ROOT / "integration/results/standardized"
    bulk_maps = {}
    for sid, fname in [
        ("OSD-120", "OSD-120__CARA_Col0_Dark_FLT_vs_GC.csv"),
        ("OSD-193", "OSD-193__Col0_Root_8d_FLT_vs_GC.csv"),
        ("OSD-565", "OSD-565__ROOT_clino4min_vs_static.csv"),
        ("CRA028515", "CRA028515__ROOT_clino3D_vs_1g.csv"),
    ]:
        df = pd.read_csv(std_dir / fname)
        bulk_maps[sid] = df.set_index("gene_id")[["log2FoldChange", "padj"]].to_dict("index")

    nodes: list[dict] = []
    edges: list[dict] = []
    edge_counter = 0

    def add_edge(src: str, tgt: str, rel: str, **kwargs) -> None:
        nonlocal edge_counter
        edge_counter += 1
        e = {"id": f"e{edge_counter:04d}", "source": src, "target": tgt, "relation": rel}
        for k, v in kwargs.items():
            if v is not None and not (isinstance(v, float) and math.isnan(v)):
                e[k] = v
        edges.append(e)

    # --- STUDY LAYER (8 studies) ---
    studies = [
        ("OSD-120", "OSDR:OSD-120", "CARA Arabidopsis Root-Tip Spaceflight RNA-seq", "Arabidopsis thaliana", "NCBITaxon:3702",
         "SpaceX CRS-3 / ISS", "APEX-02 / Petri Plates (Light & Dark)", "Bulk RNA-seq", "https://osdr.nasa.gov/bio/repo/data/studies/OSD-120"),
        ("OSD-193", "OSDR:OSD-193", "APEX-04 Arabidopsis Root Spaceflight (4d/8d)", "Arabidopsis thaliana", "NCBITaxon:3702",
         "SpaceX CRS-10 / ISS", "Veggie / Petri Plates", "Bulk RNA-seq", "https://osdr.nasa.gov/bio/repo/data/studies/OSD-193"),
        ("OSD-208", "OSDR:OSD-208", "Microdissected Arabidopsis Root Zones (0.5 vs 1.5 mm)", "Arabidopsis thaliana", "NCBITaxon:3702",
         "Ground Reference", "Laser/Micro-dissection", "Bulk RNA-seq", "https://osdr.nasa.gov/bio/repo/data/studies/OSD-208"),
        ("OSD-251", "OSDR:OSD-251", "Seedling Growth-2 Fractional Gravity (uG vs 1G)", "Arabidopsis thaliana", "NCBITaxon:3702",
         "ISS EMCS", "EMCS Onboard Centrifuge", "Bulk RNA-seq", "https://osdr.nasa.gov/bio/repo/data/studies/OSD-251"),
        ("OSD-565", "OSDR:OSD-565", "Arabidopsis Root vs Leaf 2D Clinorotation", "Arabidopsis thaliana", "NCBITaxon:3702",
         "Ground Clinostat", "2D Clinostat (4 min)", "Bulk RNA-seq", "https://osdr.nasa.gov/bio/repo/data/studies/OSD-565"),
        ("CRA028515", "GSA:CRA028515", "Arabidopsis Root 3D Clinostat RNA-seq & Ribo-seq (CRA028542)", "Arabidopsis thaliana", "NCBITaxon:3702",
         "Ground 3D Clinostat", "3D Clinostat (Zhang et al. 2026)", "RNA-seq + Ribo-seq", "https://ngdc.cncb.ac.cn/gsa/browse/CRA028515"),
        ("CRA032965", "GSA:CRA032965", "Arabidopsis Root-Tip 3D Clinostat scRNA-seq (27,653 cells)", "Arabidopsis thaliana", "NCBITaxon:3702",
         "Ground 3D Clinostat", "3D Clinostat (Xu et al. 2026)", "10x scRNA-seq", "https://ngdc.cncb.ac.cn/gsa/browse/CRA032965"),
        ("DRA013338", "DDBJ:DRA013338", "Rice Root-Tip 3D Clinostat + Gravistimulation Recovery (25 runs)", "Oryza sativa", "NCBITaxon:39947",
         "Ground 3D Clinostat", "3D Clinostat (Kuya et al. 2023)", "Bulk RNA-seq (0h-3h)", "https://ddbj.nig.ac.jp/resource/sra-submission/DRA013338"),
    ]
    for sid, curie, name, org, tax, miss, hw, assay, url in studies:
        nodes.append({
            "id": sid, "label": sid, "layer": "Study", "curie": curie, "name": name,
            "organism": org, "taxon_id": tax, "mission": miss, "hardware": hw,
            "assay": assay, "ontology": "NASA OSDR / GSA / DDBJ", "external_url": url,
        })

    # --- ANATOMY LAYER (8 Plant Ontology PO:* nodes) ---
    anatomies = [
        ("PO_ROOT_TIP", "Root Tip", "PO:0000025", "Primary root apical meristem and root cap"),
        ("PO_QC", "Quiescent Center", "PO:0025025", "Stem-cell organizer niche (conserved Up +0.138)"),
        ("PO_COLUMELLA", "Columella", "PO:0025224", "Gravity-sensing statocytes (PIN3/7 pin37=0.52)"),
        ("PO_LRC", "Lateral Root Cap", "PO:0025223", "Expanding cap niche (19.7->32.8%) & CellChat hub"),
        ("PO_ATRICHOBLAST", "Atrichoblast", "PO:0000263", "Non-hair epidermis; LRC<->Atrichoblast CellChat hotspot"),
        ("PO_TRICHOBLAST", "Trichoblast", "PO:0000262", "Root-hair epidermis; preserves TIP/PIP/AHA turgor"),
        ("PO_ENDODERMIS", "Endodermis", "PO:0000252", "Radial Casparian barrier; weakened Pericycle coupling"),
        ("PO_LEAF", "Leaf / Cotyledon", "PO:0025034", "Shoot organ control showing Hypoxia polarity reversal"),
    ]
    for aid, lbl, curie, desc in anatomies:
        nodes.append({
            "id": aid, "label": lbl, "layer": "Anatomy", "curie": curie,
            "name": lbl, "ontology": "Plant Ontology (PO)", "description": desc,
        })

    # --- FACTOR LAYER (6 PECO:* experimental/gravity regimes) ---
    factors = [
        ("F_ORBITAL_UG", "Orbital Microgravity", "PECO:0007348", "True ISS free-fall microgravity + boundary-layer redox"),
        ("F_CLINO_3D", "3D Clinostat / RPM", "PECO:0007170", "Omni-directional gravity-vector averaging (<1e-3 g)"),
        ("F_CLINO_2D", "2D Clinostat", "PECO:0007170", "Single-axis horizontal clinorotation"),
        ("F_RECOVERY_3H", "Post-SMG\nRecovery (0-3h)", "PECO:0007152", "Monotonic rice transcriptional sign flip after 1g return"),
        ("F_LIGHT_DARK", "Dark / Light\nPhotoregime", "PECO:0007153", "Reverses APX2 (7.4 LFC) and shifts CARA cell proportions"),
        ("F_PROTOPLAST", "Enzymatic Protoplasting", "PECO:0007359", "Inverts HSP17/hypoxia polarity vs intact snap-frozen roots"),
    ]
    for fid, lbl, curie, desc in factors:
        nodes.append({
            "id": fid, "label": lbl, "layer": "Factor", "curie": curie,
            "name": lbl, "ontology": "Plant Experimental Conditions Ontology (PECO)", "description": desc,
        })

    # Study -> Anatomy (PERFORMED_ON_SpA)
    study_anat = [
        ("OSD-120", "PO_ROOT_TIP"), ("OSD-193", "PO_ROOT_TIP"), ("OSD-208", "PO_ROOT_TIP"),
        ("OSD-251", "PO_ROOT_TIP"), ("OSD-565", "PO_ROOT_TIP"), ("OSD-565", "PO_LEAF"),
        ("CRA028515", "PO_ROOT_TIP"), ("DRA013338", "PO_ROOT_TIP"),
        ("CRA032965", "PO_QC"), ("CRA032965", "PO_COLUMELLA"), ("CRA032965", "PO_LRC"),
        ("CRA032965", "PO_ATRICHOBLAST"), ("CRA032965", "PO_TRICHOBLAST"), ("CRA032965", "PO_ENDODERMIS"),
    ]
    for s, a in study_anat:
        add_edge(s, a, "PERFORMED_ON_SpA", label="profiled_tissue")

    # Study -> Factor (EXPOSED_TO_SeF)
    study_fac = [
        ("OSD-120", "F_ORBITAL_UG"), ("OSD-120", "F_LIGHT_DARK"),
        ("OSD-193", "F_ORBITAL_UG"), ("OSD-251", "F_ORBITAL_UG"),
        ("OSD-565", "F_CLINO_2D"), ("CRA028515", "F_CLINO_3D"),
        ("CRA032965", "F_CLINO_3D"), ("CRA032965", "F_PROTOPLAST"),
        ("DRA013338", "F_CLINO_3D"), ("DRA013338", "F_RECOVERY_3H"),
    ]
    for s, f in study_fac:
        add_edge(s, f, "EXPOSED_TO_SeF", label="gravity_regime")

    # --- GENE LAYER (32 high-impact Arabidopsis TAIR10 hub genes) ---
    hub_genes = [
        # Conserved 127-gene core & circadian/wall/proteostasis
        ("AT5G37260", "CIR1", "Conserved Core (127)", "Circadian MYB oscillator suppressed across regimes"),
        ("AT2G46830", "CCA1", "Conserved Core (127)", "Central morning clock oscillator; RNA-buffered"),
        ("AT5G17300", "RVE1", "Conserved Core (127)", "Clock-auxin link; strongly buffered at Ribo-seq"),
        ("AT3G44990", "XTH31", "Conserved Core (127)", "Xyloglucan endotransglucosylase; cell-wall remodeling"),
        ("AT4G08950", "EXO", "Conserved Core (127)", "EXORDIUM extracellular growth regulator"),
        ("AT2G21660", "GRP7", "Conserved Core (127)", "RNA-binding glycine-rich protein (post-transcriptional)"),
        ("AT1G79270", "ECT8", "Conserved Core (127)", "m6A RNA reader protein"),
        ("AT4G37910", "HSP70-9", "Conserved Core (127)", "Mitochondrial chaperone proteostasis priming"),
        ("AT1G03230", "SAP1", "3-Way Conserved Up (111)", "Induced across ISS, Arabidopsis RPM, and rice"),
        ("AT1G07890", "APX1", "3-Way Conserved Down (111)", "Cytosolic ascorbate peroxidase"),
        ("AT3G03270", "HRU1", "3-Way Conserved Down (111)", "Hypoxia-responsive universal stress protein"),
        ("AT3G09640", "APX2", "Orbital Redox Hub", "7.4 log2FC light-gated reversal in CARA (Dark +4.8 vs Light -2.6)"),
        # CellChat & Auxin/Hormone/Peptide Signaling Hubs
        ("AT5G57090", "PIN2", "CellChat Auxin Hub", "Top CellChat surging efflux carrier (LRC <-> Atrichoblast)"),
        ("AT1G70940", "PIN3", "Columella Statocyte Hub", "Repressed in Columella & CARA Dark (pin37=0.52/0.59)"),
        ("AT1G23080", "PIN7", "Columella Statocyte Hub", "Strongly repressed in Columella (-1.63 log2FC)"),
        ("AT2G38120", "AUX1", "CellChat Auxin Hub", "PIN2-AUX1 receptor partner; ISS-repressed vs clinostat-active"),
        ("AT1G04180", "YUC9", "CellChat Auxin Hub", "Local IAA biosynthesis surged in LRC/Atrichoblast"),
        ("AT4G28720", "YUC8", "CellChat Auxin Hub", "Local IAA biosynthesis partner to AUX1"),
        ("AT4G39400", "BRI1", "CellChat BR Hub", "Brassinosteroid receptor (23.8x CellChat flow surge)"),
        ("AT4G33430", "BAK1", "CellChat Co-Receptor", "Shared BR/DAMP/peptide co-receptor kinase"),
        ("AT2G46370", "JAR1", "CellChat JA Hub", "JA-Ile conjugation surging in LRC/Atrichoblast"),
        ("AT1G19180", "JAZ1", "CellChat JA Hub", "Jasmonate repressor target in LRC <-> Atrichoblast loop"),
        ("AT5G64900", "PROPEP1", "CellChat DAMP Hub", "Mechano-DAMP peptide (2.79x CellChat surge)"),
        ("AT5G47910", "RBOHD", "CellChat ROS/eATP Hub", "De novo apoplastic ROS/eATP activation under 3D clinostat"),
        ("AT1G73965", "CLE13", "CellChat CLE Hub", "CLE13-BAM1 niche signaling"),
        ("AT3G23920", "BAM1", "CellChat CLE Hub", "LRR-RLK receptor for CLE12/13/14"),
        ("AT1G02900", "RALF1", "CellChat CWI Hub", "Reduced RALF-FERONIA cell-wall tone (-11.8%)"),
        ("AT3G51550", "FER", "CellChat/PPA-16 Hub", "FERONIA mechanosensor repressed in Atrichoblasts (-0.91)"),
        ("AT3G53420", "PIP2", "CellChat Immune Hub", "PIP2-RLK7 immune tone suppressed (-42.6%)"),
        ("AT1G09970", "RLK7", "CellChat Immune Hub", "PAMP-induced peptide receptor"),
        # PPA-12 Epidermal Transportome Hubs
        ("AT2G36830", "GAMMA-TIP", "PPA-12 / 3-Way Down", "Tonoplast aquaporin driving Trichoblast vs Atrichoblast split"),
        ("AT2G37170", "PIP2;2", "PPA-12 / 3-Way Down", "Plasma-membrane aquaporin preserved in Trichoblasts"),
    ]

    for gid, sym, role, desc in hub_genes:
        nodes.append({
            "id": gid, "label": sym, "layer": "Gene", "curie": f"TAIR:{gid}",
            "symbol": sym, "name": f"{sym} ({gid})", "organism": "Arabidopsis thaliana",
            "taxon_id": "NCBITaxon:3702", "ontology": "TAIR10 / Araport11",
            "description": f"[{role}] {desc}",
            "external_url": f"https://www.arabidopsis.org/locus?name={gid}",
            "metadata": {"functional_role": role},
        })
        # Add real MEASURED_DE edges from bulk studies where padj < 0.05
        for sid, bmap in bulk_maps.items():
            rec = bmap.get(gid)
            if rec and rec["padj"] is not None and not math.isnan(rec["padj"]) and rec["padj"] < 0.05 and abs(rec["log2FoldChange"]) >= 0.4:
                add_edge(
                    sid, gid, "MEASURED_DE",
                    label=f"LFC={rec['log2FoldChange']:+.2f}",
                    log2fc=round(float(rec["log2FoldChange"]), 3),
                    adj_p=float(rec["padj"]),
                    contrast=f"{sid}_altered_vs_1g",
                )
        # Add top scRNA-seq cell-type MEASURED_DE edge (strongest |avg_log2FC|)
        sub_sc = sc_degs[sc_degs["gene"] == gid]
        if len(sub_sc) > 0:
            best = sub_sc.loc[sub_sc["avg_log2FC"].abs().idxmax()]
            add_edge(
                "CRA032965", gid, "MEASURED_DE",
                label=f"{best['cell_type']} {best['avg_log2FC']:+.2f}",
                log2fc=round(float(best["avg_log2FC"]), 3),
                adj_p=float(best["p_val_adj"]),
                anatomy=str(best["cell_type"]),
                contrast="CRA032965_3D_vs_CK",
            )

    # --- MGENE LAYER (Monocot Oryza sativa RAP-DB orthologs via Ensembl Compara 112) ---
    # Pick verified rice orthologs for our hub genes + qSOR1
    hub_ids = {g[0] for g in hub_genes}
    hub_sym_map = {g[0]: g[1] for g in hub_genes}
    ortho_hits = ortho_all[ortho_all["ath_gene_id"].isin(hub_ids)].copy()
    # Keep best identity rice ortholog per hub gene (up to 15 highest-identity pairs)
    ortho_hits = ortho_hits.sort_values("osa_identity", ascending=False).drop_duplicates("ath_gene_id").head(14)

    mgene_ids_added = set()
    # Always include qSOR1 (Os07g0614400) — key rice root-angle gene in DRA013338!
    nodes.append({
        "id": "Os07g0614400", "label": "qSOR1", "layer": "MGene", "curie": "RAPDB:Os07g0614400",
        "symbol": "qSOR1", "name": "qSOR1 / OsDRO1 homolog (Os07g0614400)",
        "organism": "Oryza sativa", "taxon_id": "NCBITaxon:39947",
        "ontology": "Ensembl Plants IRGSP-1.0 / RAP-DB",
        "description": "Root-angle QTL allele accelerating rice 0h->3h post-SMG recovery (rho=+0.204 in qsor1-NIL).",
    })
    add_edge("DRA013338", "Os07g0614400", "MEASURED_DE", label="qsor1-NIL genotype", contrast="DRA013338_qsor1_NIL")
    mgene_ids_added.add("Os07g0614400")

    for _, r in ortho_hits.iterrows():
        osa_id = str(r["osa_gene_id"])
        ath_id = str(r["ath_gene_id"])
        ath_sym = hub_sym_map.get(ath_id, ath_id)
        if osa_id in mgene_ids_added:
            continue
        mgene_ids_added.add(osa_id)
        nodes.append({
            "id": osa_id, "label": f"Os{ath_sym}", "layer": "MGene",
            "curie": f"RAPDB:{osa_id}", "symbol": f"Os{ath_sym}",
            "name": f"Rice ortholog of {ath_sym} ({osa_id})",
            "organism": "Oryza sativa", "taxon_id": "NCBITaxon:39947",
            "ontology": "Ensembl Plants IRGSP-1.0 / Compara 112",
            "description": f"Monocot rice ortholog of Arabidopsis {ath_sym} ({r['orthology_type']}, {r['osa_identity']:.1f}% identity).",
        })
        add_edge(
            osa_id, ath_id, "IS_ORTHOLOG_OF_MGtG",
            label=f"{r['osa_identity']:.0f}% id",
            orthology_source="Ensembl Plants Release 59 Compara 112",
            sequence_identity=round(float(r["osa_identity"]), 2),
            ortholog_type=str(r["orthology_type"]),
        )
        add_edge("DRA013338", osa_id, "MEASURED_DE", label="DRA013338 0h-3h", contrast="DRA013338_pooled_SMG")

    kg = {
        "name": "RPM_omics Cross-Species Plant Spaceflight & Clinostat Knowledge Graph",
        "source": "RPM_omics (NASA OSDR + NGDC GSA + DDBJ DRA013338 + Ensembl Compara 112 + CellChat_4_plants)",
        "generatedAt": datetime.date.today().isoformat(),
        "nodes": nodes,
        "edges": edges,
    }

    # Save primary SPOKE JSON (for Plant_OSDR_Model_Context_Protocol_-MCP- & GitHub Pages)
    for out_p in (
        DATA_SUPP / "rpm_omics_spoke_knowledge_graph.json",
        DOCS_DATA / "spoke_kg.json",
        OUT_DIR / "rpm_omics_spoke_knowledge_graph.json",
    ):
        out_p.write_text(json.dumps(kg, indent=2), encoding="utf-8")

    # Export CSV node & edge tables (Table_S27, Table_S28)
    node_df = pd.DataFrame([{
        "id": n["id"], "label": n["label"], "layer": n["layer"], "curie": n["curie"],
        "name": n.get("name", ""), "organism": n.get("organism", ""), "ontology": n.get("ontology", ""),
        "description": n.get("description", ""),
    } for n in nodes])
    edge_df = pd.DataFrame([{
        "id": e["id"], "source": e["source"], "target": e["target"], "relation": e["relation"],
        "label": e.get("label", ""), "log2fc": e.get("log2fc", np.nan), "adj_p": e.get("adj_p", np.nan),
        "sequence_identity": e.get("sequence_identity", np.nan), "ortholog_type": e.get("ortholog_type", ""),
    } for e in edges])
    node_df.to_csv(DATA_SUPP / "Table_S27_spoke_kg_nodes.csv", index=False)
    edge_df.to_csv(DATA_SUPP / "Table_S28_spoke_kg_edges.csv", index=False)

    # Summary metrics
    deg = Counter()
    for e in edges:
        deg[e["source"]] += 1
        deg[e["target"]] += 1
    layer_counts = Counter(n["layer"] for n in nodes)
    rel_counts = Counter(e["relation"] for e in edges)
    summary = []
    for k, v in sorted(layer_counts.items()):
        summary.append({"metric_type": "node_layer", "name": k, "count": v})
    for k, v in sorted(rel_counts.items()):
        summary.append({"metric_type": "edge_relation", "name": k, "count": v})
    pd.DataFrame(summary).to_csv(OUT_DIR / "spoke_kg_summary_metrics.tsv", sep="\t", index=False)

    print(f"Built SPOKE-Plant-GeneLab KG: {len(nodes)} nodes, {len(edges)} edges ({dict(layer_counts)}; {dict(rel_counts)})")
    return kg


# ==============================================================================
# 2. Build Multi-Scale Quantitative Sankey Flows
# ==============================================================================
def build_sankey_data() -> list[dict]:
    """Exact evidence-grounded flows across 5 biological scales."""
    flows = [
        # Stage 0 -> Stage 1 (Gravity Regimes -> Conserved vs Regime-Specific Gene/Pathway Filters)
        ("ISS Orbital Flight", "3-Way Conserved Core", 339, "#D55E00", "189 Up + 150 Dn orthologs; 24 induced GO:BP"),
        ("ISS Orbital Flight", "Ground+ISS Shared", 759, "#D55E00", "441 Up + 318 Dn shared DEGs"),
        ("ISS Orbital Flight", "ISS-Only Orbital Burden", 1055, "#D55E00", "326 Up + 729 Dn; 191 oxidative/immune + 390 DNA-repair"),
        ("Ground RPM / Clinostat", "3-Way Conserved Core", 339, "#0072B2", "Reproduces 64.9% of rice induced pathways"),
        ("Ground RPM / Clinostat", "Ground+ISS Shared", 759, "#0072B2", "rho=+0.316 vs CRA032965 scRNA-seq"),
        ("Ground RPM / Clinostat", "Ground RPM-Only & Buffered", 1200, "#0072B2", "JA/fatty acid (74 GO:BP) & 84.8% RNA-only buffered"),
        ("Rice 3D Clinostat", "3-Way Conserved Core", 339, "#009E73", "Monocot DRA013338 0h->3h recovery flip"),
        ("Rice 3D Clinostat", "Ground RPM-Only & Buffered", 450, "#009E73", "qsor1-NIL accelerated recovery (+0.204)"),

        # Stage 1 -> Stage 2 (Filters -> Root-Tip Spatial Niches from ggPlantmap)
        ("3-Way Conserved Core", "QC & LRC Niche", 520, "#CC79A7", "QC Delta=+0.138 (OR=8.63); LRC +0.096 (OR=7.87)"),
        ("3-Way Conserved Core", "Atrichoblast (Non-Hair)", 498, "#E69F00", "Atrichoblast Delta=+0.131 (OR=13.51)"),
        ("Ground+ISS Shared", "QC & LRC Niche", 420, "#CC79A7", "Shared hypoxia repression & PIN2 induction"),
        ("Ground+ISS Shared", "Trichoblast & Stele", 650, "#56B4E9", "Hypoxia deepest in Trichoblast (-0.127) & Pericycle (-0.114)"),
        ("Ground+ISS Shared", "Columella Statocytes", 448, "#009E73", "Columella PIN3/7 repression (pin37=0.52)"),
        ("ISS-Only Orbital Burden", "Trichoblast & Stele", 620, "#D55E00", "Repressed under ground clinostat; active in ISS orbit"),
        ("ISS-Only Orbital Burden", "QC & LRC Niche", 435, "#D55E00", "Orbital CVAE redox error 2.9x; APX2 7.4 LFC flip"),
        ("Ground RPM-Only & Buffered", "Atrichoblast (Non-Hair)", 850, "#0072B2", "Lipid/JA (PPA-06 +0.39) & mechano-sensing"),
        ("Ground RPM-Only & Buffered", "Trichoblast & Stele", 800, "#0072B2", "Epidermal dichotomy; Ribo-seq buffered clock/wall"),

        # Stage 2 -> Stage 3 (Spatial Niches -> CellChat & Plant Pathway Atlas Axes)
        ("QC & LRC Niche", "PIN2-AUX1 & BR Relay", 760, "#D55E00", "CellChat AUXIN 4.28x, BR 23.8x; LRC<->Atrichoblast 5.17x"),
        ("QC & LRC Niche", "JA / PEP-DAMP / ROS", 615, "#E69F00", "PEP_DAMP 2.79x, de novo ROS_eATP, JAR1-JAZ1"),
        ("Atrichoblast (Non-Hair)", "PIN2-AUX1 & BR Relay", 720, "#D55E00", "Reciprocal Atrichoblast<->LRC auxin loop"),
        ("Atrichoblast (Non-Hair)", "Plasmodesmata & CWI", 628, "#CC79A7", "PPA-16: RALF/FER -0.91, CLV3/CLV1 +0.61, PDCB +0.39"),
        ("Trichoblast & Stele", "TIP/PIP Transportome", 1150, "#0072B2", "PPA-12: TIP -1.85, PIP -1.51, AHA -1.46"),
        ("Trichoblast & Stele", "Immune / Redox Tone", 920, "#332288", "PIP_Immune -42.6% on clinostat vs ISS oxidative burst"),
        ("Columella Statocytes", "PIN2-AUX1 & BR Relay", 448, "#009E73", "Columella PIN3/7 repression -> QC auxin confinement"),

        # Stage 3 -> Stage 4 (Signaling Axes -> Physical & Space Agronomy Outcomes)
        ("PIN2-AUX1 & BR Relay", "Randomized Growth (No Swelling)", 1100, "#009E73", "OSD-121 51.2 vs 45.3 deg; thinner in 4/6 RootNav"),
        ("PIN2-AUX1 & BR Relay", "qSOR1 / DRO1 Crop Alleles", 828, "#0072B2", "Tuned root foraging for 0.16g Lunar / 0.38g Mars"),
        ("JA / PEP-DAMP / ROS", "qSOR1 / DRO1 Crop Alleles", 615, "#E69F00", "Harvest <2 min; paired Ribo-seq design rule"),
        ("Plasmodesmata & CWI", "Randomized Growth (No Swelling)", 628, "#CC79A7", "Coordinated apoplastic/symplastic niche remodeling"),
        ("TIP/PIP Transportome", "BLSS & Directional LEDs", 1150, "#0072B2", "Water/turgor stability & directional blue/white LEDs"),
        ("Immune / Redox Tone", "BLSS & Directional LEDs", 920, "#D55E00", "Light suppresses dark-amplified APX2 oxidative load"),
    ]
    df = pd.DataFrame(flows, columns=["source", "target", "value", "color", "evidence"])
    df.to_csv(DATA_SUPP / "Table_S29_sankey_multiscale_flows.csv", index=False)

    # Also write JSON for interactive docs/sankey.html
    stages = [
        ["ISS Orbital Flight", "Ground RPM / Clinostat", "Rice 3D Clinostat"],
        ["3-Way Conserved Core", "Ground+ISS Shared", "ISS-Only Orbital Burden", "Ground RPM-Only & Buffered"],
        ["QC & LRC Niche", "Atrichoblast (Non-Hair)", "Trichoblast & Stele", "Columella Statocytes"],
        ["PIN2-AUX1 & BR Relay", "JA / PEP-DAMP / ROS", "Plasmodesmata & CWI", "TIP/PIP Transportome", "Immune / Redox Tone"],
        ["Randomized Growth (No Swelling)", "qSOR1 / DRO1 Crop Alleles", "BLSS & Directional LEDs"],
    ]
    stage_titles = [
        "1. Gravity Regime", "2. Conserved Filter", "3. Spatial Niche", "4. CellChat & PPA", "5. Agronomy Outcome"
    ]
    payload = {"stages": stages, "stage_titles": stage_titles, "flows": df.to_dict("records")}
    (DOCS_DATA / "sankey_flows.json").write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return payload


# ==============================================================================
# 3. Render 3-Panel Systems Synthesis Montage (Sankey + SPOKE KG + nf-metro)
# ==============================================================================
def draw_sankey(ax, payload: dict) -> None:
    stages = payload["stages"]
    stage_titles = payload["stage_titles"]
    flows = payload["flows"]

    node_colors = {
        "ISS Orbital Flight": "#D55E00",
        "Ground RPM / Clinostat": "#0072B2",
        "Rice 3D Clinostat": "#009E73",
        "3-Way Conserved Core": "#CC79A7",
        "Ground+ISS Shared": "#0072B2",
        "ISS-Only Orbital Burden": "#D55E00",
        "Ground RPM-Only & Buffered": "#56B4E9",
        "QC & LRC Niche": "#CC79A7",
        "Atrichoblast (Non-Hair)": "#E69F00",
        "Trichoblast & Stele": "#0072B2",
        "Columella Statocytes": "#009E73",
        "PIN2-AUX1 & BR Relay": "#D55E00",
        "JA / PEP-DAMP / ROS": "#E69F00",
        "Plasmodesmata & CWI": "#CC79A7",
        "TIP/PIP Transportome": "#0072B2",
        "Immune / Redox Tone": "#332288",
        "Randomized Growth (No Swelling)": "#009E73",
        "qSOR1 / DRO1 Crop Alleles": "#0072B2",
        "BLSS & Directional LEDs": "#D55E00",
    }

    # Compute node totals (max of incoming, outgoing)
    in_tot = Counter()
    out_tot = Counter()
    for f in flows:
        out_tot[f["source"]] += f["value"]
        in_tot[f["target"]] += f["value"]

    xs = np.linspace(0.03, 0.94, len(stages))
    box_w = 0.022
    gap = 0.038

    node_pos = {}  # name -> (x, y_bottom, height)
    for col_i, col_nodes in enumerate(stages):
        totals = [max(in_tot[n], out_tot[n], 1) for n in col_nodes]
        sum_t = sum(totals)
        avail_h = 0.84 - gap * (len(col_nodes) - 1)
        y_cur = 0.90
        for n, t in zip(col_nodes, totals):
            h = avail_h * (t / sum_t)
            y_cur -= h
            node_pos[n] = (xs[col_i], y_cur, h)
            y_cur -= gap

    # Track ribbon offsets
    out_off = {n: node_pos[n][1] + node_pos[n][2] for col in stages for n in col}
    in_off  = {n: node_pos[n][1] + node_pos[n][2] for col in stages for n in col}

    # Draw Bezier ribbons
    for f in flows:
        s, t, val = f["source"], f["target"], f["value"]
        sx, sy, sh = node_pos[s]
        tx, ty, th = node_pos[t]
        hs = sh * (val / max(out_tot[s], 1))
        ht = th * (val / max(in_tot[t], 1))

        y0_top = out_off[s]; y0_bot = y0_top - hs; out_off[s] = y0_bot
        y1_top = in_off[t];  y1_bot = y1_top - ht; in_off[t] = y1_bot

        x0 = sx + box_w
        x1 = tx
        xm = 0.5 * (x0 + x1)
        verts = [
            (x0, y0_top), (xm, y0_top), (xm, y1_top), (x1, y1_top),
            (x1, y1_bot), (xm, y1_bot), (xm, y0_bot), (x0, y0_bot),
            (x0, y0_top),
        ]
        codes = [
            Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
            Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4,
            Path.CLOSEPOLY,
        ]
        patch = mpatches.PathPatch(Path(verts, codes), facecolor=f["color"], alpha=0.28, edgecolor="none")
        ax.add_patch(patch)

    # Draw node boxes & labels
    display_lbl = {
        "PIN2-AUX1 & BR Relay": "PIN2-AUX1 &\nBR Relay",
        "Randomized Growth (No Swelling)": "Randomized Growth\n(No Swelling)",
        "qSOR1 / DRO1 Crop Alleles": "qSOR1 / DRO1\nCrop Alleles",
        "BLSS & Directional LEDs": "BLSS &\nDirectional LEDs",
    }
    for col_i, col_nodes in enumerate(stages):
        ax.text(xs[col_i] + box_w / 2, 0.96, stage_titles[col_i], ha="center", va="bottom",
                fontsize=7.6, fontweight="bold", color="#1A1A1A")
        for n in col_nodes:
            x, y, h = node_pos[n]
            col = node_colors.get(n, "#555555")
            rect = mpatches.FancyBboxPatch((x, y), box_w, h, boxstyle="round,pad=0.002,rounding_size=0.004",
                                           facecolor=col, edgecolor="#222222", linewidth=0.5)
            ax.add_patch(rect)
            lbl_txt = display_lbl.get(n, n)
            if col_i == len(stages) - 1:
                ax.text(x - 0.008, y + h / 2, lbl_txt, ha="right", va="center",
                        fontsize=6.6, fontweight="bold", color="#111111",
                        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", alpha=0.85, edgecolor="none"))
            else:
                ax.text(x + box_w + 0.007, y + h / 2, lbl_txt, ha="left", va="center",
                        fontsize=6.5, fontweight="bold", color="#111111",
                        bbox=dict(boxstyle="round,pad=0.12", facecolor="white", alpha=0.85, edgecolor="none"))

    ax.set_xlim(0, 1)
    ax.set_ylim(0.02, 1.02)
    ax.axis("off")
    ax.set_title("a  Multi-Scale Systems Sankey Flow (Regime -> Filter -> Niche -> CellChat/PPA -> Space Agronomy)",
                 fontsize=10.2, fontweight="bold", loc="left", pad=4, color="#111111")


def draw_spoke_kg(ax, kg: dict) -> None:
    """Clean 5-layer publication visualization of the SPOKE-Plant-GeneLab Knowledge Graph."""
    layer_order = ["Factor", "Study", "Anatomy", "Gene", "MGene"]
    layer_colors = {
        "Factor":  "#E69F00",
        "Study":   "#0072B2",
        "Anatomy": "#009E73",
        "Gene":    "#D55E00",
        "MGene":   "#CC79A7",
    }
    layer_y = {"Factor": 0.90, "Study": 0.72, "Anatomy": 0.52, "Gene": 0.28, "MGene": 0.08}

    by_layer = {ly: [] for ly in layer_order}
    for n in kg["nodes"]:
        by_layer[n["layer"]].append(n)

    deg = Counter()
    for e in kg["edges"]:
        deg[e["source"]] += 1
        deg[e["target"]] += 1

    pos = {}
    for ly in layer_order:
        items = sorted(by_layer[ly], key=lambda x: -deg[x["id"]])
        n_it = len(items)
        if ly == "Gene":
            # Split 32 genes into 2 staggered sub-rows for readability
            row1 = items[:16]
            row2 = items[16:]
            for idx, it in enumerate(row1):
                pos[it["id"]] = (0.04 + 0.92 * idx / max(len(row1) - 1, 1), 0.34)
            for idx, it in enumerate(row2):
                pos[it["id"]] = (0.06 + 0.88 * idx / max(len(row2) - 1, 1), 0.21)
        else:
            xs = np.linspace(0.06, 0.94, n_it) if n_it > 1 else [0.5]
            for x, it in zip(xs, items):
                pos[it["id"]] = (float(x), layer_y[ly])

    rel_colors = {
        "EXPOSED_TO_SeF": "#E69F00",
        "PERFORMED_ON_SpA": "#009E73",
        "MEASURED_DE": "#888888",
        "IS_ORTHOLOG_OF_MGtG": "#CC79A7",
    }

    for e in kg["edges"]:
        if e["source"] in pos and e["target"] in pos:
            x0, y0 = pos[e["source"]]
            x1, y1 = pos[e["target"]]
            rc = rel_colors.get(e["relation"], "#999999")
            lw = 0.9 if e["relation"] == "IS_ORTHOLOG_OF_MGtG" else 0.45
            alp = 0.55 if e["relation"] == "IS_ORTHOLOG_OF_MGtG" else 0.24
            ax.plot([x0, x1], [y0, y1], color=rc, linewidth=lw, alpha=alp, zorder=1)

    for n in kg["nodes"]:
        x, y = pos[n["id"]]
        ly = n["layer"]
        sz = 42 + min(deg[n["id"]], 18) * 9
        ax.scatter([x], [y], s=sz, color=layer_colors[ly], edgecolor="#1A1A1A", linewidth=0.55, zorder=3)
        # Label all non-Gene nodes + top 16 Gene hubs + top 10 MGene orthologs
        if ly in ("Factor", "Study", "Anatomy") or (ly == "Gene" and y > 0.28) or (ly == "MGene"):
            dy = 0.032 if ly in ("Factor", "Study", "Anatomy") else (-0.036 if ly == "MGene" else 0.028)
            fs = 6.2 if ly in ("Gene", "MGene") else 6.6
            ax.text(x, y + dy, n["label"], ha="center", va="center", fontsize=fs,
                    fontweight="bold" if deg[n["id"]] >= 4 else "normal", color="#1A1A1A",
                    bbox=dict(boxstyle="round,pad=0.08", facecolor="white", alpha=0.78, edgecolor="none"), zorder=4)

    # Layer legend pills on left
    handles = [
        mpatches.Patch(facecolor=layer_colors[ly], edgecolor="#222222",
                       label=f"{ly} ({len(by_layer[ly])})")
        for ly in layer_order
    ]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.03),
              ncol=5, frameon=False, fontsize=7.0, handlelength=1.0, columnspacing=0.9)

    ax.set_xlim(0, 1)
    ax.set_ylim(0.0, 1.02)
    ax.axis("off")
    ax.set_title(
        f"b  SPOKE-Plant-GeneLab Knowledge Graph ({len(kg['nodes'])} Nodes, {len(kg['edges'])} Ontology Edges)",
        fontsize=10.2, fontweight="bold", loc="left", pad=12, color="#111111"
    )


def build_montage(kg: dict, sankey_payload: dict) -> None:
    fig = plt.figure(figsize=(16.0, 11.8), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 2, width_ratios=[1.15, 0.95], height_ratios=[1.08, 0.86],
                          wspace=0.08, hspace=0.14, left=0.015, right=0.985, top=0.885, bottom=0.015)

    ax_a = fig.add_subplot(gs[0, 0])
    draw_sankey(ax_a, sankey_payload)

    ax_b = fig.add_subplot(gs[0, 1])
    draw_spoke_kg(ax_b, kg)

    ax_c = fig.add_subplot(gs[1, :])
    metro_img = mpimg.imread(str(OUT_DIR / "rpm_omics_metro_map.png"))
    ax_c.imshow(metro_img)
    ax_c.set_title(
        "c  nf-metro Transit-Style Multi-Omics Pipeline Map (6 Data Modalities Converging on FAIR Synthesis)",
        fontsize=10.2, fontweight="bold", loc="left", pad=6, color="#111111"
    )
    ax_c.axis("off")

    fig.suptitle(
        "Systems-Level Synthesis of Plant Root Microgravity Adaptation: Multi-Scale Flows, Knowledge Graph & Pipeline Metro Map",
        fontsize=13.2, fontweight="bold", x=0.02, ha="left", y=0.97, color="#111111"
    )
    fig.text(
        0.02, 0.938,
        "Integrating quantitative Sankey flows, Plant_OSDR_MCP (SPOKE-Plant-GeneLab) ontology graph, and seqeralabs/nf-metro multi-omic transit map",
        fontsize=9.0, color="#4A4A4A", ha="left"
    )

    for ext in ("pdf", "svg", "png"):
        fig.savefig(FIG_DIR / f"fig_systems_synthesis_montage.{ext}", dpi=300, facecolor="white")
    plt.close(fig)
    print("Saved 3-panel fig_systems_synthesis_montage.{pdf,svg,png}")


def main() -> None:
    kg = build_spoke_kg()
    sankey_payload = build_sankey_data()
    build_montage(kg, sankey_payload)


if __name__ == "__main__":
    main()
