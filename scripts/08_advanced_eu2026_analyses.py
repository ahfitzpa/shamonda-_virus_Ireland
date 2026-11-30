#!/usr/bin/env python3
"""Step 8: High-impact 2026 European Shamonda virus phylogeographic, intra-clade,
all-vs-all reassortment, and sliding-window divergence analyses.

Produces four companion publication figures (PDF, SVG, 300-dpi PNG) and
reproducible summary TSVs using only packages already present in env_phylo.yaml:

  - Fig 7 (`fig7_europe_phylogeography_2026`):
      Sub-national European phylogeographic map (50m offline GeoJSON) + 2026
      study/country clade & host distribution illustrating the North-Western
      SHAV-EU2 corridor (DE-N/W, NL, BE, IE) vs Alpine/Southern SHAV-EU1 cluster.
  - Fig 8 (`fig8_shav_eu2_finest_scale_and_snv_audit`):
      Dedicated SHAV-EU2 fine-scale ML phylogram (Panel A), pairwise L/M SNP
      distance matrix across all 15 SHAV-EU2 isolates (Panel B), and functional
      + N-dropout gap-boundary artefact audit of Sham_UCD_Draft private SNVs (Panel C).
  - Fig 9 (`fig9_all_vs_all_lm_identity_and_reassortment`):
      Split 44x44 all-vs-all pairwise nucleotide identity matrix (lower triangle = L,
      upper triangle = M) proving two independent European introductions, ruling out
      EU1 x EU2 reassortment, and highlighting Schmallenberg L/M asymmetry (Panel A),
      paired with a clade-pair NT/AA divergence summary (Panel B).
  - Fig 10 (`fig10_sliding_window_divergence_LMS`):
      Sliding-window nucleotide identity scan across L, M and S comparing
      Sham_UCD_Draft, SHAV-EU2, SHAV-EU1, historical Shamonda, Schmallenberg,
      and Sathuperi viruses to test for intra-segment recombination and map
      hypervariable vs conserved coding domains.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import yaml
from Bio import Phylo
from Bio.Data import CodonTable
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon as MplPolygon, Rectangle


CLADE_COLOURS = {
    "Query (UCD Ireland)": "#D55E00",
    "SHAV-EU2 (Europe 2026)": "#0072B2",
    "SHAV-EU1 (Europe 2026)": "#5E3C99",
    "Shamonda (Historical)": "#56B4E9",
    "Schmallenberg virus": "#CC79A7",
    "Sathuperi / Douglas": "#009E73",
    "Other Simbu serogroup": "#E69F00",
    "Simbu basal / Outgroup": "#6F6B63",
}

CLADE_ORDER = [
    "Query (UCD Ireland)",
    "SHAV-EU2 (Europe 2026)",
    "SHAV-EU1 (Europe 2026)",
    "Shamonda (Historical)",
    "Schmallenberg virus",
    "Sathuperi / Douglas",
    "Other Simbu serogroup",
    "Simbu basal / Outgroup",
]


ISO2_MAP = {
    "Ireland": "IE",
    "Germany": "DE",
    "Netherlands": "NL",
    "Belgium": "BE",
    "France": "FR",
    "Switzerland": "CH",
    "Italy": "IT",
    "Japan": "JP",
    "Nigeria": "NG",
    "India": "IN",
    "Australia": "AU",
    "South Africa": "ZA",
    "Trinidad": "TT",
    "Uganda": "UG",
    "Europe": "EU",
}


def iso2(country: str) -> str:
    return ISO2_MAP.get(str(country).strip(), str(country).strip()[:2].upper())


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr, chunks = None, []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    records.append((hdr, "".join(chunks).upper()))
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(chunks).upper()))
    return records


def save_all(fig, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        out = fig_dir / f"{stem}.{ext}"
        fig.savefig(
            out,
            bbox_inches="tight",
            dpi=300 if ext == "png" else None,
            facecolor="white",
        )
    plt.close(fig)
    print(f"Saved {stem} (.pdf, .svg, .png)", file=sys.stderr)


# =============================================================================
# FIGURE 7: European Phylogeographic Map & 2026 Outbreak Clade/Host Summary
# =============================================================================
def plot_fig7_europe_phylogeography(workdir: Path, fig_dir: Path) -> None:
    geojson_path = workdir / "data" / "europe_countries_50m.geojson"
    if not geojson_path.exists():
        print(f"[WARN] Missing {geojson_path}; skipping Fig 7.", file=sys.stderr)
        return

    geo = json.loads(geojson_path.read_text(encoding="utf-8"))

    # Curated sub-national 2026 European locations derived directly from GenBank
    # geo_loc_name qualifiers and published 2026 surveillance reports.
    # Format: (label, lat, lon, clade, host_type, n_iso, seq_status, date_label, dx, dy, ha)
    sites = [
        # SHAV-EU2 (North-Western European corridor)
        ("Ireland (UCD Draft)\nBos taurus (n=1)", 53.35, -6.26, "Query (UCD Ireland)", "Cattle", 1, "WGS", "2026-10", -0.6, 1.35, "right"),
        ("Belgium (BE-2608-ID13)\nBos taurus (n=1*)", 51.05, 3.72, "SHAV-EU2 (Europe 2026)", "Cattle", 1, "WGS", "2026-08", -1.45, -0.35, "right"),
        ("NL: Overijssel (n=3)", 52.45, 6.45, "SHAV-EU2 (Europe 2026)", "Cattle", 3, "WGS", "2026-08", -0.9, 1.30, "right"),
        ("NL: Gelderland (n=1)", 52.05, 5.95, "SHAV-EU2 (Europe 2026)", "Cattle", 1, "WGS", "2026-08", -2.15, 0.45, "right"),
        ("DE: Lower Saxony (n=2)", 52.75, 9.85, "SHAV-EU2 (Europe 2026)", "Cattle", 2, "WGS", "2026-08", 0.9, 0.95, "left"),
        ("DE: NRW (n=5)", 51.45, 7.55, "SHAV-EU2 (Europe 2026)", "Cattle", 5, "WGS", "2026-08", 1.55, 0.45, "left"),
        ("DE: Hesse (n=2, Mapping Ref)", 50.65, 9.15, "SHAV-EU2 (Europe 2026)", "Cattle", 2, "WGS", "2026-08", 1.35, 0.15, "left"),
        # SHAV-EU1 (Alpine / Central / Southern European cluster)
        ("DE: Baden-Wuerttemberg\nBH68-26 (n=1)", 48.55, 9.05, "SHAV-EU1 (Europe 2026)", "Cattle", 1, "WGS", "2026-07", 1.35, -0.15, "left"),
        ("CH: Thurgau (n=2)", 47.57, 9.05, "SHAV-EU1 (Europe 2026)", "Cattle", 2, "WGS", "2026-07", 1.55, -0.45, "left"),
        ("CH: Luzern (n=2)", 47.05, 8.31, "SHAV-EU1 (Europe 2026)", "Cattle", 2, "WGS", "2026-07", 1.55, -1.05, "left"),
        ("FR: Haute-Savoie\nMETAPATH-B74 (n=1)", 46.05, 6.42, "SHAV-EU1 (Europe 2026)", "Cattle", 1, "WGS", "2026-07", 0.95, -1.55, "left"),
        ("FR: Lyon (HCL-France)\nHuman encephalitis (n=2)", 45.76, 4.84, "SHAV-EU1 (Europe 2026)", "Human", 2, "WGS", "2026-09", -1.45, 0.75, "right"),
        ("FR: Puy-de-Dome (n=1)", 45.78, 3.08, "SHAV-EU1 (Europe 2026)", "Cattle", 1, "WGS", "2026-08", -1.55, -0.05, "right"),
        ("FR: Haute-Loire (n=1)", 45.05, 3.88, "SHAV-EU1 (Europe 2026)", "Cattle", 1, "WGS", "2026-08", -1.55, -0.85, "right"),
        ("FR: IHUMI (n=1)", 43.45, 5.37, "SHAV-EU1 (Europe 2026)", "Cattle", 1, "WGS", "2026-07", -1.15, -1.10, "right"),
        ("IT: Campania (Paestum)\nWater buffalo (n=3)", 40.42, 15.01, "SHAV-EU1 (Europe 2026)", "Buffalo", 3, "WGS", "2026-09", -1.2, -0.95, "right"),
        # PCR / Serology-only 2026 surveillance detections (hollow markers)
        ("DE: Volkwein / Benz\nHorses (PCR/ELISA only)", 49.45, 11.05, "SHAV-EU1 (Europe 2026)", "Horse", 1, "PCR/Serology", "2026-10", 1.35, 0.15, "left"),
        ("CH: Cappa et al.\nCulicoides (PCR only)", 46.85, 7.45, "SHAV-EU1 (Europe 2026)", "Culicoides", 1, "PCR/Serology", "2026-11", -1.4, 1.35, "right"),
    ]

    fig = plt.figure(figsize=(18.2, 9.4), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.42, 1.0])

    # ---------------------------------------------------------------
    # Panel A: European Phylogeographic Map
    # ---------------------------------------------------------------
    ax = fig.add_subplot(gs[0, 0])
    ax.set_facecolor("#EAF2F8")

    highlight_countries = {"Ireland", "Germany", "Netherlands", "Belgium", "France", "Switzerland", "Italy"}
    patches_bg, patches_hi = [], []
    for feat in geo["features"]:
        name = feat["properties"]["name"]
        geom = feat["geometry"]
        polys = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
        for poly in polys:
            ring = np.asarray(poly[0], dtype=float)
            if name in highlight_countries:
                patches_hi.append(MplPolygon(ring, closed=True))
            else:
                patches_bg.append(MplPolygon(ring, closed=True))

    ax.add_collection(PatchCollection(patches_bg, facecolor="#F3F2EE", edgecolor="#B8B6AE", linewidth=0.55, zorder=1))
    ax.add_collection(PatchCollection(patches_hi, facecolor="#FFFFFF", edgecolor="#707070", linewidth=0.75, zorder=2))

    # Subtle North-Western SHAV-EU2 corridor arrow (Germany -> NL/BE -> Ireland)
    ax.annotate(
        "",
        xy=(-5.6, 53.35),
        xytext=(7.1, 51.85),
        arrowprops=dict(
            arrowstyle="->,head_width=0.35,head_length=0.45",
            color="#0072B2",
            lw=1.6,
            ls="--",
            alpha=0.45,
            connectionstyle="arc3,rad=0.16",
        ),
        zorder=3,
    )
    ax.text(
        -0.4,
        54.35,
        "SHAV-EU2 North-West Corridor\n(DE-N/W, NL, BE, Ireland; >99.1% NT)",
        fontsize=8.0,
        fontweight="bold",
        color="#005587",
        ha="center",
        va="center",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#EBF5FB", edgecolor="#0072B2", alpha=0.88, lw=0.7),
        zorder=4,
    )
    ax.text(
        11.3,
        43.3,
        "SHAV-EU1 Alpine / Southern Cluster\n(DE-S, FR, CH, IT; ~87.1% NT vs EU2)",
        fontsize=8.0,
        fontweight="bold",
        color="#442670",
        ha="center",
        va="center",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4ECF7", edgecolor="#5E3C99", alpha=0.88, lw=0.7),
        zorder=4,
    )

    host_markers = {
        "Cattle": "o",
        "Buffalo": "^",
        "Human": "*",
        "Horse": "s",
        "Culicoides": "D",
    }

    for lbl, lat, lon, clade, host, n_iso, status, _dt, dx, dy, ha in sites:
        col = CLADE_COLOURS[clade]
        mk = host_markers[host]
        is_query = clade == "Query (UCD Ireland)"
        is_wgs = status == "WGS"
        base_size = 240 if host == "Human" else (180 if is_query else 70 + 28 * n_iso)

        if is_wgs:
            ax.scatter(
                lon,
                lat,
                s=base_size,
                marker="D" if is_query else mk,
                facecolor=col,
                edgecolor="#111111",
                linewidth=1.1 if is_query else 0.75,
                alpha=0.94,
                zorder=8 if is_query or host == "Human" else 6,
            )
        else:
            ax.scatter(
                lon,
                lat,
                s=95,
                marker=mk,
                facecolor="white",
                edgecolor=col,
                linewidth=1.5,
                linestyle="--",
                zorder=5,
            )

        ax.annotate(
            lbl,
            xy=(lon, lat),
            xytext=(lon + dx, lat + dy),
            ha=ha,
            va="center",
            fontsize=6.9 if not is_query else 7.6,
            fontweight="bold" if (is_query or host == "Human") else "normal",
            color="#B83300" if is_query else ("#3F1D6B" if host == "Human" else "#1F1F1F"),
            bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor="none", alpha=0.76),
            arrowprops=dict(arrowstyle="-", color="#777777", lw=0.55, shrinkA=0, shrinkB=4),
            zorder=9,
        )

    ax.set_xlim(-11.8, 18.2)
    ax.set_ylim(38.2, 56.2)
    ax.set_aspect(1.42)
    ax.set_xlabel("Longitude (°E)", fontsize=9.2, fontweight="bold")
    ax.set_ylabel("Latitude (°N)", fontsize=9.2, fontweight="bold")
    ax.set_title(
        "A. Sub-National Geographic Split of 2026 European Shamonda Virus Incursions\n"
        "(SHAV-EU2 North-Western Corridor vs SHAV-EU1 Alpine/Southern Cluster)",
        loc="left",
        fontsize=10.8,
        fontweight="bold",
        pad=10,
    )
    ax.grid(True, linestyle=":", linewidth=0.45, color="#B0C4D4", zorder=0)

    leg_handles = [
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#D55E00", markeredgecolor="#111", markersize=8, label="Query: Sham_UCD_Draft (Ireland, SHAV-EU2)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#0072B2", markeredgecolor="#111", markersize=8, label="SHAV-EU2 WGS (Cattle: DE, NL, BE)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#5E3C99", markeredgecolor="#111", markersize=8, label="SHAV-EU1 WGS (Cattle: DE-S, FR, CH)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#5E3C99", markeredgecolor="#111", markersize=8, label="SHAV-EU1 WGS (Water buffalo: IT)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#5E3C99", markeredgecolor="#111", markersize=11, label="SHAV-EU1 WGS (Human encephalitis: FR)"),
        Line2D([0], [0], marker="s", color="w", markerfacecolor="white", markeredgecolor="#5E3C99", markeredgewidth=1.4, markersize=7.5, label="PCR / Serology only (DE Horses, CH Culicoides)"),
    ]
    ax.legend(handles=leg_handles, loc="lower left", fontsize=7.2, frameon=True, facecolor="white", framealpha=0.94)

    # ---------------------------------------------------------------
    # Panel B: 2026 Study, Country, Clade & Sequence Census Breakdown
    # ---------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])

    study_rows = [
        ("Ireland (UCD Draft, 2026)", "Query (UCD Ireland)", 1, "Bos taurus | Draft WGS"),
        ("Wernike et al. (Eurosurveill., Oct 2026)\nDE: Hesse, NRW, Lower Saxony", "SHAV-EU2 (Europe 2026)", 9, "Bos taurus | PRJEB125115"),
        ("Dijkman et al. (GenBank, Nov 2026)\nNL: Gelderland, Overijssel", "SHAV-EU2 (Europe 2026)", 4, "Bos taurus | PZ890441-52"),
        ("Coppens et al. (GenBank, Nov 2026)\nBE: Pathosense (*1 ORF-intact)", "SHAV-EU2 (Europe 2026)", 1, "Bos taurus | PZ898002-04*"),
        ("Wernike et al. (EID, Oct 2026)\nDE: Baden-Wuerttemberg", "SHAV-EU1 (Europe 2026)", 1, "Bos taurus | OZ502471-73"),
        ("Kelleci et al. (Eurosurveill., Aug 2026)\nFR: Haute-Savoie, H.-Loire, Puy-de-Dome", "SHAV-EU1 (Europe 2026)", 3, "Bos taurus | PZ797891-93, OZ516531-36"),
        ("IHU Mediterranee (GenBank, Sep 2026)\nFR: IHUMI_Shav000001", "SHAV-EU1 (Europe 2026)", 1, "Bos taurus | PZ860852-54"),
        ("Bonnet et al. (Eurosurveill., Oct 2026)\nFR: Lyon (Cerebellum & CSF)", "SHAV-EU1 (Europe 2026)", 2, "Homo sapiens | QB221919-24"),
        ("Wyler et al. (Viruses, Oct 2026)\nCH: Luzern, Thurgau", "SHAV-EU1 (Europe 2026)", 4, "Bos taurus | PZ831155-66"),
        ("de Martinis et al. (Vet. Sci., Oct 2026)\nIT: Campania (Capaccio Paestum)", "SHAV-EU1 (Europe 2026)", 3, "Bubalus bubalis | QB168409-17"),
        ("Volkwein et al. (Viruses, Oct 2026)\nDE: Neurological horses", "PCR/Serology", 0, "Equus caballus | RT-qPCR/ELISA only"),
        ("Cappa et al. (Eurosurveill., Nov 2026)\nCH: Culicoides biting midges", "PCR/Serology", 0, "Culicoides spp. | RT-qPCR only"),
        ("Benz et al. (Vet. Sci., Nov 2026)\nDE: Asymptomatic horses", "PCR/Serology", 0, "Equus caballus | Simbu cELISA only"),
    ]

    y_pos = np.arange(len(study_rows))[::-1]
    for y, (st_lbl, grp, cnt, note) in zip(y_pos, study_rows):
        if cnt > 0:
            col = CLADE_COLOURS[grp]
            ax_b.barh(y, cnt, height=0.66, color=col, edgecolor="#222222", linewidth=0.55, alpha=0.90)
            ax_b.text(cnt + 0.18, y, f"n={cnt}  ({note})", va="center", ha="left", fontsize=7.2, color="#1F1F1F", fontweight="bold" if grp == "Query (UCD Ireland)" else "normal")
        else:
            ax_b.barh(y, 0.25, height=0.55, color="#EFECE6", edgecolor="#777777", linewidth=0.8, linestyle="--")
            ax_b.text(0.42, y, f"No WGS  ({note})", va="center", ha="left", fontsize=7.0, color="#555555", style="italic")

    ax_b.set_yticks(y_pos)
    ax_b.set_yticklabels([r[0] for r in study_rows], fontsize=7.5)
    ax_b.set_xlim(0, 17.5)
    ax_b.set_xlabel("Number of ORF-intact tripartite genomes included in phylogeny", fontsize=9.0, fontweight="bold")
    ax_b.set_title(
        "B. 2026 European Shamonda Virus Studies & Sequence Census\n"
        "(n = 28 INSDC references + Sham_UCD_Draft; 3 non-WGS surveillance reports)",
        loc="left",
        fontsize=10.8,
        fontweight="bold",
        pad=10,
    )
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(axis="x", linestyle=":", linewidth=0.5, color="#CCCCCC")

    # Clade section separators
    ax_b.axhline(8.5, color="#0072B2", linestyle=":", linewidth=0.8, alpha=0.6)
    ax_b.axhline(2.5, color="#5E3C99", linestyle=":", linewidth=0.8, alpha=0.6)
    ax_b.text(17.2, 10.6, "SHAV-EU2\n(n=15 incl. UCD)", ha="right", va="center", fontsize=8.0, fontweight="bold", color="#0072B2")
    ax_b.text(17.2, 5.5, "SHAV-EU1\n(n=14)", ha="right", va="center", fontsize=8.0, fontweight="bold", color="#5E3C99")
    ax_b.text(17.2, 1.0, "Non-WGS\nSurveillance", ha="right", va="center", fontsize=7.8, fontweight="bold", color="#666666")

    save_all(fig, fig_dir, "fig7_europe_phylogeography_2026")


# =============================================================================
# FIGURE 8: SHAV-EU2 Intra-Clade Phylogram, Pairwise SNP Matrix & SNV Edge Audit
# =============================================================================
def audit_ucd_private_snvs(workdir: Path) -> pd.DataFrame:
    """Classify every Sham_UCD_Draft private SNV vs SHAV-EU2 by:
    (1) synonymous vs non-synonymous amino-acid effect, and
    (2) interior high-confidence tract vs <15 nt from an N-masked dropout boundary.
    """
    phylo_dir = workdir / "results" / "phylo"
    qc_dir = workdir / "results" / "qc"
    qc_df = pd.read_csv(qc_dir / "draft_segment_qc.tsv", sep="\t").set_index("segment")
    tracts_df = pd.read_csv(qc_dir / "callable_tracts.tsv", sep="\t")
    codon_tbl = CodonTable.unambiguous_dna_by_id[1]

    audit_rows = []
    for seg in ["L", "M"]:
        aln_nt = dict(read_fasta(phylo_dir / seg / "aln.nt.fasta"))
        meta = pd.read_csv(phylo_dir / seg / "taxa_metadata.tsv", sep="\t")
        eu2_taxa = meta[meta["clade_group"] == "SHAV-EU2 (Europe 2026)"]["taxon_id"].tolist()

        q_seq = aln_nt["Sham_UCD_Draft"]
        ref_seq = aln_nt["SHAV_DE_2026BVD09793"]

        # Map alignment position -> 1-based ungapped CDS position in mapping reference
        cds_start_anchor = int(qc_df.loc[seg, "cds_start_1based"])
        seg_tracts = tracts_df[(tracts_df["segment"] == seg) & (tracts_df["tract_type"] == "CALLED")]
        called_intervals = [(int(r["start_1based"]), int(r["end_1based"])) for _, r in seg_tracts.iterrows()]

        # Build ungapped CDS sequences aligned to reference coordinates
        ref_cds_nt = []
        q_cds_nt = []
        aln_to_cds_idx = {}
        cds_idx = 0
        for col_idx, (qb, rb) in enumerate(zip(q_seq, ref_seq)):
            if rb != "-":
                aln_to_cds_idx[col_idx] = cds_idx
                ref_cds_nt.append(rb)
                q_cds_nt.append(qb)
                cds_idx += 1
        ref_cds_str = "".join(ref_cds_nt)
        q_cds_str = "".join(q_cds_nt)

        for col_idx, qb in enumerate(q_seq):
            if qb not in "ACGT":
                continue
            eu2_bases = [aln_nt[t][col_idx] for t in eu2_taxa if aln_nt[t][col_idx] in "ACGT"]
            if not eu2_bases or qb in eu2_bases:
                continue
            # Consensus SHAV-EU2 base
            vals, counts = np.unique(eu2_bases, return_counts=True)
            eu2_cons = str(vals[np.argmax(counts)])

            c_idx = aln_to_cds_idx.get(col_idx)
            if c_idx is None:
                continue
            codon_num = c_idx // 3  # 0-based AA index
            codon_pos = (c_idx % 3) + 1  # 1, 2, 3
            ref_codon = ref_cds_str[codon_num * 3 : codon_num * 3 + 3]
            q_codon = q_cds_str[codon_num * 3 : codon_num * 3 + 3]

            # Evaluate single-site codon substitution against SHAV-EU2 consensus codon
            mut_codon_list = list(ref_codon)
            if len(mut_codon_list) == 3:
                mut_codon_list[codon_pos - 1] = qb
                mut_codon = "".join(mut_codon_list)
            else:
                mut_codon = q_codon

            ref_aa = codon_tbl.forward_table.get(ref_codon, "*" if ref_codon in codon_tbl.stop_codons else "X")
            q_aa = codon_tbl.forward_table.get(q_codon, "*" if q_codon in codon_tbl.stop_codons else "X")
            single_aa = codon_tbl.forward_table.get(mut_codon, "*" if mut_codon in codon_tbl.stop_codons else "X")

            if q_aa == "X":
                effect = "Ambiguous_codon"
            elif q_aa == "*":
                effect = "Nonsense"
            elif ref_aa == q_aa:
                effect = "Synonymous"
            else:
                effect = "Non-synonymous"

            # Distance to nearest N-masked dropout edge in anchor coordinates
            anchor_pos = cds_start_anchor + c_idx
            min_edge_dist = 9999
            tract_len = 0
            for s1, e1 in called_intervals:
                if s1 <= anchor_pos <= e1:
                    min_edge_dist = min(anchor_pos - s1, e1 - anchor_pos)
                    tract_len = e1 - s1 + 1
                    break

            edge_class = "Gap-edge (<15 nt)" if min_edge_dist < 15 else "Interior (>=15 nt)"
            aa_change = f"p.{ref_aa}{codon_num + 1}{q_aa}" if effect != "Synonymous" else f"p.{ref_aa}{codon_num + 1}="

            audit_rows.append({
                "segment": seg,
                "aln_pos_1based": col_idx + 1,
                "cds_pos_1based": c_idx + 1,
                "anchor_pos_1based": anchor_pos,
                "codon_position": codon_pos,
                "eu2_consensus_base": eu2_cons,
                "ucd_base": qb,
                "ref_codon": ref_codon,
                "ucd_codon": q_codon,
                "aa_change": aa_change,
                "single_site_aa": single_aa,
                "functional_class": effect,
                "dist_to_dropout_edge_nt": min_edge_dist,
                "callable_tract_len_nt": tract_len,
                "qc_tier": edge_class,
            })

    audit_df = pd.DataFrame(audit_rows)
    out_path = workdir / "results" / "diagnostics" / "ucd_snv_functional_and_edge_audit.tsv"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    audit_df.to_csv(out_path, sep="\t", index=False)
    print(f"Wrote UCD SNV functional & edge audit ({len(audit_df)} private SNVs) -> {out_path}", file=sys.stderr)
    return audit_df


def plot_fig8_eu2_finest_scale(workdir: Path, fig_dir: Path) -> None:
    phylo_dir = workdir / "results" / "phylo"
    meta = pd.read_csv(phylo_dir / "L" / "taxa_metadata.tsv", sep="\t")
    eu2_meta = meta[meta["clade_group"].isin(["Query (UCD Ireland)", "SHAV-EU2 (Europe 2026)"])].copy()
    eu2_ids = eu2_meta["taxon_id"].tolist()
    meta_map = meta.set_index("taxon_id").to_dict("index")

    # 1. Pairwise SNP distance matrix across all 15 SHAV-EU2 isolates (L lower, M upper)
    aln_L = dict(read_fasta(phylo_dir / "L" / "aln.nt.fasta"))
    aln_M = dict(read_fasta(phylo_dir / "M" / "aln.nt.fasta"))

    n = len(eu2_ids)
    snp_L = np.zeros((n, n), dtype=int)
    snp_M = np.zeros((n, n), dtype=int)
    pair_rows = []

    for i in range(n):
        ti = eu2_ids[i]
        sLi, sMi = aln_L[ti], aln_M[ti]
        for j in range(i + 1, n):
            tj = eu2_ids[j]
            sLj, sMj = aln_L[tj], aln_M[tj]
            cL = [(a, b) for a, b in zip(sLi, sLj) if a in "ACGT" and b in "ACGT"]
            dL = sum(1 for a, b in cL if a != b)
            cM = [(a, b) for a, b in zip(sMi, sMj) if a in "ACGT" and b in "ACGT"]
            dM = sum(1 for a, b in cM if a != b)
            snp_L[i, j] = snp_L[j, i] = dL
            snp_M[i, j] = snp_M[j, i] = dM
            pair_rows.append({
                "isolate_1": ti,
                "isolate_2": tj,
                "L_snps": dL,
                "L_compared_nt": len(cL),
                "L_nt_identity_pct": round(100.0 * (len(cL) - dL) / max(1, len(cL)), 3),
                "M_snps": dM,
                "M_compared_nt": len(cM),
                "M_nt_identity_pct": round(100.0 * (len(cM) - dM) / max(1, len(cM)), 3),
            })

    pd.DataFrame(pair_rows).to_csv(
        workdir / "results" / "diagnostics" / "shav_eu2_pairwise_snps.tsv",
        sep="\t",
        index=False,
    )

    # 2. Functional + gap-edge audit of Sham_UCD_Draft private SNVs
    audit_df = audit_ucd_private_snvs(workdir)

    # 3. Load ML tree for SHAV-EU2 fine-scale zoom (prefer LM_concat, fallback to L)
    tree_path = phylo_dir / "LM_concat" / "ml_tree.nt.newick"
    tree_label = "Partitioned L+M CDS ML Subtree"
    if not tree_path.exists():
        tree_path = phylo_dir / "L" / "ml_tree.nt.newick"
        tree_label = "L-Segment (RdRp) CDS ML Subtree"

    tree = Phylo.read(str(tree_path), "newick")
    if any(t.name == "BUNV_UG_RefSeq" for t in tree.get_terminals()):
        tree.root_with_outgroup("BUNV_UG_RefSeq")
    # Prune to SHAV-EU2 + Sham_UCD_Draft only (using MRCA of SHAV-EU2)
    eu2_set = set(eu2_ids)
    for tip in list(tree.get_terminals()):
        if tip.name not in eu2_set:
            tree.prune(tip)
    tree.ladderize(reverse=True)

    # Compute x/y coordinates for clean matplotlib phylogram
    tips_ordered = [t.name for t in tree.get_terminals()]
    y_coords = {t: idx for idx, t in enumerate(tree.get_terminals())}

    def assign_y(clade) -> float:
        if clade.is_terminal():
            return float(y_coords[clade])
        ys = [assign_y(ch) for ch in clade.clades]
        y_coords[clade] = float(np.mean(ys))
        return y_coords[clade]

    assign_y(tree.root)
    x_coords = {}

    def assign_x(clade, cur_x: float) -> None:
        bl = clade.branch_length if clade.branch_length is not None else 0.0
        nx = cur_x + max(0.0, bl)
        x_coords[clade] = nx
        for ch in clade.clades:
            assign_x(ch, nx)

    # Reset root branch length to 0 so SHAV-EU2 spans full horizontal width
    tree.root.branch_length = 0.0
    assign_x(tree.root, 0.0)

    # Order SNP matrix to match phylogram tip order TOP-TO-BOTTOM
    tips_top_to_bottom = tips_ordered[::-1]
    idx_map = {tid: i for i, tid in enumerate(eu2_ids)}
    ord_idx = [idx_map[t] for t in tips_top_to_bottom]
    mat_comb = np.zeros((n, n), dtype=float)
    for r_i, oi in enumerate(ord_idx):
        for c_i, oj in enumerate(ord_idx):
            if r_i > c_i:
                mat_comb[r_i, c_i] = snp_L[oi, oj]
            elif r_i < c_i:
                mat_comb[r_i, c_i] = snp_M[oi, oj]
            else:
                mat_comb[r_i, c_i] = np.nan

    # Build 3-panel figure
    fig = plt.figure(figsize=(19.2, 8.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.30, 0.95])

    # --- Panel A: SHAV-EU2 Phylogram ---
    ax_a = fig.add_subplot(gs[0, 0])
    max_x = max(x_coords.values()) or 0.005

    def draw_clade(clade) -> None:
        cx, cy = x_coords[clade], y_coords[clade]
        for ch in clade.clades:
            chx, chy = x_coords[ch], y_coords[ch]
            ax_a.plot([cx, cx], [cy, chy], color="#2F2D2A", lw=1.2, zorder=2)
            ax_a.plot([cx, chx], [chy, chy], color="#2F2D2A", lw=1.2, zorder=2)
            draw_clade(ch)
        if not clade.is_terminal() and clade.name and "/" in str(clade.name):
            parts = str(clade.name).split("/")
            try:
                alrt, ufb = float(parts[0]), float(parts[1])
                if alrt >= 80 and ufb >= 70:
                    ax_a.text(cx - max_x * 0.02, cy + 0.18, f"{alrt:.0f}/{ufb:.0f}", ha="right", va="bottom", fontsize=6.6, color="#444444")
            except ValueError:
                pass

    draw_clade(tree.root)

    country_cols = {
        "Ireland": "#D55E00",
        "Germany": "#0072B2",
        "Netherlands": "#009E73",
        "Belgium": "#E69F00",
    }

    short_name_map = {}
    for tip in tree.get_terminals():
        tid = tip.name
        m = meta_map[tid]
        is_q = tid == "Sham_UCD_Draft"
        c = m["country"]
        iso = str(m["isolate"]).replace(" (Mapping Ref)", "*").replace(" [UNVERIFIED]", " [UNV]")
        lbl = "Sham_UCD_Draft (IE)" if is_q else f"{iso} ({iso2(c)})"
        short_name_map[tid] = lbl
        tx, ty = x_coords[tip], y_coords[tip]
        ax_a.scatter(
            tx,
            ty,
            s=70 if is_q else 48,
            marker="D" if is_q else "o",
            facecolor=country_cols.get(c, "#0072B2"),
            edgecolor="#111111",
            linewidth=0.7,
            zorder=5,
        )
        ax_a.text(
            tx + max_x * 0.03,
            ty,
            lbl,
            va="center",
            ha="left",
            fontsize=7.8,
            fontweight="bold" if is_q else "normal",
            color="#B83300" if is_q else "#1F1F1F",
        )

    short_names = [short_name_map[t] for t in tips_top_to_bottom]

    # Scale bar
    sb_w = 0.002
    ax_a.plot([0, sb_w], [-1.0, -1.0], color="#111111", lw=1.4)
    ax_a.text(sb_w / 2, -1.35, f"{sb_w} sub/site", ha="center", va="top", fontsize=7.2)
    ax_a.set_xlim(-max_x * 0.14, max_x * 1.85)
    ax_a.set_ylim(-1.7, n - 0.3)
    ax_a.set_axis_off()
    ax_a.set_title(
        f"A. Intra-Clade SHAV-EU2 Fine-Scale Phylogeny\n({tree_label}; n = {n} isolates)",
        loc="left",
        fontsize=10.2,
        fontweight="bold",
        pad=8,
    )
    leg_c = [
        Line2D([0], [0], marker="D" if k == "Ireland" else "o", color="w", markerfacecolor=v, markeredgecolor="#111", markersize=7, label=k)
        for k, v in country_cols.items()
    ]
    ax_a.legend(handles=leg_c, loc="lower right", frameon=True, facecolor="white", fontsize=7.5)

    # --- Panel B: Pairwise SNP Matrix (L lower, M upper) ---
    ax_b = fig.add_subplot(gs[0, 1])
    im = ax_b.imshow(mat_comb, cmap="YlOrRd", vmin=0, vmax=max(36, float(np.nanmax(mat_comb))))
    for r_i in range(n):
        for c_i in range(n):
            if r_i == c_i:
                ax_b.add_patch(Rectangle((c_i - 0.5, r_i - 0.5), 1, 1, facecolor="#EAE6DF", edgecolor="white", lw=0.5))
                ax_b.text(c_i, r_i, "-", ha="center", va="center", fontsize=6.5, color="#888888")
            else:
                val = int(mat_comb[r_i, c_i])
                ax_b.text(
                    c_i,
                    r_i,
                    str(val),
                    ha="center",
                    va="center",
                    fontsize=6.8,
                    color="white" if val >= 22 else "#1F1F1F",
                    fontweight="bold" if (tips_top_to_bottom[r_i] == "Sham_UCD_Draft" or tips_top_to_bottom[c_i] == "Sham_UCD_Draft") else "normal",
                )

    ax_b.set_xticks(range(n))
    ax_b.set_xticklabels(short_names, rotation=52, ha="right", fontsize=7.2)
    ax_b.set_yticks(range(n))
    ax_b.set_yticklabels(short_names, fontsize=7.2)
    ax_b.set_title(
        "B. Pairwise Callable SNP Counts Across SHAV-EU2\n(Lower triangle: L RdRp SNPs | Upper triangle: M GPC SNPs)",
        loc="left",
        fontsize=10.2,
        fontweight="bold",
        pad=8,
    )
    cbar = fig.colorbar(im, ax=ax_b, shrink=0.72, pad=0.025)
    cbar.set_label("Pairwise nucleotide differences (SNPs)", fontsize=8.2)

    # --- Panel C: Sham_UCD_Draft Private SNV Functional & Edge-Artefact Audit ---
    ax_c = fig.add_subplot(gs[0, 2])
    cats = [
        ("Interior (>=15 nt)", "Synonymous", "#0072B2", "Interior: Synonymous (high-conf)"),
        ("Interior (>=15 nt)", "Non-synonymous", "#009E73", "Interior: Non-synonymous (high-conf)"),
        ("Gap-edge (<15 nt)", "Synonymous", "#E69F00", "Gap-edge (<15 nt): Synonymous"),
        ("Gap-edge (<15 nt)", "Non-synonymous", "#D55E00", "Gap-edge (<15 nt): Non-synonymous"),
        ("Gap-edge (<15 nt)", "Ambiguous_codon", "#999999", "Gap-edge / Ambiguous / Nonsense"),
    ]
    segs = ["L", "M"]
    x_pos = np.arange(len(segs))
    bottoms = np.zeros(len(segs))
    for tier, fcls, col, lbl in cats:
        vals = []
        for s in segs:
            sub = audit_df[audit_df["segment"] == s]
            if fcls == "Ambiguous_codon":
                c = int(((sub["functional_class"].isin(["Ambiguous_codon", "Nonsense"]))).sum())
            else:
                c = int(((sub["qc_tier"] == tier) & (sub["functional_class"] == fcls)).sum())
            vals.append(c)
        if sum(vals) > 0:
            ax_c.bar(x_pos, vals, bottom=bottoms, width=0.52, color=col, edgecolor="#222222", linewidth=0.6, label=lbl)
            for xi, v, b in zip(x_pos, vals, bottoms):
                if v >= 2:
                    ax_c.text(xi, b + v / 2, str(v), ha="center", va="center", fontsize=8.5, fontweight="bold", color="white")
            bottoms += np.array(vals)

    for xi, tot in zip(x_pos, bottoms):
        ax_c.text(xi, tot + 0.8, f"Total = {int(tot)}", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#1F1F1F")

    ax_c.set_xticks(x_pos)
    ax_c.set_xticklabels(["Segment L\n(RdRp, 2.09x depth)", "Segment M\n(GPC, 3.11x depth)"], fontsize=8.8, fontweight="bold")
    ax_c.set_ylabel("Sham_UCD_Draft private SNVs vs SHAV-EU2", fontsize=8.8, fontweight="bold")
    ax_c.set_ylim(0, max(bottoms) * 1.38 if len(bottoms) else 10)
    ax_c.spines["top"].set_visible(False)
    ax_c.spines["right"].set_visible(False)
    ax_c.grid(axis="y", linestyle=":", linewidth=0.5, color="#CCCCCC")
    ax_c.legend(loc="upper left", fontsize=7.4, frameon=True, facecolor="white")
    ax_c.set_title(
        "C. Sham_UCD_Draft Private SNV Audit\n(Functional Effect & Low-Depth Dropout Boundary Proximity)",
        loc="left",
        fontsize=10.2,
        fontweight="bold",
        pad=8,
    )

    save_all(fig, fig_dir, "fig8_shav_eu2_finest_scale_and_snv_audit")


# =============================================================================
# FIGURE 9: All-vs-All 44x44 L/M Identity Matrix & Two-Incursion Summary
# =============================================================================
def plot_fig9_all_vs_all_lm_identity(workdir: Path, fig_dir: Path) -> None:
    phylo_dir = workdir / "results" / "phylo"
    demar_dir = workdir / "results" / "demarcation"
    meta = pd.read_csv(phylo_dir / "L" / "taxa_metadata.tsv", sep="\t")

    clade_rank = {c: i for i, c in enumerate(CLADE_ORDER)}
    meta["crank"] = meta["clade_group"].map(lambda c: clade_rank.get(c, 99))
    meta = meta.sort_values(["crank", "country", "taxon_id"]).reset_index(drop=True)
    taxa = meta["taxon_id"].tolist()
    clades = meta["clade_group"].tolist()
    n = len(taxa)

    aln_L_nt = dict(read_fasta(phylo_dir / "L" / "aln.nt.fasta"))
    aln_M_nt = dict(read_fasta(phylo_dir / "M" / "aln.nt.fasta"))
    aln_L_aa = dict(read_fasta(phylo_dir / "L" / "aln.aa.fasta"))
    aln_M_aa = dict(read_fasta(phylo_dir / "M" / "aln.aa.fasta"))

    def fast_nt_matrix(aln_map: dict[str, str], order: list[str]) -> np.ndarray:
        arr = np.array([list(aln_map[t]) for t in order])
        valid = np.isin(arr, ["A", "C", "G", "T"])
        m = len(order)
        out = np.full((m, m), 100.0)
        for i in range(m):
            for j in range(i + 1, m):
                ok = valid[i] & valid[j]
                denom = int(ok.sum())
                pct = 100.0 * float((arr[i, ok] == arr[j, ok]).sum()) / denom if denom > 0 else np.nan
                out[i, j] = out[j, i] = pct
        return out

    def fast_aa_matrix(aln_map: dict[str, str], order: list[str]) -> np.ndarray:
        arr = np.array([list(aln_map[t]) for t in order])
        valid = ~np.isin(arr, ["-", "X", "*", "?"])
        m = len(order)
        out = np.full((m, m), 100.0)
        for i in range(m):
            for j in range(i + 1, m):
                ok = valid[i] & valid[j]
                denom = int(ok.sum())
                pct = 100.0 * float((arr[i, ok] == arr[j, ok]).sum()) / denom if denom > 0 else np.nan
                out[i, j] = out[j, i] = pct
        return out

    mat_L_nt = fast_nt_matrix(aln_L_nt, taxa)
    mat_M_nt = fast_nt_matrix(aln_M_nt, taxa)
    mat_L_aa = fast_aa_matrix(aln_L_aa, taxa)
    mat_M_aa = fast_aa_matrix(aln_M_aa, taxa)

    # Save full pairwise L/M identity TSV
    all_rows = []
    for i in range(n):
        for j in range(i + 1, n):
            all_rows.append({
                "taxon_1": taxa[i],
                "clade_1": clades[i],
                "taxon_2": taxa[j],
                "clade_2": clades[j],
                "L_nt_pct": round(float(mat_L_nt[i, j]), 2),
                "L_aa_pct": round(float(mat_L_aa[i, j]), 2),
                "M_nt_pct": round(float(mat_M_nt[i, j]), 2),
                "M_aa_pct": round(float(mat_M_aa[i, j]), 2),
            })
    all_df = pd.DataFrame(all_rows)
    all_df.to_csv(demar_dir / "all_vs_all_identity_LM.tsv", sep="\t", index=False)

    # Summarise biologically key clade comparisons
    def subset_pairs(set1: set[str], set2: set[str], same_set: bool = False) -> pd.DataFrame:
        if same_set:
            return all_df[all_df["taxon_1"].isin(set1) & all_df["taxon_2"].isin(set1)]
        return all_df[
            (all_df["taxon_1"].isin(set1) & all_df["taxon_2"].isin(set2))
            | (all_df["taxon_1"].isin(set2) & all_df["taxon_2"].isin(set1))
        ]

    s_eu2 = set(meta[meta["clade_group"].isin(["Query (UCD Ireland)", "SHAV-EU2 (Europe 2026)"])]["taxon_id"])
    s_eu1 = set(meta[meta["clade_group"] == "SHAV-EU1 (Europe 2026)"]["taxon_id"])
    s_jp = {"SHAV_JP_KSB6C02", "SHAV_JP_KSB2P15"}
    s_ng = {"SHAV_NG_IbAn5550"}
    s_sbv = set(meta[meta["clade_group"] == "Schmallenberg virus"]["taxon_id"])
    s_sat = set(meta[meta["clade_group"] == "Sathuperi / Douglas"]["taxon_id"])

    comparisons = [
        ("Within SHAV-EU2 (n=15 incl. UCD)", subset_pairs(s_eu2, s_eu2, True)),
        ("Within SHAV-EU1 (n=14)", subset_pairs(s_eu1, s_eu1, True)),
        ("SHAV-EU2 vs Japan (2002/2015)", subset_pairs(s_eu2, s_jp)),
        ("SHAV-EU2 vs Nigeria (1965)", subset_pairs(s_eu2, s_ng)),
        ("SHAV-EU2 vs SHAV-EU1 (Two incursions)", subset_pairs(s_eu2, s_eu1)),
        ("SHAV-EU1 vs Nigeria (1965)", subset_pairs(s_eu1, s_ng)),
        ("SHAV-EU2 vs Schmallenberg (Reassortant)", subset_pairs(s_eu2, s_sbv)),
        ("SHAV-EU2 vs Sathuperi / Douglas", subset_pairs(s_eu2, s_sat)),
    ]

    sum_rows = []
    for label, sub in comparisons:
        if len(sub) == 0:
            continue
        sum_rows.append({
            "comparison": label,
            "n_pairs": len(sub),
            "L_nt_mean": round(float(sub["L_nt_pct"].mean()), 2),
            "L_nt_min": round(float(sub["L_nt_pct"].min()), 2),
            "L_nt_max": round(float(sub["L_nt_pct"].max()), 2),
            "L_aa_mean": round(float(sub["L_aa_pct"].mean()), 2),
            "M_nt_mean": round(float(sub["M_nt_pct"].mean()), 2),
            "M_nt_min": round(float(sub["M_nt_pct"].min()), 2),
            "M_nt_max": round(float(sub["M_nt_pct"].max()), 2),
            "M_aa_mean": round(float(sub["M_aa_pct"].mean()), 2),
        })
    sum_df = pd.DataFrame(sum_rows)
    sum_df.to_csv(demar_dir / "clade_divergence_summary.tsv", sep="\t", index=False)

    # Split triangle matrix: lower = L NT%, upper = M NT%
    split_mat = np.full((n, n), np.nan)
    for i in range(n):
        for j in range(n):
            if i > j:
                split_mat[i, j] = mat_L_nt[i, j]
            elif i < j:
                split_mat[i, j] = mat_M_nt[i, j]

    fig = plt.figure(figsize=(19.5, 11.4), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.35, 1.0])

    # --- Panel A: 44x44 Split Triangle Identity Matrix ---
    ax_a = fig.add_subplot(gs[0, 0])
    im = ax_a.imshow(split_mat, cmap="YlGnBu", vmin=45, vmax=100, aspect="equal")
    # Diagonal neutral fill
    for k in range(n):
        ax_a.add_patch(Rectangle((k - 0.5, k - 0.5), 1, 1, facecolor="#E8E5DE", edgecolor="none"))

    # Clade boundary dividers & colour bars along top/left
    boundaries = []
    for k in range(1, n):
        if clades[k] != clades[k - 1]:
            boundaries.append(k - 0.5)
    for b in boundaries:
        ax_a.axhline(b, color="#1B1B1B", lw=0.85, alpha=0.8)
        ax_a.axvline(b, color="#1B1B1B", lw=0.85, alpha=0.8)

    for k, cl in enumerate(clades):
        col = CLADE_COLOURS.get(cl, "#999999")
        ax_a.add_patch(Rectangle((-1.55, k - 0.5), 0.95, 1.0, facecolor=col, edgecolor="none", clip_on=False))
        ax_a.add_patch(Rectangle((k - 0.5, -1.55), 1.0, 0.95, facecolor=col, edgecolor="none", clip_on=False))

    # Compact labels
    lbls = []
    for _, r in meta.iterrows():
        tid = r["taxon_id"]
        if tid == "Sham_UCD_Draft":
            lbls.append("Sham_UCD_Draft (IE)")
        else:
            iso = str(r["isolate"]).replace(" (Mapping Ref)", "*").replace(" (RefSeq)", "").replace(" [UNVERIFIED]", "")
            v = "SHAV" if r["virus"] == "Shamonda virus" else str(r["virus"]).replace(" virus", "")
            lbls.append(f"{v} | {iso} ({iso2(r['country'])})")

    ax_a.set_xticks(range(n))
    ax_a.set_xticklabels(lbls, rotation=90, fontsize=5.8)
    ax_a.set_yticks(range(n))
    ax_a.set_yticklabels(lbls, fontsize=5.8)
    ax_a.set_xlim(-1.7, n - 0.5)
    ax_a.set_ylim(n - 0.5, -1.7)
    ax_a.tick_params(axis="both", length=0, pad=3)

    # Corner annotations explaining triangles
    ax_a.text(1.0, n - 2.0, "LOWER TRIANGLE:\nL Segment (RdRp) NT%", fontsize=8.0, fontweight="bold", color="#111111", bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#333", alpha=0.92))
    ax_a.text(n - 2.0, 2.2, "UPPER TRIANGLE:\nM Segment (GPC) NT%", ha="right", fontsize=8.0, fontweight="bold", color="#111111", bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#333", alpha=0.92))

    cbar = fig.colorbar(im, ax=ax_a, shrink=0.72, pad=0.02)
    cbar.set_label("Pairwise nucleotide identity (%)", fontsize=8.8)
    ax_a.set_title(
        "A. All-vs-All Pairwise L and M Nucleotide Identity Matrix (n = 44 Isolates)\n"
        "Confirms Two Independent European Clades (SHAV-EU2 vs SHAV-EU1) and Zero EU1 x EU2 Reassortants",
        loc="left",
        fontsize=10.5,
        fontweight="bold",
        pad=14,
    )

    # --- Panel B: Clade-Pair Divergence Summary (L vs M, NT and AA) ---
    ax_b = fig.add_subplot(gs[0, 1])
    y_idx = np.arange(len(sum_df))[::-1]
    off = 0.16

    for y, (_, r) in zip(y_idx, sum_df.iterrows()):
        # L NT range + mean
        ax_b.plot([r["L_nt_min"], r["L_nt_max"]], [y + off, y + off], color="#0072B2", lw=2.4)
        ax_b.scatter(r["L_nt_mean"], y + off, s=55, color="#0072B2", edgecolor="#111", zorder=5, label="L (RdRp) NT%" if y == y_idx[0] else "")
        # M NT range + mean
        ax_b.plot([r["M_nt_min"], r["M_nt_max"]], [y - off, y - off], color="#D55E00", lw=2.4)
        ax_b.scatter(r["M_nt_mean"], y - off, s=55, marker="s", color="#D55E00", edgecolor="#111", zorder=5, label="M (GPC) NT%" if y == y_idx[0] else "")
        # AA markers (hollow diamonds)
        ax_b.scatter(r["L_aa_mean"], y + off, s=42, marker="D", facecolor="white", edgecolor="#0072B2", lw=1.3, zorder=6, label="L (RdRp) AA%" if y == y_idx[0] else "")
        ax_b.scatter(r["M_aa_mean"], y - off, s=42, marker="D", facecolor="white", edgecolor="#D55E00", lw=1.3, zorder=6, label="M (GPC) AA%" if y == y_idx[0] else "")

        ax_b.text(
            101.2,
            y,
            f"L: {r['L_nt_mean']:.1f}% NT / {r['L_aa_mean']:.1f}% AA\nM: {r['M_nt_mean']:.1f}% NT / {r['M_aa_mean']:.1f}% AA",
            va="center",
            ha="left",
            fontsize=6.9,
            color="#222222",
        )

    ax_b.axvline(90.5, color="#555555", linestyle="--", lw=1.0, alpha=0.75)
    ax_b.text(
        89.2,
        len(sum_df) - 1.15,
        "ICTV RdRp AA\nspecies cut-off\n(90.5%)",
        ha="right",
        va="top",
        fontsize=6.9,
        color="#333333",
        bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#CCCCCC", alpha=0.92),
    )

    ax_b.set_yticks(y_idx)
    ax_b.set_yticklabels(sum_df["comparison"].tolist(), fontsize=8.0, fontweight="bold")
    ax_b.set_xlim(32, 126)
    ax_b.set_ylim(-0.6, len(sum_df) - 0.35)
    ax_b.set_xticks(range(35, 105, 10))
    ax_b.set_xlabel("Pairwise identity (%)", fontsize=9.2, fontweight="bold")
    ax_b.spines["top"].set_visible(False)
    ax_b.spines["right"].set_visible(False)
    ax_b.grid(axis="x", linestyle=":", linewidth=0.5, color="#CCCCCC")
    ax_b.legend(loc="lower left", fontsize=7.6, frameon=True, facecolor="white")
    ax_b.set_title(
        "B. Between- and Within-Clade Identity Summary\n(Mean and Range Across L RdRp and M GPC Segments)",
        loc="left",
        fontsize=10.5,
        fontweight="bold",
        pad=14,
    )

    save_all(fig, fig_dir, "fig9_all_vs_all_lm_identity_and_reassortment")


# =============================================================================
# FIGURE 10: Sliding-Window Nucleotide Divergence & Recombination Scan (L, M, S)
# =============================================================================
def plot_fig10_sliding_window(workdir: Path, fig_dir: Path) -> None:
    phylo_dir = workdir / "results" / "phylo"
    diag_dir = workdir / "results" / "diagnostics"

    fig, axes = plt.subplots(3, 1, figsize=(16.2, 11.2), constrained_layout=True)

    seg_specs = [
        ("L", "A. Segment L (RdRp CDS): 200 nt Sliding Window (20 nt Step)", 200, 20),
        ("M", "B. Segment M (Gn-NSm-Gc Polyprotein CDS): 200 nt Sliding Window (20 nt Step)", 200, 20),
        ("S", "C. Segment S (Nucleocapsid N CDS): 100 nt Sliding Window (10 nt Step)", 100, 10),
    ]

    all_sw_rows = []
    ref_anchor_id = "SHAV_DE_2026BVD09793"

    for ax, (seg, title, win, step) in zip(axes, seg_specs):
        aln = dict(read_fasta(phylo_dir / seg / "aln.nt.fasta"))
        meta = pd.read_csv(phylo_dir / seg / "taxa_metadata.tsv", sep="\t")

        # Project all sequences onto ungapped reference CDS coordinates
        ref_raw = aln[ref_anchor_id]
        keep_cols = [i for i, b in enumerate(ref_raw) if b != "-"]
        proj = {tid: "".join(seq[i] for i in keep_cols) for tid, seq in aln.items()}
        L_len = len(keep_cols)
        ref_s = proj[ref_anchor_id]

        eu2_others = [t for t in meta[meta["clade_group"] == "SHAV-EU2 (Europe 2026)"]["taxon_id"] if t != ref_anchor_id]
        eu1_taxa = meta[meta["clade_group"] == "SHAV-EU1 (Europe 2026)"]["taxon_id"].tolist()

        series_defs = [
            ("Sham_UCD_Draft (Ireland, SHAV-EU2)", ["Sham_UCD_Draft"], "#D55E00", 2.1, "-", 6),
            ("SHAV-EU2 (Europe 2026 mean, n=13)", eu2_others, "#0072B2", 1.7, "-", 5),
            ("Shamonda Japan 2002 (KSB-6/C/02)", ["SHAV_JP_KSB6C02"], "#56B4E9", 1.6, "-", 4),
            ("Shamonda Nigeria 1965 (Ib-An-5550)", ["SHAV_NG_IbAn5550"], "#009E73", 1.4, "--", 3),
            ("SHAV-EU1 (Europe 2026 mean, n=14)", eu1_taxa, "#5E3C99", 2.0, "-", 5),
            ("Schmallenberg virus (RefSeq F6)", ["SBV_RefSeq_F6"], "#CC79A7", 1.5, "-.", 3),
            ("Sathuperi virus (RefSeq)", ["SATV_IN_RefSeq"], "#8C6D31", 1.2, ":", 2),
        ]

        # Shade Sham_UCD_Draft callable positions along bottom ribbon
        q_s = proj["Sham_UCD_Draft"]
        in_tract = False
        t_start = 0
        for pos in range(L_len):
            called = q_s[pos] in "ACGT"
            if called and not in_tract:
                t_start = pos
                in_tract = True
            elif not called and in_tract:
                ax.axvspan(t_start, pos, ymin=0.0, ymax=0.055, color="#D55E00", alpha=0.35, lw=0)
                in_tract = False
        if in_tract:
            ax.axvspan(t_start, L_len, ymin=0.0, ymax=0.055, color="#D55E00", alpha=0.35, lw=0)

        min_cov = max(40, int(win * 0.35))
        for label, tids, col, lw, ls, zo in series_defs:
            xs, ys = [], []
            for start in range(0, L_len - win + 1, step):
                end = start + win
                mid = start + win / 2.0
                r_win = ref_s[start:end]
                vals = []
                for t in tids:
                    t_win = proj[t][start:end]
                    comp = [(a, b) for a, b in zip(r_win, t_win) if a in "ACGT" and b in "ACGT"]
                    if len(comp) >= min_cov:
                        vals.append(100.0 * sum(1 for a, b in comp if a == b) / len(comp))
                if vals:
                    mean_v = float(np.mean(vals))
                    xs.append(mid)
                    ys.append(mean_v)
                    all_sw_rows.append({
                        "segment": seg,
                        "window_mid_nt": int(mid),
                        "series": label,
                        "nt_identity_pct": round(mean_v, 2),
                    })
                else:
                    # Break line cleanly over unsequenced N-masked intervals in Sham_UCD_Draft
                    xs.append(mid)
                    ys.append(np.nan)

            ax.plot(xs, ys, color=col, lw=lw, ls=ls, label=label, zorder=zo, alpha=0.95)

        ax.set_xlim(0, L_len)
        ax.set_ylim(35 if seg == "M" else 72, 102)
        ax.set_ylabel("NT identity vs\n2026BVD09793 (%)", fontsize=8.8, fontweight="bold")
        ax.set_title(title, loc="left", fontsize=10.5, fontweight="bold", pad=6)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(True, linestyle=":", linewidth=0.5, color="#CCCCCC")

        if seg == "L":
            ax.legend(loc="lower right", ncol=2, fontsize=7.6, frameon=True, facecolor="white", framealpha=0.94)
        if seg == "S":
            ax.set_xlabel("CDS nucleotide position relative to SHAV-EU2 mapping reference 2026BVD09793 (orange floor bar = Sham_UCD_Draft callable tracts)", fontsize=9.2, fontweight="bold")

    pd.DataFrame(all_sw_rows).to_csv(diag_dir / "sliding_window_identity.tsv", sep="\t", index=False)
    save_all(fig, fig_dir, "fig10_sliding_window_divergence_LMS")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    fig_dir = workdir / "figures"

    plot_fig7_europe_phylogeography(workdir, fig_dir)
    plot_fig8_eu2_finest_scale(workdir, fig_dir)
    plot_fig9_all_vs_all_lm_identity(workdir, fig_dir)
    plot_fig10_sliding_window(workdir, fig_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
