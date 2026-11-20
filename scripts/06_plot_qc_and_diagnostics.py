#!/usr/bin/env python3
"""Step 6: Publication companion figures adapted from ahfitzpa/conifer_pest_virome:
  - Figure 5 (`fig5_genome_coverage_and_identity.{pdf,svg,png}`):
      Panel A: To-scale tripartite genome organisation & callable-tract coverage map
               (Zowalaty et al. Fig. 3 style from build_genome_map.py)
      Panel B: Pairwise nucleotide & amino-acid percent identity heatmap across
               L, M, and S segments (ICTV demarcation companion)
  - Figure 6 (`fig6_diagnostic_polymorphisms.{pdf,svg,png}`):
      Diagnostic SNP and amino-acid substitution matrix across 2026 European Shamonda,
      historical Shamonda, and Schmallenberg isolates (Zhao et al. Fig. 4 style from
      plot_diagnostic_matrix.py).
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import FancyBboxPatch, Patch, Rectangle


NT_COLOURS = {
    "A": "#009E73",
    "C": "#0072B2",
    "G": "#E69F00",
    "T": "#D55E00",
    "N": "#E7E3DA",
    "-": "#E7E3DA",
}

AA_CLASS_COLOURS = {
    "hydrophobic": "#E69F00",
    "positive": "#0072B2",
    "negative": "#D55E00",
    "polar": "#009E73",
    "special": "#CC79A7",
    "gap": "#E7E3DA",
}
AA_CLASS = {}
for _c in "AVILMFWYC":
    AA_CLASS[_c] = "hydrophobic"
for _c in "KRH":
    AA_CLASS[_c] = "positive"
for _c in "DE":
    AA_CLASS[_c] = "negative"
for _c in "STNQ":
    AA_CLASS[_c] = "polar"
for _c in "GP":
    AA_CLASS[_c] = "special"


def save_all(fig, fig_dir: Path, stem: str) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        out = fig_dir / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight", dpi=300 if ext == "png" else None, facecolor="white")
    plt.close(fig)
    print(f"Saved {stem} (.pdf, .svg, .png)", file=sys.stderr)


def plot_fig5_genome_and_identity(workdir: Path, fig_dir: Path) -> None:
    qc_df = pd.read_csv(workdir / "results" / "qc" / "draft_segment_qc.tsv", sep="\t")
    tracts_df = pd.read_csv(workdir / "results" / "qc" / "callable_tracts.tsv", sep="\t")
    vars_df = pd.read_csv(workdir / "results" / "qc" / "anchor_variants.tsv", sep="\t")
    pw_df = pd.read_csv(workdir / "results" / "demarcation" / "pairwise_identity_all_segments.tsv", sep="\t")

    fig = plt.figure(figsize=(16.5, 8.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0])

    # ---------------- Panel A: Tripartite Genome & Callable Coverage Map ----------------
    ax_a = fig.add_subplot(gs[0, 0])
    max_len = float(qc_df["anchor_length_nt"].max())

    # Canonical Orthobunyavirus functional regions (nt coordinates on L, M, S)
    domains = {
        "L": [
            (16, 600, "Endonuclease", "#4A3AA7"),
            (2850, 3850, "RdRp Core (Motifs A-F)", "#1D5FA7"),
        ],
        "M": [
            (22, 920, "Gn Ectodomain", "#D9822B"),
            (995, 1520, "NSm", "#8E6C8A"),
            (1521, 4240, "Gc Glycoprotein", "#E69F00"),
        ],
        "S": [
            (25, 726, "Nucleocapsid (N)", "#009E73"),
            (50, 326, "NSs (+1 ORF)", "#CC79A7"),
        ],
    }

    seg_order = ["L", "M", "S"]
    for idx, seg in enumerate(seg_order):
        y = 2 - idx
        row = qc_df[qc_df["segment"] == seg].iloc[0]
        L = float(row["anchor_length_nt"])
        s_cds = float(row["cds_start_1based"])
        e_cds = float(row["cds_end_1based"])

        # Full segment backbone
        ax_a.add_patch(Rectangle((0, y - 0.30), L, 0.24, facecolor="#EAE6DF", edgecolor="#B8B2A6", lw=0.8))
        # Primary CDS bar
        ax_a.add_patch(Rectangle((s_cds, y - 0.28), e_cds - s_cds, 0.20, facecolor="#D6E4F0", edgecolor="#5B7C99", lw=0.8))

        # Functional domain annotations above backbone
        for ds, de, dname, dcol in domains.get(seg, []):
            y_off = y + 0.04 if "NSs" not in dname else y + 0.20
            h_box = 0.13
            ax_a.add_patch(Rectangle((ds, y_off), min(de, L) - ds, h_box, facecolor=dcol, alpha=0.88, edgecolor="white", lw=0.5))
            ax_a.text((ds + min(de, L)) / 2, y_off + h_box / 2, dname, ha="center", va="center",
                      fontsize=7.2, color="white", fontweight="bold")

        # UCD Draft callable vs N-masked track right below reference CDS
        seg_tracts = tracts_df[tracts_df["segment"] == seg]
        for _, tr in seg_tracts.iterrows():
            ts = float(tr["start_1based"]) - 1
            tw = float(tr["length_nt"])
            col = "#0072B2" if tr["tract_type"] == "CALLED" else "#E2DDD5"
            ax_a.add_patch(Rectangle((ts, y - 0.54), tw, 0.18, facecolor=col, edgecolor="none"))
        ax_a.add_patch(Rectangle((0, y - 0.54), L, 0.18, facecolor="none", edgecolor="#7D786F", lw=0.6))

        # Tick marks for SNPs vs OZ541464-66
        seg_snps = vars_df[(vars_df["segment"] == seg) & (vars_df["variant_type"] == "SNP")]
        for _, vr in seg_snps.iterrows():
            vp = float(vr["anchor_pos_1based"])
            ax_a.plot([vp, vp], [y - 0.56, y - 0.34], color="#D55E00", lw=1.1, alpha=0.9)

        # Left label with coverage + depth + QC badge
        badge_col = "#007A53" if row["qc_status"] == "PASS_PRIMARY_PHYLO" else "#C0392B"
        badge_txt = "PASS" if row["qc_status"] == "PASS_PRIMARY_PHYLO" else "LOW-COV (1 read)"
        ax_a.text(-140, y - 0.16, f"Segment {seg} ({int(L):,} nt)", ha="right", va="center", fontsize=9.5, fontweight="bold", color="#1F1F1F")
        ax_a.text(-140, y - 0.36, f"{row['anchor_accession']} | {row['called_pct']:.1f}% cov | {row['mean_depth']:.2f}x depth",
                  ha="right", va="center", fontsize=7.8, color="#4A4A4A")
        ax_a.text(-140, y - 0.53, f"SNPs vs ref: {int(row['snps_vs_anchor'])}  [{badge_txt}]",
                  ha="right", va="center", fontsize=7.8, fontweight="bold", color=badge_col)

    ax_a.set_xlim(-2250, max_len * 1.04)
    ax_a.set_ylim(-0.85, 2.55)
    ax_a.set_yticks([])
    ax_a.set_xlabel("Segment Position (nt, positive-sense cRNA)", fontsize=9.5, fontweight="bold")
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_visible(False)
    ax_a.set_title(
        "A. Tripartite Genome Architecture & Sham_UCD_Draft Callable Tracts",
        loc="left", fontsize=11.5, fontweight="bold",
    )

    legend_items = [
        Patch(facecolor="#D6E4F0", edgecolor="#5B7C99", label="Reference Primary CDS (OZ541464-66)"),
        Patch(facecolor="#0072B2", label="UCD Draft Callable Sequence (ACGT)"),
        Patch(facecolor="#E2DDD5", edgecolor="#7D786F", label="N-Masked Dropout (0x Depth)"),
        Patch(facecolor="#D55E00", label="SNP vs Mapping Ref (2026BVD09793)"),
    ]
    ax_a.legend(handles=legend_items, loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.8)

    # ---------------- Panel B: Pairwise NT & AA % Identity Heatmap ----------------
    ax_b = fig.add_subplot(gs[0, 1])
    # Order references by L-segment NT identity descending
    l_order = (
        pw_df[pw_df["segment"] == "L"]
        .sort_values("nt_identity_pct", ascending=False)["reference_id"]
        .tolist()
    )
    cols = [("L", "nt_identity_pct", "L (NT)"), ("L", "aa_identity_pct", "L (AA)"),
            ("M", "nt_identity_pct", "M (NT)"), ("M", "aa_identity_pct", "M (AA)"),
            ("S", "nt_identity_pct", "S* (NT)"), ("S", "aa_identity_pct", "S* (AA)")]

    mat = np.zeros((len(l_order), len(cols)))
    row_labels = []
    for i, ref_id in enumerate(l_order):
        sub = pw_df[pw_df["reference_id"] == ref_id]
        r0 = sub.iloc[0]
        v_short = str(r0["virus"]).replace(" virus", "")
        row_labels.append(f"{v_short} | {ref_id.split('_', 1)[-1]} ({r0['country']}, {r0['year']})")
        for j, (seg, metric, _) in enumerate(cols):
            val = sub[sub["segment"] == seg][metric].values
            mat[i, j] = val[0] if len(val) else np.nan

    im = ax_b.imshow(mat, aspect="auto", cmap="YlGnBu", vmin=45, vmax=100)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if not np.isnan(v):
                ax_b.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=7.0,
                          color="white" if v >= 78 else "#1F1F1F",
                          fontweight="bold" if v >= 98 else "normal")

    ax_b.set_xticks(range(len(cols)))
    ax_b.set_xticklabels([c[2] for c in cols], fontsize=8.5, fontweight="bold")
    ax_b.set_yticks(range(len(row_labels)))
    ax_b.set_yticklabels(row_labels, fontsize=7.8)
    ax_b.set_title(
        "B. Pairwise Identity (%) Over Callable Sites vs Sham_UCD_Draft",
        loc="left", fontsize=11.5, fontweight="bold",
    )
    cbar = fig.colorbar(im, ax=ax_b, shrink=0.72, pad=0.02)
    cbar.set_label("Percent Identity (%)", fontsize=8.5)
    ax_b.text(0, len(row_labels) + 1.1, "*S segment identity computed over the 185-nt / 61-aa single-read callable region only.",
              fontsize=7.3, color="#666666")

    save_all(fig, fig_dir, "fig5_genome_coverage_and_identity")


def plot_fig6_diagnostic_matrix(workdir: Path, fig_dir: Path) -> None:
    """Plot Zhao Fig. 4-style diagnostic polymorphisms within the Shamonda clade (L & M)."""
    diag_dir = workdir / "results" / "diagnostics"
    meta_df = pd.read_csv(workdir / "results" / "phylo" / "L" / "taxa_metadata.tsv", sep="\t")
    meta_map = meta_df.set_index("taxon_id").to_dict("index")

    panels = []
    for seg in ["L", "M"]:
        path = diag_dir / f"diagnostic_sites_{seg}.nt.tsv"
        if not path.exists():
            continue
        df = pd.read_csv(path, sep="\t")
        # Select positions polymorphic within Europe 2026 Shamonda (or top informative Shamonda sites)
        eu_poly = df[df["eu2026_polymorphic"] == 1].copy()
        if len(eu_poly) < 8:
            eu_poly = df.head(35).copy()
        else:
            eu_poly = eu_poly.head(45).copy()
        panels.append((seg, eu_poly))

    if not panels:
        return

    fig, axes = plt.subplots(len(panels), 1, figsize=(15.5, 4.6 * len(panels)), constrained_layout=True)
    if len(panels) == 1:
        axes = [axes]

    fixed_cols = {
        "segment", "moltype", "aln_pos_1based", "ucd_state",
        "eu2026_polymorphic", "ucd_private_vs_eu2026",
    }

    for ax, (seg, df_sub) in zip(axes, panels):
        taxa = [
            c for c in df_sub.columns
            if c not in fixed_cols
            and meta_map.get(c, {}).get("clade_group") in (
                "Query (UCD Ireland)", "Shamonda (Europe 2026)", "Shamonda (Historical)"
            )
        ]
        positions = df_sub["aln_pos_1based"].tolist()
        private_flags = df_sub["ucd_private_vs_eu2026"].tolist()

        ax.set_xlim(-4.6, len(positions) - 0.3)
        ax.set_ylim(-0.7, len(taxa) + 0.9)
        ax.set_axis_off()

        # Column position headers + star for private UCD SNPs
        for j, (pos, priv) in enumerate(zip(positions, private_flags)):
            lbl = f"{pos}*" if priv else str(pos)
            ax.text(j, len(taxa) + 0.05, lbl, rotation=90, ha="center", va="bottom",
                    fontsize=6.8, fontweight="bold" if priv else "normal",
                    color="#B83300" if priv else "#333333")

        for i, tid in enumerate(taxa):
            y = len(taxa) - 1 - i
            m = meta_map.get(tid, {})
            is_q = tid == "Sham_UCD_Draft"
            lbl = (
                "Sham_UCD_Draft (IE, 2026)"
                if is_q
                else f"{str(m.get('isolate','')).replace(' (Mapping Ref)','*').replace(' (RefSeq)','')} ({m.get('country','')}, {m.get('year','')})"
            )
            ax.text(-0.6, y, lbl, ha="right", va="center", fontsize=7.8,
                    fontweight="bold" if is_q else "normal",
                    color="#B83300" if is_q else "#222222")

            for j in range(len(positions)):
                base = str(df_sub.iloc[j][tid]).upper()
                col = NT_COLOURS.get(base, "#E7E3DA")
                ax.add_patch(Rectangle((j - 0.44, y - 0.40), 0.88, 0.80,
                                       facecolor=col, edgecolor="white", lw=0.45))
                ax.text(j, y, base, ha="center", va="center", fontsize=6.8,
                        color="white" if base in "ACGT" else "#666666",
                        fontweight="bold" if is_q else "normal")

        ax.set_title(
            f"Segment {seg}: Polymorphic Nucleotide Sites Across Shamonda Virus Isolates Where Sham_UCD_Draft Is Callable "
            f"(n = {len(positions)} sites shown; * = UCD private allele vs 2026 European refs)",
            loc="left", fontsize=10.5, fontweight="bold",
        )

    handles = [Patch(facecolor=NT_COLOURS[k], label=f"Base {k}") for k in ("A", "C", "G", "T")]
    axes[-1].legend(handles=handles, loc="lower left", bbox_to_anchor=(0.0, -0.12), ncol=4, frameon=False, fontsize=8.5)
    save_all(fig, fig_dir, "fig6_diagnostic_polymorphisms")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()
    workdir = Path(args.workdir).resolve()
    fig_dir = workdir / "figures"

    plot_fig5_genome_and_identity(workdir, fig_dir)
    plot_fig6_diagnostic_matrix(workdir, fig_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
