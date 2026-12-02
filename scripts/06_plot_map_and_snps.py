#!/usr/bin/env python3
"""Step 6: Publication Figure 3 (PNG 300 dpi + vector EPS):
  Panel A: European 2026 Phylogeographic Map highlighting Ireland (Waterford & Kildare; n=3)
           alongside SHAV-EU2 (DE-N/W, NL, BE) and SHAV-EU1 (DE-S, FR, CH, IT) detections.
  Panel B: All-vs-all L+M+S pairwise SNP distance heatmap across Ireland (NF1180, SB3, SB2)
           and all 14 SHAV-EU2 isolates.
  Panel C: Non-synonymous amino acid substitutions distinguishing the Irish isolates from
           the SHAV-EU2 consensus and from each other.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon as MplPolygon


CLADE_COLOURS = {
    "Ireland 2026 (Waterford / Kildare)": "#DE350B",
    "SHAV-EU2 (Europe 2026)": "#0052CC",
    "SHAV-EU1 (Europe 2026)": "#5243AA",
}

ISO2_MAP = {
    "Ireland": "IE",
    "Germany": "DE",
    "Netherlands": "NL",
    "Belgium": "BE",
    "France": "FR",
    "Switzerland": "CH",
    "Italy": "IT",
}


def short_name(tid: str, meta_row: dict) -> str:
    if meta_row.get("status_group") == "Query":
        return f"{tid} (IE)"
    iso = str(meta_row.get("isolate", tid)).replace(" (Mapping Ref)", "*").replace(" [UNVERIFIED]", "")
    cc = ISO2_MAP.get(str(meta_row.get("country", "")), "")
    return f"{iso} ({cc})"


def plot_fig3(workdir: Path) -> None:
    geojson_path = workdir / "data" / "europe_countries_50m.geojson"
    iso_meta = pd.read_csv(workdir / "results" / "phylo" / "isolates_metadata.tsv", sep="\t")
    snp_df = pd.read_csv(workdir / "results" / "diagnostics" / "eu2026_pairwise_snps.tsv", sep="\t")
    aa_df = pd.read_csv(workdir / "results" / "diagnostics" / "irish_aa_substitutions.tsv", sep="\t")
    fig_dir = workdir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    meta_dict = {r["isolate_key"]: r for r in iso_meta.to_dict(orient="records")}

    fig = plt.figure(figsize=(19.5, 11.2), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.18, 1.0], height_ratios=[1.35, 0.85])

    # =========================================================================
    # Panel A: European 2026 Phylogeographic Map (Waterford & Kildare, Ireland)
    # =========================================================================
    ax_map = fig.add_subplot(gs[:, 0])
    ax_map.set_facecolor("#EAF2F8")

    geo = json.loads(geojson_path.read_text(encoding="utf-8"))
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

    ax_map.add_collection(PatchCollection(patches_bg, facecolor="#F3F2EE", edgecolor="#B8B6AE", linewidth=0.55, zorder=1))
    ax_map.add_collection(PatchCollection(patches_hi, facecolor="#FFFFFF", edgecolor="#6E6E6E", linewidth=0.75, zorder=2))

    # North-Western SHAV-EU2 corridor arrow (Germany/NL/BE -> SE Ireland)
    ax_map.annotate(
        "",
        xy=(-6.4, 52.85),
        xytext=(7.1, 51.85),
        arrowprops=dict(
            arrowstyle="->,head_width=0.35,head_length=0.45",
            color="#5A9BC8",
            lw=1.7,
            ls="--",
            connectionstyle="arc3,rad=0.16",
        ),
        zorder=3,
    )
    ax_map.text(
        -0.5, 54.45,
        "SHAV-EU2 North-West Corridor\n(DE-N/W, NL, BE, Ireland; >99.1% NT)",
        fontsize=8.3, fontweight="bold", color="#005587", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#EBF5FB", edgecolor="#0072B2", lw=0.8),
        zorder=4,
    )
    ax_map.text(
        11.2, 43.3,
        "SHAV-EU1 Alpine / Southern Cluster\n(DE-S, FR, CH, IT; ~87.1% NT vs EU2)",
        fontsize=8.3, fontweight="bold", color="#442670", ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="#F4ECF7", edgecolor="#5E3C99", lw=0.8),
        zorder=4,
    )

    # (label, lat, lon, clade, host, n_iso, dx, dy, ha)
    sites = [
        # Ireland (Waterford & Kildare — 3 complete WGS isolates: NF1180, SB2, SB3)
        ("Ireland: Kildare & Waterford\nNF1180, SB2, SB3 (n=3)", 53.16, -6.91, "Ireland 2026 (Waterford / Kildare)", "Cattle", 3, -0.5, 1.35, "right"),
        ("", 52.26, -7.11, "Ireland 2026 (Waterford / Kildare)", "Cattle", 3, 0.0, 0.0, "right"),
        # SHAV-EU2
        ("BE: BE-2608-ID13 (n=1)", 51.05, 3.72, "SHAV-EU2 (Europe 2026)", "Cattle", 1, -1.4, -0.35, "right"),
        ("NL: Overijssel (n=3)", 52.45, 6.45, "SHAV-EU2 (Europe 2026)", "Cattle", 3, -0.9, 1.25, "right"),
        ("NL: Gelderland (n=1)", 52.05, 5.95, "SHAV-EU2 (Europe 2026)", "Cattle", 1, -2.1, 0.4, "right"),
        ("DE: Lower Saxony (n=2)", 52.75, 9.85, "SHAV-EU2 (Europe 2026)", "Cattle", 2, 0.9, 0.95, "left"),
        ("DE: NRW (n=5)", 51.45, 7.55, "SHAV-EU2 (Europe 2026)", "Cattle", 5, 1.5, 0.4, "left"),
        ("DE: Hesse (n=2)", 50.65, 9.15, "SHAV-EU2 (Europe 2026)", "Cattle", 2, 1.35, 0.1, "left"),
        # SHAV-EU1
        ("DE: Baden-Wuerttemberg (n=1)", 48.55, 9.05, "SHAV-EU1 (Europe 2026)", "Cattle", 1, 1.35, -0.15, "left"),
        ("CH: Thurgau (n=2)", 47.57, 9.05, "SHAV-EU1 (Europe 2026)", "Cattle", 2, 1.55, -0.45, "left"),
        ("CH: Luzern (n=2)", 47.05, 8.31, "SHAV-EU1 (Europe 2026)", "Cattle", 2, 1.55, -1.05, "left"),
        ("FR: Haute-Savoie (n=1)", 46.05, 6.42, "SHAV-EU1 (Europe 2026)", "Cattle", 1, 0.95, -1.5, "left"),
        ("FR: Lyon — Human (n=2)", 45.76, 4.84, "SHAV-EU1 (Europe 2026)", "Human", 2, -1.45, 0.7, "right"),
        ("FR: Puy-de-Dome (n=1)", 45.78, 3.08, "SHAV-EU1 (Europe 2026)", "Cattle", 1, -1.55, -0.05, "right"),
        ("FR: Haute-Loire (n=1)", 45.05, 3.88, "SHAV-EU1 (Europe 2026)", "Cattle", 1, -1.55, -0.85, "right"),
        ("FR: IHUMI (n=1)", 43.45, 5.37, "SHAV-EU1 (Europe 2026)", "Cattle", 1, -1.15, -1.1, "right"),
        ("IT: Campania — Buffalo (n=3)", 40.42, 15.01, "SHAV-EU1 (Europe 2026)", "Buffalo", 3, -1.2, -0.9, "right"),
    ]

    host_markers = {"Cattle": "o", "Buffalo": "^", "Human": "*"}
    for lbl, lat, lon, clade, host, n_iso, dx, dy, ha in sites:
        col = CLADE_COLOURS[clade]
        is_ie = clade.startswith("Ireland")
        mk = "D" if is_ie else host_markers[host]
        sz = 220 if host == "Human" else (140 if is_ie else 65 + 26 * n_iso)
        ax_map.scatter(lon, lat, s=sz, c=col, marker=mk, edgecolor="#111111", linewidth=0.9, zorder=6)
        if lbl:
            ax_map.annotate(
                lbl,
                xy=(lon, lat),
                xytext=(lon + dx, lat + dy),
                fontsize=7.6 if not is_ie else 8.4,
                fontweight="bold" if is_ie else "normal",
                color="#8C2D04" if is_ie else "#1F2D3D",
                ha=ha,
                va="center",
                bbox=dict(
                    boxstyle="round,pad=0.22",
                    facecolor="#FFF5EB" if is_ie else "#FFFFFF",
                    edgecolor=col if is_ie else "#CCCCCC",
                    lw=0.9 if is_ie else 0.5,
                ),
                arrowprops=dict(arrowstyle="-", color="#777777", lw=0.65),
                zorder=7,
            )

    # Small direct labels for Kildare & Waterford pins
    ax_map.text(-6.55, 53.16, "Kildare", fontsize=7.2, fontweight="bold", color="#8C2D04", ha="left", va="center", zorder=8)
    ax_map.text(-6.75, 52.20, "Waterford", fontsize=7.2, fontweight="bold", color="#8C2D04", ha="left", va="center", zorder=8)

    ax_map.set_xlim(-11.2, 17.5)
    ax_map.set_ylim(38.8, 56.2)
    ax_map.set_xlabel("Longitude (°E)", fontsize=9)
    ax_map.set_ylabel("Latitude (°N)", fontsize=9)
    ax_map.set_title("A", fontsize=14, fontweight="bold", loc="left", color="#172B4D")

    legend_handles = [
        Line2D([0], [0], marker="D", color="w", markerfacecolor="#DE350B", markeredgecolor="#111111", markersize=8.5, label="Ireland 2026 (Waterford & Kildare, n=3)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#0052CC", markeredgecolor="#111111", markersize=8, label="SHAV-EU2 — Cattle (n=14)"),
        Line2D([0], [0], marker="o", color="w", markerfacecolor="#5243AA", markeredgecolor="#111111", markersize=8, label="SHAV-EU1 — Cattle (n=9)"),
        Line2D([0], [0], marker="^", color="w", markerfacecolor="#5243AA", markeredgecolor="#111111", markersize=8.5, label="SHAV-EU1 — Water buffalo (n=3)"),
        Line2D([0], [0], marker="*", color="w", markerfacecolor="#5243AA", markeredgecolor="#111111", markersize=11, label="SHAV-EU1 — Human encephalitis (n=2)"),
    ]
    fig.legend(
        handles=legend_handles,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.045),
        ncol=5,
        fontsize=8.6,
        frameon=True,
        facecolor="#F8FAFC",
        edgecolor="#CBD5E1",
        borderpad=0.7,
        columnspacing=1.4,
    )

    # =========================================================================
    # Panel B: Pairwise L+M+S SNP Distance Matrix (Ireland + all 14 SHAV-EU2)
    # =========================================================================
    ax_mat = fig.add_subplot(gs[0, 1])
    eu2_taxa = ["NF1180", "SB3", "SB2"] + [
        r["isolate_key"] for r in iso_meta.to_dict(orient="records")
        if r["clade_group"] == "SHAV-EU2 (Europe 2026)"
    ]
    sub_snp = snp_df[snp_df["taxon_a"].isin(eu2_taxa) & snp_df["taxon_b"].isin(eu2_taxa)]
    mat = sub_snp.pivot(index="taxon_a", columns="taxon_b", values="snps_LMS").loc[eu2_taxa, eu2_taxa].values.astype(float)
    labels = [short_name(t, meta_dict[t]) for t in eu2_taxa]

    im = ax_mat.imshow(mat, cmap="YlGnBu", aspect="auto", vmin=0, vmax=max(1.0, np.nanmax(mat)))
    ax_mat.set_xticks(range(len(labels)))
    ax_mat.set_yticks(range(len(labels)))
    ax_mat.set_xticklabels(labels, rotation=45, ha="right", fontsize=7.6)
    ax_mat.set_yticklabels(labels, fontsize=7.8)
    for idx in range(3):
        ax_mat.get_xticklabels()[idx].set_color("#B34700")
        ax_mat.get_xticklabels()[idx].set_fontweight("bold")
        ax_mat.get_yticklabels()[idx].set_color("#B34700")
        ax_mat.get_yticklabels()[idx].set_fontweight("bold")

    vmax = max(1.0, np.nanmax(mat))
    for i in range(len(labels)):
        for j in range(len(labels)):
            val = int(round(mat[i, j]))
            txt_col = "#FFFFFF" if mat[i, j] > vmax * 0.58 else "#111111"
            ax_mat.text(j, i, str(val), ha="center", va="center", fontsize=6.8, color=txt_col, fontweight="bold" if i < 3 or j < 3 else "normal")

    # Visual divider separating the 3 Irish isolates from continental SHAV-EU2
    ax_mat.axhline(2.5, color="#DE350B", lw=1.4)
    ax_mat.axvline(2.5, color="#DE350B", lw=1.4)
    cbar = fig.colorbar(im, ax=ax_mat, fraction=0.036, pad=0.02)
    cbar.set_label("Total L+M+S SNPs", fontsize=8.5)
    ax_mat.set_title("B", fontsize=14, fontweight="bold", loc="left", color="#172B4D")

    # =========================================================================
    # Panel C: Non-Synonymous Amino Acid Substitutions in Irish Isolates
    # =========================================================================
    ax_aa = fig.add_subplot(gs[1, 1])
    ax_aa.axis("off")
    ax_aa.set_title("C", fontsize=14, fontweight="bold", loc="left", color="#172B4D", pad=8)

    if len(aa_df) == 0:
        ax_aa.text(0.5, 0.5, "No non-synonymous amino acid substitutions detected\nrelative to SHAV-EU2 consensus across L, M, or S.", ha="center", va="center", fontsize=10, color="#333333")
    else:
        show_df = aa_df.head(18).copy()
        table_data = []
        for _, r in show_df.iterrows():
            table_data.append([
                str(r["segment"]),
                str(int(r["aa_pos_ref"])),
                str(r["eu2_consensus"]),
                str(r["NF1180"]),
                str(r["SB3"]),
                str(r["SB2"]),
                f"{int(r['eu2_non_consensus_n'])}/{int(r['eu2_total_n'])}",
                str(r["category"]),
            ])
        col_labels = ["Seg", "AA Pos", "EU2 Cons", "NF1180", "SB3", "SB2", "EU2 Alt", "Pattern"]
        tbl = ax_aa.table(
            cellText=table_data,
            colLabels=col_labels,
            loc="upper center",
            cellLoc="center",
            colWidths=[0.07, 0.09, 0.11, 0.09, 0.09, 0.09, 0.10, 0.36],
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8.0)
        tbl.scale(1.0, 1.32)

        for (r_i, c_i), cell in tbl.get_celld().items():
            cell.set_edgecolor("#D0D7DE")
            if r_i == 0:
                cell.set_facecolor("#1A252F")
                cell.set_text_props(color="#FFFFFF", fontweight="bold")
            else:
                row_vals = table_data[r_i - 1]
                cons_aa = row_vals[2]
                if c_i in (3, 4, 5) and row_vals[c_i] != cons_aa:
                    cell.set_facecolor("#FDEBD0")
                    cell.set_text_props(color="#B34700", fontweight="bold")
                else:
                    cell.set_facecolor("#FFFFFF" if r_i % 2 == 1 else "#F8FAFC")
                    cell.set_text_props(color="#1F2D3D")
        if len(aa_df) > 18:
            ax_aa.text(0.0, 0.02, f"Showing top 18 of {len(aa_df)} amino acid sites (full list in results/diagnostics/irish_aa_substitutions.tsv).", fontsize=7.8, color="#555555", transform=ax_aa.transAxes)

    for ext in ("png", "eps"):
        out = fig_dir / f"fig3_europe_map_and_snps.{ext}"
        fig.savefig(out, dpi=300 if ext == "png" else None, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("Saved fig3_europe_map_and_snps (.png, .eps)", file=sys.stderr)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()
    plot_fig3(Path(args.workdir).resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
