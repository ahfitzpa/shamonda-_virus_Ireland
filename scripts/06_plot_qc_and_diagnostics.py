#!/usr/bin/env python3
"""Step 6: Publication companion figures adapted from ahfitzpa/conifer_pest_virome.

- Figure 5 (`fig5_segmented_genome_coverage_and_identity.{pdf,svg,png}` and
  `fig5_genome_coverage_and_identity.{pdf,svg,png}` for Snakemake compatibility):
    Panel A: To-scale segmented Orthobunyavirus genome organisation and
             high-confidence sequence coverage map for Sham_UCD_Draft.
    Panel B: Pairwise nucleotide and amino-acid percent-identity heatmap across
             the L, M and S segments.

- Figure 6 (`fig6_diagnostic_snvs.{pdf,svg,png}` and
  `fig6_diagnostic_polymorphisms.{pdf,svg,png}` for Snakemake compatibility):
    Diagnostic single nucleotide variants (SNVs) across 2026 European Shamonda
    and historical Shamonda virus isolates.
"""
from __future__ import annotations

import argparse
import shutil
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle


NT_COLOURS = {
    "A": "#009E73",
    "C": "#0072B2",
    "G": "#E69F00",
    "T": "#D55E00",
    "N": "#E7E3DA",
    "-": "#E7E3DA",
}


def save_all(fig, fig_dir: Path, primary_stem: str, alias_stem: str | None = None) -> None:
    fig_dir.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        out = fig_dir / f"{primary_stem}.{ext}"
        fig.savefig(
            out,
            bbox_inches="tight",
            dpi=300 if ext == "png" else None,
            facecolor="white",
        )
        if alias_stem and alias_stem != primary_stem:
            shutil.copyfile(out, fig_dir / f"{alias_stem}.{ext}")
    plt.close(fig)
    print(f"Saved {primary_stem} (.pdf, .svg, .png)", file=sys.stderr)


def plot_fig5_segmented_genome_and_identity(workdir: Path, fig_dir: Path) -> None:
    """Draw the segmented Orthobunyavirus genome, high-confidence sequence tracts and identity heatmap."""
    qc_df = pd.read_csv(workdir / "results" / "qc" / "draft_segment_qc.tsv", sep="\t")
    tracts_df = pd.read_csv(workdir / "results" / "qc" / "callable_tracts.tsv", sep="\t")
    variants_df = pd.read_csv(workdir / "results" / "qc" / "anchor_variants.tsv", sep="\t")
    identity_df = pd.read_csv(
        workdir / "results" / "demarcation" / "pairwise_identity_all_segments.tsv",
        sep="\t",
    )

    fig = plt.figure(figsize=(18.2, 13.8), constrained_layout=True)
    gs = fig.add_gridspec(1, 2, width_ratios=[1.25, 1.0])

    # ---------------------------------------------------------------
    # Panel A: Segmented genome and high-confidence sequence coverage
    # ---------------------------------------------------------------
    ax_a = fig.add_subplot(gs[0, 0])
    max_len = float(qc_df["anchor_length_nt"].max())

    # Reference CDS product descriptions (no fabricated domain sub-coordinates)
    segment_products = {
        "L": "L protein: RNA-directed RNA polymerase / endonuclease",
        "M": "Gn-NSm-Gc polyprotein",
        "S": "Nucleocapsid protein N; overlapping NSs ORF",
    }

    segment_order = ["L", "M", "S"]
    for idx, segment in enumerate(segment_order):
        y = 2 - idx
        row = qc_df[qc_df["segment"] == segment].iloc[0]

        segment_length = float(row["anchor_length_nt"])
        cds_start = float(row["cds_start_1based"])
        cds_end = float(row["cds_end_1based"])

        # Product label cleanly above the segment bar (left-aligned at x=0 so S never overflows)
        ax_a.text(
            0,
            y + 0.03,
            segment_products[segment],
            ha="left",
            va="bottom",
            fontsize=8.0,
            color="#20303A",
            fontweight="bold",
        )

        # Full segment backbone
        ax_a.add_patch(
            Rectangle(
                (0, y - 0.27),
                segment_length,
                0.22,
                facecolor="#EAE6DF",
                edgecolor="#B8B2A6",
                lw=0.8,
            )
        )

        # Primary reference CDS (for S, this is the N coding region)
        ax_a.add_patch(
            Rectangle(
                (cds_start, y - 0.25),
                cds_end - cds_start,
                0.18,
                facecolor="#D6E4F0",
                edgecolor="#5B7C99",
                lw=0.8,
            )
        )

        # High-confidence sequence / N-masked dropout track
        segment_tracts = tracts_df[tracts_df["segment"] == segment]
        for _, tract in segment_tracts.iterrows():
            tract_start = float(tract["start_1based"]) - 1
            tract_width = float(tract["length_nt"])
            tract_colour = (
                "#0072B2" if tract["tract_type"] == "CALLED" else "#E2DDD5"
            )
            ax_a.add_patch(
                Rectangle(
                    (tract_start, y - 0.52),
                    tract_width,
                    0.18,
                    facecolor=tract_colour,
                    edgecolor="none",
                )
            )

        ax_a.add_patch(
            Rectangle(
                (0, y - 0.52),
                segment_length,
                0.18,
                facecolor="none",
                edgecolor="#7D786F",
                lw=0.6,
            )
        )

        # SNV tick marks relative to the mapping reference
        segment_snvs = variants_df[
            (variants_df["segment"] == segment)
            & (variants_df["variant_type"] == "SNP")
        ]
        for _, variant in segment_snvs.iterrows():
            variant_position = float(variant["anchor_pos_1based"])
            ax_a.plot(
                [variant_position, variant_position],
                [y - 0.54, y - 0.32],
                color="#D55E00",
                lw=1.1,
                alpha=0.9,
            )

        # Left-hand segment annotations anchored right-aligned at x = -140,
        # well inside the dedicated left label margin (-2850 .. -140)
        passed_qc = row["qc_status"] == "PASS_PRIMARY_PHYLO"
        badge_colour = "#007A53" if passed_qc else "#C0392B"
        badge_text = "PASS" if passed_qc else "LOW-COV (1 read)"

        ax_a.text(
            -140,
            y - 0.14,
            f"Segment {segment} ({int(segment_length):,} nt)",
            ha="right",
            va="center",
            fontsize=9.3,
            fontweight="bold",
            color="#1F1F1F",
        )
        ax_a.text(
            -140,
            y - 0.34,
            (
                f"{row['anchor_accession']} | "
                f"{row['called_pct']:.1f}% high-confidence | "
                f"{row['mean_depth']:.2f}x depth"
            ),
            ha="right",
            va="center",
            fontsize=7.7,
            color="#4A4A4A",
        )
        ax_a.text(
            -140,
            y - 0.51,
            f"SNVs vs mapping ref: {int(row['snps_vs_anchor'])}  [{badge_text}]",
            ha="right",
            va="center",
            fontsize=7.7,
            fontweight="bold",
            color=badge_colour,
        )

    # Original roomy left margin for text (-2750 .. 0) while suppressing negative x-ticks
    ax_a.set_xlim(-2750, max_len * 1.04)
    ax_a.set_ylim(-0.85, 2.45)
    ax_a.set_yticks([])

    kb_ticks = np.arange(0, max_len + 1, 1000)
    ax_a.set_xticks(kb_ticks)
    ax_a.set_xticklabels([f"{int(tick / 1000)} kb" for tick in kb_ticks], fontsize=8.5)

    ax_a.set_xlabel(
        "Segment position (nt; positive-sense viral complementary RNA)",
        fontsize=9.5,
        fontweight="bold",
    )
    ax_a.spines["top"].set_visible(False)
    ax_a.spines["right"].set_visible(False)
    ax_a.spines["left"].set_visible(False)
    ax_a.spines["bottom"].set_bounds(0, max_len)

    ax_a.set_title(
        "A. Segmented Orthobunyavirus genome organisation and\n"
        "Sham_UCD_Draft high-confidence sequence coverage",
        loc="left",
        fontsize=11.2,
        fontweight="bold",
        pad=10,
    )

    legend_items = [
        Patch(
            facecolor="#D6E4F0",
            edgecolor="#5B7C99",
            label="Reference primary CDS (L: RdRp; M: Gn-NSm-Gc; S: N)",
        ),
        Patch(
            facecolor="#0072B2",
            label="Sham_UCD_Draft high-confidence sequence (ACGT)",
        ),
        Patch(
            facecolor="#E2DDD5",
            edgecolor="#7D786F",
            label="N-masked dropout (0x depth)",
        ),
        Patch(
            facecolor="#D55E00",
            label="SNV relative to mapping reference",
        ),
    ]
    ax_a.legend(
        handles=legend_items,
        loc="lower right",
        frameon=True,
        facecolor="white",
        framealpha=0.94,
        fontsize=7.8,
    )

    # ---------------------------------------------------------------
    # Panel B: Pairwise nucleotide and amino-acid identity
    # ---------------------------------------------------------------
    ax_b = fig.add_subplot(gs[0, 1])

    reference_order = (
        identity_df[identity_df["segment"] == "L"]
        .sort_values("nt_identity_pct", ascending=False)["reference_id"]
        .tolist()
    )

    identity_columns = [
        ("L", "nt_identity_pct", "L\nNT"),
        ("L", "aa_identity_pct", "L\nAA"),
        ("M", "nt_identity_pct", "M\nNT"),
        ("M", "aa_identity_pct", "M\nAA"),
        ("S", "nt_identity_pct", "S*\nNT"),
        ("S", "aa_identity_pct", "S*\nAA"),
    ]

    identity_matrix = np.zeros((len(reference_order), len(identity_columns)))
    row_labels = []

    for row_index, reference_id in enumerate(reference_order):
        reference_rows = identity_df[identity_df["reference_id"] == reference_id]
        first_row = reference_rows.iloc[0]
        virus_short = str(first_row["virus"]).replace(" virus", "")
        clade_raw = str(first_row.get("clade_group", ""))
        if "SHAV-EU2" in clade_raw:
            virus_tag = "SHAV [EU2]"
        elif "SHAV-EU1" in clade_raw:
            virus_tag = "SHAV [EU1]"
        elif virus_short == "Shamonda":
            virus_tag = "SHAV [Hist]"
        else:
            virus_tag = virus_short
        row_labels.append(
            f"{virus_tag} | {reference_id.split('_', 1)[-1]} "
            f"({first_row['country']}, {first_row['year']})"
        )
        for column_index, (segment, metric, _) in enumerate(identity_columns):
            values = reference_rows[reference_rows["segment"] == segment][metric].values
            identity_matrix[row_index, column_index] = (
                values[0] if len(values) else np.nan
            )

    image = ax_b.imshow(
        identity_matrix,
        aspect="auto",
        cmap="YlGnBu",
        vmin=45,
        vmax=100,
    )

    for row_index in range(identity_matrix.shape[0]):
        for column_index in range(identity_matrix.shape[1]):
            value = identity_matrix[row_index, column_index]
            if not np.isnan(value):
                ax_b.text(
                    column_index,
                    row_index,
                    f"{value:.1f}",
                    ha="center",
                    va="center",
                    fontsize=6.2,
                    color="white" if value >= 78 else "#1F1F1F",
                    fontweight="bold" if value >= 98 else "normal",
                )

    ax_b.set_xticks(range(len(identity_columns)))
    ax_b.set_xticklabels(
        [column[2] for column in identity_columns],
        fontsize=8.3,
        fontweight="bold",
    )
    ax_b.set_yticks(range(len(row_labels)))
    ax_b.set_yticklabels(row_labels, fontsize=6.7)

    ax_b.set_title(
        "B. Pairwise identity (%) over high-confidence sites\n"
        "versus Sham_UCD_Draft (n = 43 references)",
        loc="left",
        fontsize=11.2,
        fontweight="bold",
        pad=10,
    )

    colourbar = fig.colorbar(image, ax=ax_b, shrink=0.76, pad=0.025)
    colourbar.set_label("Percent identity (%)", fontsize=8.5)

    ax_b.text(
        0.0,
        -0.055,
        "*S-segment identity is calculated over the high-confidence N-coding region only;\n"
        "the overlapping NSs ORF is not included.",
        transform=ax_b.transAxes,
        ha="left",
        va="top",
        fontsize=7.2,
        color="#555555",
    )

    save_all(
        fig,
        fig_dir,
        "fig5_segmented_genome_coverage_and_identity",
        alias_stem="fig5_genome_coverage_and_identity",
    )


def plot_fig6_diagnostic_snvs(workdir: Path, fig_dir: Path) -> None:
    """Plot diagnostic single nucleotide variants within the Shamonda virus clade (L and M)."""
    diagnostics_dir = workdir / "results" / "diagnostics"
    metadata_df = pd.read_csv(
        workdir / "results" / "phylo" / "L" / "taxa_metadata.tsv", sep="\t"
    )
    metadata_lookup = metadata_df.set_index("taxon_id").to_dict("index")

    panels = []
    for segment in ["L", "M"]:
        snv_path = diagnostics_dir / f"diagnostic_sites_{segment}.nt.tsv"
        if not snv_path.exists():
            continue

        snv_df = pd.read_csv(snv_path, sep="\t")
        european_snvs = snv_df[snv_df["eu2026_polymorphic"] == 1].copy()
        if len(european_snvs) < 8:
            european_snvs = snv_df.head(35).copy()
        else:
            european_snvs = european_snvs.head(48).copy()

        panels.append((segment, european_snvs))

    if not panels:
        return

    fixed_columns = {
        "segment",
        "moltype",
        "aln_pos_1based",
        "ucd_state",
        "eu2026_polymorphic",
        "eu2026_all_polymorphic",
        "ucd_private_vs_eu2026",
    }

    clade_rank = {
        "Query (UCD Ireland)": 0,
        "SHAV-EU2 (Europe 2026)": 1,
        "Shamonda (Europe 2026)": 1,
        "SHAV-EU1 (Europe 2026)": 2,
        "Shamonda (Historical)": 3,
    }
    sample_taxa = [
        column
        for column in panels[0][1].columns
        if column not in fixed_columns
        and metadata_lookup.get(column, {}).get("clade_group") in clade_rank
    ]
    panel_height = max(7.2, 0.28 * len(sample_taxa) + 1.8)

    fig, axes = plt.subplots(
        len(panels),
        1,
        figsize=(17.5, panel_height * len(panels)),
        constrained_layout=True,
    )
    if len(panels) == 1:
        axes = [axes]

    for ax, (segment, snv_df) in zip(axes, panels):
        taxa = [
            column
            for column in snv_df.columns
            if column not in fixed_columns
            and metadata_lookup.get(column, {}).get("clade_group") in clade_rank
        ]
        taxa.sort(key=lambda t: clade_rank.get(metadata_lookup.get(t, {}).get("clade_group", ""), 9))

        positions = snv_df["aln_pos_1based"].tolist()
        ucd_specific_flags = snv_df["ucd_private_vs_eu2026"].tolist()

        # Roomy left margin for isolate labels and top headroom for rotated coordinates below 2-line title
        ax.set_xlim(-13.5, len(positions) - 0.2)
        ax.set_ylim(-0.75, len(taxa) + 1.8)
        ax.set_axis_off()

        for column_index, (position, is_ucd_specific) in enumerate(
            zip(positions, ucd_specific_flags)
        ):
            position_label = f"{position}*" if is_ucd_specific else str(position)
            ax.text(
                column_index,
                len(taxa) - 0.30,
                position_label,
                rotation=90,
                ha="center",
                va="bottom",
                fontsize=6.8,
                fontweight="bold" if is_ucd_specific else "normal",
                color="#B83300" if is_ucd_specific else "#333333",
            )

        for taxon_index, taxon_id in enumerate(taxa):
            y = len(taxa) - 1 - taxon_index
            metadata = metadata_lookup.get(taxon_id, {})
            is_query = taxon_id == "Sham_UCD_Draft"
            clade_grp = str(metadata.get("clade_group", ""))

            if is_query:
                taxon_label = "Sham_UCD_Draft (IE, 2026) [Query]"
            else:
                tag = (
                    "[EU2]" if "SHAV-EU2" in clade_grp
                    else ("[EU1]" if "SHAV-EU1" in clade_grp else "[Hist]")
                )
                isolate = (
                    str(metadata.get("isolate", ""))
                    .replace(" (Mapping Ref)", "*")
                    .replace(" (RefSeq)", "")
                    .replace(" [UNVERIFIED]", " [UNV]")
                )
                taxon_label = (
                    f"{tag} {isolate} ({metadata.get('country', '')}, "
                    f"{metadata.get('year', '')})"
                )

            ax.text(
                -0.65,
                y,
                taxon_label,
                ha="right",
                va="center",
                fontsize=7.2,
                fontweight="bold" if is_query else "normal",
                color="#B83300" if is_query else ("#004C78" if "SHAV-EU2" in clade_grp else ("#442670" if "SHAV-EU1" in clade_grp else "#333333")),
            )

            for column_index in range(len(positions)):
                base = str(snv_df.iloc[column_index][taxon_id]).upper()
                colour = NT_COLOURS.get(base, "#E7E3DA")

                ax.add_patch(
                    Rectangle(
                        (column_index - 0.44, y - 0.40),
                        0.88,
                        0.80,
                        facecolor=colour,
                        edgecolor="white",
                        lw=0.40,
                    )
                )
                ax.text(
                    column_index,
                    y,
                    base,
                    ha="center",
                    va="center",
                    fontsize=6.4,
                    color="white" if base in "ACGT" else "#666666",
                    fontweight="bold" if is_query else "normal",
                )

        ax.set_title(
            f"Segment {segment}: Variable Nucleotide Sites Across 2026 SHAV-EU2, SHAV-EU1 and Historical Shamonda Virus Sequences\n"
            f"(n = {len(positions)} SHAV-EU2 polymorphic sites covered in Sham_UCD_Draft; * = variant observed in Sham_UCD_Draft but not in 2026 European SHAV-EU2 references)",
            loc="left",
            fontsize=10.3,
            fontweight="bold",
            pad=8,
        )

    legend_handles = [
        Patch(facecolor=NT_COLOURS[base], label=f"Base {base}")
        for base in ("A", "C", "G", "T")
    ]
    axes[-1].legend(
        handles=legend_handles,
        loc="lower left",
        bbox_to_anchor=(0.18, -0.06),
        ncol=4,
        frameon=False,
        fontsize=8.5,
    )

    save_all(
        fig,
        fig_dir,
        "fig6_diagnostic_snvs",
        alias_stem="fig6_diagnostic_polymorphisms",
    )


def main() -> int:
    argument_parser = argparse.ArgumentParser(description=__doc__)
    argument_parser.add_argument("--workdir", default=".")
    arguments = argument_parser.parse_args()

    workdir = Path(arguments.workdir).resolve()
    figure_dir = workdir / "figures"

    plot_fig5_segmented_genome_and_identity(workdir, figure_dir)
    plot_fig6_diagnostic_snvs(workdir, figure_dir)
    return 0


if __name__ == "__main__":
    sys.exit(main())
