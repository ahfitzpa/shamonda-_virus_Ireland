---
title: "Phylogenetic Characterisation and Taxonomic Placement of a Bovine Shamonda Virus Draft Genome (Sham_UCD_Draft)"
author: "Amy Heather Fitzpatrick"
date: "University College Dublin | November 2026"
---

## Introduction

*Shamonda virus* (species *Orthobunyavirus schmallenbergense*, genus *Orthobunyavirus*, family *Peribunyaviridae*) is a *Culicoides*-borne Simbu serogroup orthobunyavirus possessing a tripartite, negative-sense, single-stranded RNA genome comprising the Large (`L`, encoding the RNA-dependent RNA polymerase, RdRp), Medium (`M`, encoding the `Gn–NSm–Gc` glycoprotein precursor, GPC), and Small (`S`, encoding the nucleocapsid `N` and overlapping `NSs` proteins) segments. Because segmented orthobunyaviruses within the Simbu serogroup frequently undergo inter-lineage reassortment—most notably *Schmallenberg virus*, an ancestral reassortant combining a *Shamonda*-like `L` and `S` genomic backbone with a *Sathuperi*-like `M` segment—robust taxonomic assignment under International Committee on Taxonomy of Viruses (ICTV) demarcation criteria requires prioritising the conserved `L` (RdRp) segment alongside paired `L` versus `M` co-phylogenetic comparison. Following the 2026 re-emergence of *Shamonda virus* in European livestock, three partial bovine consensus sequences generated at University College Dublin (`Sham_UCD_Draft`; mapped against European 2026 reference accessions `OZ541464.1`–`OZ541466.1`) were analysed across all three genome segments to resolve species-level classification, test for inter-segment reassortment, and determine the epidemiological placement of the Irish sequence relative to contemporary European and historical *Shamonda virus* isolates.

## Materials and Methods

All command-line analyses were conducted via a reproducible `Snakemake` (v8.30.0) workflow on the University College Dublin ‘Sonic’ High Performance Computing (HPC) cluster. Briefly, the raw draft consensus sequences (`Sham_UCD_Draft_L`, `Sham_UCD_Draft_M`, and `Sham_UCD_Draft_S_rubbish`) were standardised to positive-sense (`5' -> 3'` cRNA) orientation and projected onto their homologous reference segments (`OZ541464.1`, `OZ541465.1`, and `OZ541466.1`) to preserve in-frame coding coordinates across low-coverage dropout regions (`58.1%`, `79.9%`, and `22.7%` breadth of coverage at `2.09x`, `3.11x`, and `0.23x` mean depth, respectively), with the single-read `S` fragment (`185 nt`) retained strictly for exploratory placement. Curated tripartite reference genomes (`n = 23` isolates spanning 2026 European and historical *Shamonda virus*, *Schmallenberg virus*, *Sathuperi virus*, *Douglas virus*, *Simbu virus*, *Akabane virus*, *Aino virus*, *Shuni virus*, *Peaton virus*, *Sango virus*, *Oropouche virus*, and *Bunyamwera virus* as outgroup) were retrieved from NCBI GenBank/RefSeq and ENA, aligned at both nucleotide (CDS) and translated amino-acid levels using `MAFFT` (`--auto`, with `--add` and `--keeplength` applied to anchor partial query tracts), and trimmed using `trimAl` (`-automated1`). Maximum-likelihood (ML) phylogenies were inferred per segment (`L`, `M`, full `S`, and the `185 nt` `S` covered window) and across an edge-linked partitioned `L+M` supermatrix using `IQ-TREE 2` with `ModelFinder` (`-m MFP`), 1,000 `SH-aLRT` replicates (`-alrt 1000`), and 1,000 ultrafast bootstrap replicates (`-B 1000`), with internal nodes considered supported at `SH-aLRT >= 90%` and `UFB >= 70%`. Methodological concordance was evaluated against 1,000-bootstrap `BIONJ` neighbour-joining trees (`TN93` nucleotide and Kimura pairwise-deletion amino-acid distances) via normalised Robinson–Foulds (`RF`) distances in `R` (`ape`, `phangorn`), and figures were generated using `ggtree`, `patchwork`, and `Python` (`matplotlib`).

## Figures

![Figure 1](figures/fig5_segmented_genome_coverage_and_identity.png)

**Figure 1:** **A)** To-scale segmented *Orthobunyavirus* genome organisation (`L`, `M`, and `S` segments) and high-confidence sequence coverage tracts recovered for `Sham_UCD_Draft` relative to mapping references `OZ541464.1`–`OZ541466.1`; grey regions denote unsequenced (`N`-masked) intervals and vertical ticks mark nucleotide differences against the mapping reference. **B)** Pairwise nucleotide (`NT%`) and translated amino-acid (`AA%`) percentage identity across overlapping called positions between `Sham_UCD_Draft` and representative Simbu serogroup reference isolates (`*` denotes the exploratory `185 nt` single-read `S` segment fragment).

![Figure 2](figures/fig1_per_segment_ml_ggtree.png)

**Figure 2:** Maximum-likelihood per-segment phylogenies for the **A)** `L` (RdRp), **B)** `M` (GPC), and **C)** `S` (`N`) coding regions across the Simbu serogroup, rooted on *Bunyamwera orthobunyavirus* (`IQ-TREE 2`, `ModelFinder` `-m MFP`, 1,000 `SH-aLRT` / 1,000 `UFB`). Filled internal nodes indicate strong branch support (`SH-aLRT >= 90%` and `UFB >= 70%`), and flanking strips display host/geographic metadata alongside pairwise `NT%` and `AA%` identity to `Sham_UCD_Draft`.

![Figure 3](figures/fig3_circular_simbu_clade_ggtree.png)

**Figure 3:** Circular amino-acid maximum-likelihood phylogeny inferred from the edge-linked partitioned `L` (RdRp) + `M` (`Gn–NSm–Gc`) protein supermatrix across the Simbu serogroup. Filled internal nodes denote `SH-aLRT >= 90%` and `UFB >= 70%`, and the shaded sector highlights the monophyletic 2026 European *Shamonda virus* clade containing `Sham_UCD_Draft`.

![Figure 4](figures/fig2_reassortment_and_ml_nj_tanglegrams.png)

**Figure 4:** **A)** Paired `L` (RdRp) versus `M` (GPC) maximum-likelihood co-phylogeny assessing inter-segment reassortment across matched tripartite isolates; *Schmallenberg virus* (magenta) switches clades between a *Shamonda*-like `L` segment and a *Sathuperi*-like `M` segment, whereas `Sham_UCD_Draft` (orange) remains non-reassorted within the 2026 European *Shamonda virus* lineage across both segments. **B)** Methodological concordance tanglegram comparing the partitioned `IQ-TREE 2` ML tree and 1,000-bootstrap `BIONJ` distance tree on the concatenated `L+M` CDS alignment (`RF_norm = 0.095`; `90.5%` shared bipartitions).

![Figure 5](figures/fig4_shamonda_eu2026_subtree_zoom.png)

**Figure 5:** High-resolution maximum-likelihood subtrees of the *Shamonda virus* clade rooted on the historical Nigerian prototype `Ib-An-5550` (1965) across **A)** the `L` segment (RdRp), **B)** the `M` segment (GPC), and **C)** the partitioned `L+M` supermatrix, illustrating clustering of `Sham_UCD_Draft` within the Northern/Central European 2026 sub-lineage alongside contemporary German bovine isolates (`2026BVD09793`, `2026BVD09701`, and `2026BVD09774`).

![Figure 6](figures/fig6_diagnostic_snvs.png)

**Figure 6:** Variable nucleotide sites (SNVs) across *Shamonda virus* and *Schmallenberg virus* sequences within regions covered by high-confidence `Sham_UCD_Draft` sequence for **A)** the `L` segment (RdRp) and **B)** the `M` segment (GPC). Columns represent informative alignment positions relative to mapping references `OZ541464.1` and `OZ541465.1`; asterisks (`*`) denote SNVs unique to `Sham_UCD_Draft` (`L` position `1569*` represents a synonymous third-codon transition within a `372 nt` contiguous tract, whereas `M` positions `342*`–`349*` lie immediately adjacent to a single-nucleotide low-depth gap boundary and warrant amplicon confirmation).
