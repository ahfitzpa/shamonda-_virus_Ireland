# Shamonda Virus Ireland 2026 — Two-Tier Tripartite Phylogenetic Workflow

Snakemake workflow for quality control, coding-sequence extraction, ICTV species demarcation and two-tier phylogenetic analysis of three 2026 Irish bovine Shamonda virus (SHAV) genomes (`NF1180`, `SB2` and `SB3`) from Waterford and Kildare on UCD Sonic HPC.

## Workflow Overview

Within the Simbu serogroup (*Orthobunyavirus schmallenbergense* complex), inter-lineage reassortment is documented in Schmallenberg virus, which pairs Shamonda-like L and S segments with a Sathuperi-like M segment. This workflow evaluates all three segments independently at the amino acid level before resolving fine-scale nucleotide relationships across 2026 European detections:

1. **Irish genome processing (`scripts/01_process_irish_genomes.py`):** Aligns each segment of `NF1180`, `SB2` and `SB3` against the 2026 German mapping reference (`2026BVD09793`; `OZ541464.1`, `OZ541465.1` and `OZ541466.1`), projects primary coding sequences (CDS), masks gapped sites as `N` and checks completeness (≥98.0% called bases and zero internal stop codons).
2. **Dataset construction (`scripts/02_prepare_datasets.py`):** Retrieves and caches 43 NCBI GenBank reference isolates and partitions the 46-isolate panel into Tier 1 (n = 22 taxa, translated amino acids across the Simbu serogroup) and Tier 2 (n = 34 taxa, nucleotide CDS across 2026 European SHAV-EU1/SHAV-EU2 and historical SHAV isolates).
3. **Alignment, trimming and diagnostics (`scripts/03_align_and_trim.py`):** Aligns sequences with MAFFT v7.525 (`--auto`), trims Tier 1 amino acid alignments with trimAl v1.5.0 (`-automated1`), filters Tier 2 nucleotide alignments to sites with ≤10% gaps and concatenates L, M and S into a ~11.9 kb supermatrix (`tier2_LMS`). Pairwise nucleotide and amino acid identities, ICTV L-RdRp demarcation (90.0% amino acid threshold), 2026 European pairwise SNP distances (all 31 EU-2026 and Irish isolates) and non-synonymous Irish amino acid substitutions are written to `results/`.
4. **Maximum-likelihood inference (`scripts/04_run_iqtree_and_summary.py`):** Infers trees with IQ-TREE v2.3.0 (`-m MFP -B 1000 -alrt 1000 --seed 20261120`), using an edge-linked partitioned model (`-p`) for `tier2_LMS`. Tier 1 trees are rooted on Bunyamwera virus (`BUNV_UG_RefSeq`) and Tier 2 trees on the 1965 Nigerian SHAV prototype (`Ib-An-5550`).
5. **Visualisation (`scripts/05_plot_phylogenies.R`, `scripts/06_plot_map_and_snps.py`):** Generates three figures in `figures/` (PNG and EPS): broad Simbu L, M and S amino acid trees (Figure 1), the 31-taxon 2026 European concatenated tree and 17-taxon SHAV-EU2 subtree (Figure 2) and the European distribution map, SHAV-EU2 SNP matrix and Irish amino acid substitution table (Figure 3).

## Directory Layout

```text
shamonda-_virus_Ireland/
├── Snakefile                            # Main Snakemake workflow
├── submit_sonic.sh                      # SLURM batch launcher for UCD Sonic
├── run_local.sh                         # Single-node Snakemake runner (without SLURM)
├── configs/
│   └── shamonda_phylo.yaml              # QC thresholds, tree settings and reference panel
├── data/
│   └── europe_countries_50m.geojson     # European country boundaries for Figure 3A
├── envs/
│   ├── env_phylo.yaml                   # MAFFT, trimAl, IQ-TREE 2, Python, matplotlib
│   └── env_ggtree.yaml                  # R, ggtree, ape, patchwork, ggnewscale
└── scripts/
    ├── shamonda_utils.py                # Shared FASTA/TSV I/O, GenBank cache, ORF and ICTV helpers
    ├── 01_process_irish_genomes.py      # Strand normalisation, QC and CDS/AA extraction
    ├── 02_prepare_datasets.py           # Tier 1 and Tier 2 dataset builder
    ├── 03_align_and_trim.py             # MAFFT, trimAl, supermatrix, %ID, SNPs and AA subs
    ├── 04_run_iqtree_and_summary.py     # IQ-TREE 2 inference and SH-aLRT/UFBoot summary
    ├── 05_plot_phylogenies.R            # Figures 1 and 2 (ggtree)
    └── 06_plot_map_and_snps.py          # Figure 3 (map, SNP heatmap and AA table)
```

## Quick Start on UCD Sonic

Place the input FASTA files (`NF1180.fasta`, `SB2.fasta` and `SB3.fasta`) in `data/`, then run:

```bash
git clone git@github.com:ahfitzpa/shamonda-_virus_Ireland.git
cd shamonda-_virus_Ireland
sbatch submit_sonic.sh
```

For single-node execution without SLURM:

```bash
THREADS=4 ./run_local.sh
```

If compute nodes lack outbound HTTPS access to NCBI, pre-populate the GenBank cache once on a login node before `sbatch`:

```bash
snakemake -s Snakefile --cores 2 --use-conda --conda-prefix .snakemake/conda results/phylo/isolates_metadata.tsv
sbatch submit_sonic.sh
```

## Key Outputs

- **QC and demarcation tables (`results/`):** `results/qc/irish_genome_qc.tsv`, `results/demarcation/pairwise_identity_all_segments.tsv` and `results/demarcation/ictv_demarcation_summary.tsv`.
- **Diagnostics and phylogenies (`results/`):** `results/diagnostics/eu2026_pairwise_snps.tsv`, `results/diagnostics/irish_aa_substitutions.tsv` and `results/phylo/phylo_summary_all.tsv`.
- **Figures (`figures/`, PNG at 300 dpi and vector EPS):** `fig1_simbu_species_and_segments`, `fig2_eu2026_highres_phylogeny` and `fig3_europe_map_and_snps`.
