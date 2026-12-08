# Shamonda Virus Ireland 2026

This repository holds a Snakemake workflow to perform quality control, coding sequence extraction, ICTV species demarcation and two-tier phylogenetic analysis of three Irish bovine Shamonda virus (SHAV) genome sequences from 2026 (`Farm_1`, `Farm_2A` and `Farm_2B`), isolated from cattle in Waterford and Kildare. The workflow is run on the UCD Sonic HPC cluster or locally in isolated Conda environments.

## Workflow Overview

Reassortment of segmental genomes has been observed in the Simbu serogroup (*Orthobunyavirus schmallenbergense* complex) in Schmallenberg virus, in which a reassortant genome consists of Shamonda-like L and S segments with a Sathuperi-like M segment. The individual segments have been independently assessed for amino acid sequences, and nucleotide relationships among 2026 European detections have been studied.

The first step consisted of aligning sequences from isolates `Farm_1`, `Farm_2A` and `Farm_2B` with the 2026 German mapping reference (`2026BVD09793`; `OZ541464.1`, `OZ541465.1` and `OZ541466.1`) in order to project coding regions, mask gapped sites with Ns and to check for completeness (≥98.0% called bases and zero internal stop codons). A matched set of 43 reference isolates is then obtained from NCBI GenBank and locally cached. The 46-isolate dataset is then split into a Tier 1 set of 22 taxa (translated amino acid sequences of the Simbu serogroup) and a Tier 2 set of 34 taxa (nucleotide coding sequences of 2026 European SHAV-EU1 and SHAV-EU2 isolates and historical SHAV isolates).

Sequences were aligned with MAFFT v7.525 (`--auto`). Tier 1 amino acid sequences were trimmed with trimAl v1.5.0 (`-automated1`) and Tier 2 nucleotide sequences were filtered to include only sites with ≤10% gaps and concatenated into a supermatrix of approximately 11.9 kb (`tier2_LMS`). Pairwise nucleotide identity and pairwise amino acid identity, ICTV L-RdRp demarcation at the 90.0% amino acid identity threshold, SHAV-EU2 pairwise SNP distance and non-synonymous amino acid substitution in Irish isolates are saved to the folder `results/`.

Maximum likelihood trees were generated with IQ-TREE v2.3.0 with ModelFinder (`-m MFP`), 1,000 ultrafast bootstrap replicates (UFBoot) and 1,000 SH-aLRT replicates, and an edge-linked partitioned model (`-p`) on `tier2_LMS`. Tier 1 trees are rooted to Bunyamwera virus (`BUNV_UG_RefSeq`), and Tier 2 trees are rooted to the 1965 Nigerian SHAV prototype (`Ib-An-5550`). Three figures are saved in PNG and EPS format: broad Simbu L, M and S amino acid trees (Figure 1), the European phylogeny with 31 taxa and SHAV-EU2 with 17 taxa (Figure 2), and the SHAV-EU2 map of European distribution, SNP heatmap and amino acid substitution table for the Irish samples (Figure 3).

## Directory Layout

```text
shamonda-_virus_Ireland/
├── Snakefile
├── submit_sonic.sh
├── run_local.sh
├── pyproject.toml
├── configs/
│   └── shamonda_phylo.yaml
├── data/
│   └── europe_countries_50m.geojson
├── envs/
│   ├── env_phylo.yaml
│   └── env_ggtree.yaml
├── scripts/
│   ├── shamonda_utils.py
│   ├── 01_process_irish_genomes.py
│   ├── 02_prepare_datasets.py
│   ├── 03_align_and_trim.py
│   ├── 04_run_iqtree_and_summary.py
│   ├── 05_plot_phylogenies.R
│   └── 06_plot_map_and_snps.py
└── tests/
    └── test_workflow_helpers.py
```

## Running the Workflow

Input FASTA files (`NF1180.fasta`, `SB2.fasta` and `SB3.fasta`) are excluded with `.gitignore` and should be put into `data/` before the pipeline is run. On HPC systems with compute nodes that do not have outbound HTTPS access to NCBI, the GenBank cache must be pre-populated on the login node once and the SLURM job submitted with `sbatch`.

```bash
git clone git@github.com:ahfitzpa/shamonda-_virus_Ireland.git
cd shamonda-_virus_Ireland
snakemake -s Snakefile --cores 2 --use-conda --conda-prefix .snakemake/conda results/phylo/isolates_metadata.tsv
sbatch submit_sonic.sh
```

## Outputs

```text
results/qc/irish_genome_qc.tsv
results/demarcation/pairwise_identity_all_segments.tsv
results/demarcation/ictv_demarcation_summary.tsv
results/diagnostics/eu2026_pairwise_snps.tsv
results/diagnostics/irish_aa_substitutions.tsv
results/phylo/phylo_summary_all.tsv
figures/fig1_simbu_species_and_segments.{png,eps}
figures/fig2_eu2026_highres_phylogeny.{png,eps}
figures/fig3_europe_map_and_snps.{png,eps}
```
