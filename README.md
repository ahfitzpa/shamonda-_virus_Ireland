# Shamonda Virus Ireland 2026

This repository contains a Snakemake workflow and scripts that were used for the quality control of Shamonda virus (SHAV), extraction of coding sequences (CDS), ICTV species demarcation and two-tier phylogenetic analyses of SHAV genomes from cattle in Ireland. Isolates `Farm_1`, `Farm_2A` and `Farm_2B` were recovered from cattle on farms in Waterford and Kildare in 2026. The pipeline runs on the UCD Sonic HPC cluster or locally within isolated Conda environments.

## Workflow Overview

In the Simbu serogroup of the *Orthobunyavirus schmallenbergense* complex, segmental reassortment can occur. The genome of the Schmallenberg virus is composed of Shamonda-like L and S segments reassorted with a Sathuperi-like M segment. Therefore, the individual segments are considered separately, based on species classification using amino acid sequences and nucleotide comparisons of European cases reported in 2026.

First, `Farm_1`, `Farm_2A` and `Farm_2B` sequences were aligned to the 2026 German mapping reference `2026BVD09793` (accession numbers `OZ541464.1`, `OZ541465.1` and `OZ541466.1`). This process maps primary coding sequences, replaces alignment deletions with Ns and determines if sequences are complete, i.e. having at least 98.0% of bases called and no internal stop codons. A set of 43 matching reference isolates was subsequently retrieved from NCBI GenBank and cached locally. The total 46 isolates dataset was separated into two datasets: one with 22 taxa with translated amino acid sequences for all the Simbu serogroup, the Tier 1 dataset, and the second dataset with 34 taxa with nucleotide coding sequences for 2026 European SHAV-EU1 and SHAV-EU2 detections and historical SHAV isolates, the Tier 2 dataset.

Sequence alignments were performed using MAFFT v7.525 with the `--auto` option. Tier 1 amino acid sequences were trimmed using trimAl v1.5.0 with the `-automated1` option. Tier 2 nucleotide alignments were filtered to include sites with no more than 10% gaps and then joined into a supermatrix (`tier2_LMS`) of approximately 11.9 kb. The pairwise nucleotide and amino acid identities, L-RdRp ICTV demarcation (90.0% amino acid identity), all-vs-all pairwise SNP distances (31 European 2026 and Irish isolates) and non-synonymous amino acid substitutions in the Irish isolates were saved to `results/`.

Trees were estimated using IQ-TREE v2.3.0 with ModelFinder (`-m MFP`), 1,000 ultrafast bootstraps (UFBoot) and 1,000 SH-aLRT replicates, and an edge-linked partition (`-p`) on `tier2_LMS`. Trees of Tier 1 were rooted on Bunyamwera virus (`BUNV_UG_RefSeq`) while trees of Tier 2 were rooted on the 1965 Nigerian SHAV prototype (`Ib-An-5550`). Three PNG and EPS figures are produced: i) Simbu L, M and S amino acid trees (Figure 1), ii) phylogenetic tree of 31 European isolates with a 17-taxon zoom of SHAV-EU2 (Figure 2) and iii) European detections map with SHAV-EU2 SNP heatmap and Irish amino acid substitutions (Figure 3).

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

Input files `Farm_1.fasta`, `Farm_2A.fasta` and `Farm_2B.fasta` must be placed into `data/` and are excluded via `.gitignore`. In case the HPC cluster compute nodes do not have outbound HTTPS connection to NCBI, the GenBank cache should be initialised on the login node, and `submit_sonic.sh` submitted with `sbatch`. Alternatively, the workflow can be run locally with `run_local.sh`.

```bash
git clone git@github.com:ahfitzpa/shamonda-_virus_Ireland.git
cd shamonda-_virus_Ireland
snakemake -s Snakefile --cores 2 --use-conda --conda-prefix .snakemake/conda results/phylo/isolates_metadata.tsv
sbatch submit_sonic.sh
# Or run locally without SLURM:
./run_local.sh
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
