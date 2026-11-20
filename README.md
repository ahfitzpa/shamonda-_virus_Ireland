# shamonda_ireland — Shamonda / Simbu Serogroup Phylogenetic & ICTV Demarcation Workflow

Snakemake workflow for processing gapped consensus draft segments (`Sham_UCD_Draft_L`, `Sham_UCD_Draft_M`, `Sham_UCD_Draft_S_rubbish`), benchmarking against ICTV RefSeq and closest GenBank *Orthobunyavirus* (Simbu serogroup) references, and producing publication-ready `ggtree` phylogenies on **UCD Sonic HPC** (modelled on [`ahfitzpa/conifer_pest_virome`](https://github.com/ahfitzpa/conifer_pest_virome) Phase 3).

## Why Segment L Is Prioritised

Within the Simbu serogroup (*Orthobunyavirus schmallenbergense* complex: Shamonda, Schmallenberg, Sathuperi, and Douglas viruses), inter-lineage segment reassortment is well documented—most notably *Schmallenberg virus*, which pairs Shamonda-like **L/S** segments with a divergent Sathuperi-like **M** segment. Consequently:

1. **Segment L (RdRp, ~6.8 kb)** serves as the official ICTV species-demarcation marker (`>=90.5%` RdRp AA identity defines *Orthobunyavirus schmallenbergense*) and resolves fine-scale evolutionary placement (`99.34%` NT / `98.85%` AA identity to 2026 European Shamonda `OZ541464.1` vs `89.80%` NT to historical `NC_018463.1` and `88.45%` NT to Schmallenberg `NC_043583.1`).
2. **Segment M (GPC, ~4.3 kb)** is analysed alongside **L** and paired in a face-to-face `ggtree` tanglegram (`figures/fig2_reassortment_and_ml_nj_tanglegrams.pdf`) to distinguish genuine non-reassorted *Shamonda virus* (`93.8%` AA to Shamonda `NC_018467.1` vs `<40%` AA to Schmallenberg `NC_043584.1`) from Simbu reassortants.
3. **Segment S (N, ~0.8 kb)** is flagged `LOW_COVERAGE_PLACEMENT_ONLY` by the QC gate (185 bp / 22.7% breadth, 1 read) and placed separately in full-S and callable-window (`S_window`) alignments with explicit caveats.

## Directory Layout

```text
shamonda_ireland/
├── Snakefile                       # Main Snakemake workflow
├── submit_sonic.sh                 # SLURM batch launcher for UCD Sonic
├── run_local.sh                    # Single-node sequential runner
├── configs/
│   └── shamonda_phylo.yaml         # QC thresholds, tree settings & matched L/M/S reference panel
├── data/
│   ├── sham_ucd_draft_raw.fasta    # Input UCD draft consensus segments (L, M, S)
│   └── sham_ucd_coverage_stats.txt # samtools coverage + depth summary against OZ541464.1-OZ541466.1
├── envs/
│   ├── env_phylo.yaml              # MAFFT, trimAl, IQ-TREE 2, Biopython, matplotlib
│   └── env_ggtree.yaml             # R, ggtree, treeio, ape, phangorn, patchwork, svglite
└── scripts/
    ├── 01_process_shamonda_drafts.py   # Header/strand cleanup, N-tract mapping & frame-safe translation
    ├── 02_fetch_simbu_refs.py          # Caches ICTV RefSeq & 2026 European GenBank records (offline reuse)
    ├── 03_align_and_trim.py            # MAFFT L-INS-i + --add --keeplength, trimAl & ICTV L/M demarcation
    ├── 04_run_iqtree_and_summary.py    # IQ-TREE 2 (-m MFP -B 1000 -alrt 1000) + SH-aLRT/UFB summary
    ├── 05_infer_nj_and_plot_ggtree.R   # 1,000-bootstrap BIONJ, RF concordance & ggtree Figs 1-4
    └── 06_plot_qc_and_diagnostics.py   # Genome callable-tract map, %ID heatmap & SNP matrix (Figs 5-6)
```

## Quick Start on UCD Sonic

```bash
git clone git@github.com:ahfitzpa/shamonda_ireland.git
cd shamonda_ireland
sbatch submit_sonic.sh
```

> **Note for Sonic compute nodes:** If compute nodes lack outbound HTTPS access to NCBI, pre-populate the GenBank cache once on a login node before `sbatch`:
> ```bash
> snakemake -s Snakefile --cores 2 --use-conda --conda-prefix .snakemake/conda results/phylo/isolates_metadata.tsv
> sbatch submit_sonic.sh
> ```

## Key Outputs

- **QC & Demarcation Tables (`results/`)**
  - `results/qc/draft_segment_qc.tsv` — Callable bases, `N`-masked dropout tracts, strand normalisation (`Sham_UCD_Draft_M` auto-converted from vRNA to cRNA), frame-indel audit, and QC pass/fail status.
  - `results/demarcation/ictv_demarcation_and_reassortment.tsv` — Primary **L-segment** ICTV species/clade assignment + **L-vs-M** reassortment call against ICTV RefSeqs (`NC_018463.1` Shamonda, `NC_043583.1` Schmallenberg, `NC_018461.1` Sathuperi).
  - `results/phylo/phylo_summary_all.tsv` & `nj_summary_and_concordance.tsv` — IQ-TREE 2 models, `SH-aLRT >= 90 & UFB >= 70` supported node counts, and ML-vs-BIONJ Robinson-Foulds concordance.
- **Publication Figures (`figures/`, exported as `.pdf`, `.svg`, and 300-dpi `.png`)**
  - `fig1_per_segment_ml_ggtree.*` — Per-segment ML phylograms (**L** primary, **M**, **S**) with host & `%ID` strips.
  - `fig2_reassortment_and_ml_nj_tanglegrams.*` — **L-vs-M reassortment tanglegram** (highlighting Schmallenberg's L/M clade jump vs UCD's concordant Shamonda placement) + **ML-vs-NJ tanglegram**.
  - `fig3_circular_simbu_clade_ggtree.*` — Circular Simbu serogroup amino-acid phylogeny (`LM_concat`).
  - `fig4_shamonda_eu2026_subtree_zoom.*` — Outbreak zoom subtree of Shamonda isolates rooted on `Ib-An-5550` (1965).
  - `fig5_genome_coverage_and_identity.*` — To-scale L/M/S domain & callable-tract coverage map + pairwise `%ID` heatmap.
  - `fig6_diagnostic_polymorphisms.*` — Callable SNP matrix across Shamonda isolates.
