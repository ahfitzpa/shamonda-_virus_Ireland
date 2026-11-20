import os
import yaml

# =============================================================================
# shamonda_ireland: Tripartite Phylogenetic & ICTV L-Segment Demarcation Workflow
#
# Modelled on ahfitzpa/conifer_pest_virome (Phase 3):
#   1. process_drafts       QC, callable-tract mapping, anchor frame projection
#   2. fetch_simbu_refs     Cache ICTV RefSeq & GenBank L/M/S genomes
#   3. align_and_trim       MAFFT L-INS-i + --add --keeplength, trimAl, ICTV L call
#   4. iqtree_ml            IQ-TREE 2 (-m MFP -B 1000 -alrt 1000) + support tables
#   5. nj_and_ggtree_plots  R BIONJ (1,000 bootstraps), RF concordance, ggtree Figs 1-4
#   6. companion_qc_plots   Genome coverage map + %ID heatmap + diagnostic SNPs (Figs 5-6)
# =============================================================================

CONFIG_FILE = "configs/shamonda_phylo.yaml"
with open(CONFIG_FILE, encoding="utf-8") as fh:
    config = yaml.safe_load(fh)

TMPDIR = os.path.join(os.getcwd(), "tmp")
os.makedirs(TMPDIR, exist_ok=True)
os.environ["TMPDIR"] = TMPDIR

SEGMENTS = ["L", "M", "S"]
DATASETS = ["L", "M", "S", "S_window", "LM_concat"]


rule all:
    input:
        "results/qc/draft_segment_qc.tsv",
        "results/demarcation/pairwise_identity_all_segments.tsv",
        "results/demarcation/ictv_demarcation_and_reassortment.tsv",
        "results/phylo/phylo_summary_all.tsv",
        "results/phylo/nj_summary_and_concordance.tsv",
        "figures/fig1_per_segment_ml_ggtree.pdf",
        "figures/fig2_reassortment_and_ml_nj_tanglegrams.pdf",
        "figures/fig3_circular_simbu_clade_ggtree.pdf",
        "figures/fig4_shamonda_eu2026_subtree_zoom.pdf",
        "figures/fig5_genome_coverage_and_identity.pdf",
        "figures/fig6_diagnostic_polymorphisms.pdf",


rule process_drafts:
    input:
        fasta = config["sample"]["draft_fasta"],
        cov   = config["sample"]["coverage_stats"],
        cfg   = CONFIG_FILE,
    output:
        std_fa = "results/processed/sham_ucd_standardized.fasta",
        qc     = "results/qc/draft_segment_qc.tsv",
        tracts = "results/qc/callable_tracts.tsv",
        vars   = "results/qc/anchor_variants.tsv",
        cds_nt = expand("results/processed/sham_ucd_{seg}.cds.nt.fasta", seg=SEGMENTS),
        aa     = expand("results/processed/sham_ucd_{seg}.aa.fasta", seg=SEGMENTS),
    benchmark:
        "benchmarks/01_process_drafts.tsv"
    threads: 1
    resources:
        mem_gb = 4,
        runtime = 30,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        python3 scripts/01_process_shamonda_drafts.py --config {input.cfg} --workdir .
        """


rule fetch_simbu_refs:
    input:
        qc  = "results/qc/draft_segment_qc.tsv",
        cfg = CONFIG_FILE,
    output:
        iso_meta = "results/phylo/isolates_metadata.tsv",
        nt       = expand("results/phylo/{seg}/combined.cds.nt.fasta", seg=SEGMENTS),
        aa       = expand("results/phylo/{seg}/combined.aa.fasta", seg=SEGMENTS),
        meta     = expand("results/phylo/{seg}/taxa_metadata.tsv", seg=SEGMENTS),
    benchmark:
        "benchmarks/02_fetch_simbu_refs.tsv"
    threads: 1
    resources:
        mem_gb = 4,
        runtime = 60,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        python3 scripts/02_fetch_simbu_refs.py --config {input.cfg} --workdir .
        """


rule align_and_trim:
    input:
        nt   = expand("results/phylo/{seg}/combined.cds.nt.fasta", seg=SEGMENTS),
        aa   = expand("results/phylo/{seg}/combined.aa.fasta", seg=SEGMENTS),
        meta = expand("results/phylo/{seg}/taxa_metadata.tsv", seg=SEGMENTS),
        cfg  = CONFIG_FILE,
    output:
        trimmed_nt  = expand("results/phylo/{ds}/aln.trimmed.nt.fasta", ds=DATASETS),
        trimmed_aa  = expand("results/phylo/{ds}/aln.trimmed.aa.fasta", ds=DATASETS),
        pairwise    = "results/demarcation/pairwise_identity_all_segments.tsv",
        ictv_report = "results/demarcation/ictv_demarcation_and_reassortment.tsv",
    benchmark:
        "benchmarks/03_align_and_trim.tsv"
    threads: 4
    resources:
        mem_gb = 16,
        runtime = 120,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        python3 scripts/03_align_and_trim.py --config {input.cfg} --workdir . --threads {threads}
        """


rule iqtree_ml:
    input:
        trimmed_nt = expand("results/phylo/{ds}/aln.trimmed.nt.fasta", ds=DATASETS),
        trimmed_aa = expand("results/phylo/{ds}/aln.trimmed.aa.fasta", ds=DATASETS),
        cfg        = CONFIG_FILE,
    output:
        ml_nt   = expand("results/phylo/{ds}/ml_tree.nt.newick", ds=DATASETS),
        ml_aa   = expand("results/phylo/{ds}/ml_tree.aa.newick", ds=DATASETS),
        summary = "results/phylo/phylo_summary_all.tsv",
    benchmark:
        "benchmarks/04_iqtree_ml.tsv"
    threads: 8
    resources:
        mem_gb = 16,
        runtime = 360,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        python3 scripts/04_run_iqtree_and_summary.py --config {input.cfg} --workdir . --threads {threads}
        """


rule nj_and_ggtree_plots:
    input:
        ml_nt    = expand("results/phylo/{ds}/ml_tree.nt.newick", ds=DATASETS),
        ml_aa    = expand("results/phylo/{ds}/ml_tree.aa.newick", ds=DATASETS),
        pairwise = "results/demarcation/pairwise_identity_all_segments.tsv",
    output:
        concordance = "results/phylo/nj_summary_and_concordance.tsv",
        fig1_pdf    = "figures/fig1_per_segment_ml_ggtree.pdf",
        fig1_png    = "figures/fig1_per_segment_ml_ggtree.png",
        fig2_pdf    = "figures/fig2_reassortment_and_ml_nj_tanglegrams.pdf",
        fig2_png    = "figures/fig2_reassortment_and_ml_nj_tanglegrams.png",
        fig3_pdf    = "figures/fig3_circular_simbu_clade_ggtree.pdf",
        fig3_png    = "figures/fig3_circular_simbu_clade_ggtree.png",
        fig4_pdf    = "figures/fig4_shamonda_eu2026_subtree_zoom.pdf",
        fig4_png    = "figures/fig4_shamonda_eu2026_subtree_zoom.png",
    params:
        n_boot = config["phylogenetics"].get("nj_bootstrap", 1000),
    benchmark:
        "benchmarks/05_nj_and_ggtree_plots.tsv"
    threads: 2
    resources:
        mem_gb = 8,
        runtime = 120,
    conda:
        "envs/env_ggtree.yaml"
    shell:
        """
        Rscript scripts/05_infer_nj_and_plot_ggtree.R . {params.n_boot}
        """


rule companion_qc_plots:
    input:
        qc       = "results/qc/draft_segment_qc.tsv",
        tracts   = "results/qc/callable_tracts.tsv",
        vars     = "results/qc/anchor_variants.tsv",
        pairwise = "results/demarcation/pairwise_identity_all_segments.tsv",
    output:
        fig5_pdf = "figures/fig5_genome_coverage_and_identity.pdf",
        fig5_png = "figures/fig5_genome_coverage_and_identity.png",
        fig6_pdf = "figures/fig6_diagnostic_polymorphisms.pdf",
        fig6_png = "figures/fig6_diagnostic_polymorphisms.png",
    benchmark:
        "benchmarks/06_companion_qc_plots.tsv"
    threads: 1
    resources:
        mem_gb = 4,
        runtime = 30,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        python3 scripts/06_plot_qc_and_diagnostics.py --workdir .
        """
