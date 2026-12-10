import hashlib
import json
import re

# =============================================================================
# Shamonda Virus Ireland 2026: Two-Tier Tripartite Phylogenetic Workflow
#
#   1. process_irish_genomes   QC & primary CDS/AA extraction for query isolates
#   2. prepare_datasets        Build Tier 1 (Broad Simbu) & Tier 2 (High-Res EU-2026)
#   3. align_and_trim          MAFFT + trimAl (Tier 1) / gap-filtered NT + LMS (Tier 2)
#   4. iqtree_ml               IQ-TREE 2 (-m MFP -B 1000 -alrt 1000) across both tiers
#   5. plot_phylogenies        ggtree Fig 1 (Simbu L/M/S) & Fig 2 (EU-2026 LMS + zoom)
#   6. plot_map_and_snps       Fig 3 (Europe map + SHAV-EU2 SNP matrix + AA subs)
#
# Resource note: UCD Sonic's `shared` partition schedules on cores only and
# rejects SLURM `--mem` requests outright. Rules therefore declare `mem_gb`
# for local Snakemake bookkeeping only (not `mem_mb`), while `submit_sonic.sh`
# passes `--default-resources ... mem_mb=0` so the SLURM executor omits `--mem`.
# =============================================================================

configfile: "configs/shamonda_phylo.yaml"

CONFIG_FILE = workflow.configfiles[-1] if workflow.configfiles else "configs/shamonda_phylo.yaml"
SAMPLES = [
    re.sub(r"[^A-Za-z0-9._-]+", "_", str(s["sample_id"]).strip()).strip("_") or "NA"
    for s in config["samples"]
]
SAMPLE_FASTAS = [s["fasta"] for s in config["samples"]]

PANEL_HASH = hashlib.md5(
    json.dumps(
        {
            "samples": config.get("samples", []),
            "reference_panel": config.get("reference_panel", []),
            "tier1_eu2026_representatives": config.get("tier1_eu2026_representatives", []),
        },
        sort_keys=True,
    ).encode("utf-8")
).hexdigest()[:12]

SEGMENTS = ["L", "M", "S"]
TIER1_DS = ["tier1_L", "tier1_M", "tier1_S"]
TIER2_DS = ["tier2_L", "tier2_M", "tier2_S", "tier2_LMS"]


rule all:
    input:
        "results/qc/irish_genome_qc.tsv",
        "results/demarcation/pairwise_identity_all_segments.tsv",
        "results/demarcation/ictv_demarcation_summary.tsv",
        "results/diagnostics/eu2026_pairwise_snps.tsv",
        "results/diagnostics/irish_aa_substitutions.tsv",
        "results/phylo/phylo_summary_all.tsv",
        "figures/fig1_simbu_species_and_segments.png",
        "figures/fig1_simbu_species_and_segments.eps",
        "figures/fig2_eu2026_highres_phylogeny.png",
        "figures/fig2_eu2026_highres_phylogeny.eps",
        "figures/fig3_europe_map_and_snps.png",
        "figures/fig3_europe_map_and_snps.eps",


rule process_irish_genomes:
    input:
        fastas = SAMPLE_FASTAS,
        cfg    = CONFIG_FILE,
    output:
        qc     = "results/qc/irish_genome_qc.tsv",
        cds_nt = expand("results/processed/{sample}_{seg}.cds.nt.fasta", sample=SAMPLES, seg=SEGMENTS),
        aa     = expand("results/processed/{sample}_{seg}.aa.fasta", sample=SAMPLES, seg=SEGMENTS),
    log:
        "logs/01_process_irish_genomes.log"
    benchmark:
        "benchmarks/01_process_irish_genomes.tsv"
    threads: 1
    resources:
        mem_gb = 4,
        runtime = 30,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/}}python3" scripts/01_process_irish_genomes.py \
            --config {input.cfg} --workdir . > {log} 2>&1
        """


rule prepare_datasets:
    input:
        qc     = "results/qc/irish_genome_qc.tsv",
        cds_nt = expand("results/processed/{sample}_{seg}.cds.nt.fasta", sample=SAMPLES, seg=SEGMENTS),
        aa     = expand("results/processed/{sample}_{seg}.aa.fasta", sample=SAMPLES, seg=SEGMENTS),
        cfg    = CONFIG_FILE,
    output:
        iso_meta = "results/phylo/isolates_metadata.tsv",
        all_nt   = expand("results/phylo/all_{seg}/combined.cds.nt.fasta", seg=SEGMENTS),
        all_aa   = expand("results/phylo/all_{seg}/combined.aa.fasta", seg=SEGMENTS),
        all_meta = expand("results/phylo/all_{seg}/taxa_metadata.tsv", seg=SEGMENTS),
        t1_aa    = expand("results/phylo/{ds}/combined.aa.fasta", ds=TIER1_DS),
        t1_meta  = expand("results/phylo/{ds}/taxa_metadata.tsv", ds=TIER1_DS),
        t2_nt    = expand("results/phylo/tier2_{seg}/combined.cds.nt.fasta", seg=SEGMENTS),
        t2_meta  = expand("results/phylo/tier2_{seg}/taxa_metadata.tsv", seg=SEGMENTS),
    params:
        panel_hash = PANEL_HASH,
    log:
        "logs/02_prepare_datasets.log"
    benchmark:
        "benchmarks/02_prepare_datasets.tsv"
    threads: 1
    resources:
        mem_gb = 4,
        runtime = 45,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/}}python3" scripts/02_prepare_datasets.py \
            --config {input.cfg} --workdir . > {log} 2>&1
        """


rule align_and_trim:
    input:
        iso_meta = "results/phylo/isolates_metadata.tsv",
        all_nt   = expand("results/phylo/all_{seg}/combined.cds.nt.fasta", seg=SEGMENTS),
        all_aa   = expand("results/phylo/all_{seg}/combined.aa.fasta", seg=SEGMENTS),
        t1_aa    = expand("results/phylo/{ds}/combined.aa.fasta", ds=TIER1_DS),
        t2_nt    = expand("results/phylo/tier2_{seg}/combined.cds.nt.fasta", seg=SEGMENTS),
        cfg      = CONFIG_FILE,
    output:
        t1_trimmed  = expand("results/phylo/{ds}/aln.trimmed.aa.fasta", ds=TIER1_DS),
        t2_trimmed  = expand("results/phylo/{ds}/aln.trimmed.nt.fasta", ds=TIER2_DS),
        t2_part     = "results/phylo/tier2_LMS/partitions.nt.nex",
        pairwise    = "results/demarcation/pairwise_identity_all_segments.tsv",
        ictv_report = "results/demarcation/ictv_demarcation_summary.tsv",
        eu2_snps    = "results/diagnostics/eu2026_pairwise_snps.tsv",
        aa_subs     = "results/diagnostics/irish_aa_substitutions.tsv",
    log:
        "logs/03_align_and_trim.log"
    benchmark:
        "benchmarks/03_align_and_trim.tsv"
    threads: 4
    resources:
        mem_gb = 16,
        runtime = 90,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        mkdir -p tmp
        export TMPDIR="$PWD/tmp"
        "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/}}python3" scripts/03_align_and_trim.py \
            --config {input.cfg} --workdir . --threads {threads} > {log} 2>&1
        """


rule iqtree_ml:
    input:
        t1_trimmed = expand("results/phylo/{ds}/aln.trimmed.aa.fasta", ds=TIER1_DS),
        t2_trimmed = expand("results/phylo/{ds}/aln.trimmed.nt.fasta", ds=TIER2_DS),
        t2_part    = "results/phylo/tier2_LMS/partitions.nt.nex",
        cfg        = CONFIG_FILE,
    output:
        t1_trees = expand("results/phylo/{ds}/ml_tree.aa.newick", ds=TIER1_DS),
        t2_trees = expand("results/phylo/{ds}/ml_tree.nt.newick", ds=TIER2_DS),
        summary  = "results/phylo/phylo_summary_all.tsv",
    log:
        "logs/04_iqtree_ml.log"
    benchmark:
        "benchmarks/04_iqtree_ml.tsv"
    threads: 8
    resources:
        mem_gb = 16,
        runtime = 240,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        mkdir -p tmp
        export TMPDIR="$PWD/tmp"
        "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/}}python3" scripts/04_run_iqtree_and_summary.py \
            --config {input.cfg} --workdir . --threads {threads} > {log} 2>&1
        """


rule plot_phylogenies:
    input:
        t1_trees = expand("results/phylo/{ds}/ml_tree.aa.newick", ds=TIER1_DS),
        t2_trees = expand("results/phylo/{ds}/ml_tree.nt.newick", ds=TIER2_DS),
        iso_meta = "results/phylo/isolates_metadata.tsv",
        pairwise = "results/demarcation/pairwise_identity_all_segments.tsv",
        eu2_snps = "results/diagnostics/eu2026_pairwise_snps.tsv",
    output:
        fig1_png = "figures/fig1_simbu_species_and_segments.png",
        fig1_eps = "figures/fig1_simbu_species_and_segments.eps",
        fig2_png = "figures/fig2_eu2026_highres_phylogeny.png",
        fig2_eps = "figures/fig2_eu2026_highres_phylogeny.eps",
    log:
        "logs/05_plot_phylogenies.log"
    benchmark:
        "benchmarks/05_plot_phylogenies.tsv"
    threads: 2
    resources:
        mem_gb = 8,
        runtime = 60,
    conda:
        "envs/env_ggtree.yaml"
    shell:
        """
        mkdir -p tmp
        export TMPDIR="$PWD/tmp"
        "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/}}Rscript" scripts/05_plot_phylogenies.R . > {log} 2>&1
        """


rule plot_map_and_snps:
    input:
        geojson  = "data/europe_countries_50m.geojson",
        iso_meta = "results/phylo/isolates_metadata.tsv",
        eu2_snps = "results/diagnostics/eu2026_pairwise_snps.tsv",
        aa_subs  = "results/diagnostics/irish_aa_substitutions.tsv",
    output:
        fig3_png = "figures/fig3_europe_map_and_snps.png",
        fig3_eps = "figures/fig3_europe_map_and_snps.eps",
    log:
        "logs/06_plot_map_and_snps.log"
    benchmark:
        "benchmarks/06_plot_map_and_snps.tsv"
    threads: 1
    resources:
        mem_gb = 4,
        runtime = 30,
    conda:
        "envs/env_phylo.yaml"
    shell:
        """
        "${{CONDA_PREFIX:+$CONDA_PREFIX/bin/}}python3" scripts/06_plot_map_and_snps.py \
            --workdir . > {log} 2>&1
        """
