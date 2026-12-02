#!/usr/bin/env python3
"""Step 4: Two-tier Maximum-Likelihood phylogenetic inference with IQ-TREE 2.

  - Tier 1 (tier1_L, tier1_M, tier1_S; AA): rooted on BUNV_UG_RefSeq
  - Tier 2 (tier2_L, tier2_M, tier2_S, tier2_LMS; NT): rooted on SHAV_NG_IbAn5550
    (with edge-linked L/M/S partition model on tier2_LMS)
"""
from __future__ import annotations

import argparse
import csv
import re
import shutil
import subprocess
import sys
from pathlib import Path

import yaml
from Bio import Phylo

IQ_PATTERNS = {
    "model": r"(?:Best-fit model(?:\s+according\s+to\s+\w+)?|Model of evolution):\s*(\S+)",
    "n_sites": r"Input data:\s*\d+\s+sequences\s+with\s+(\d+)\s+",
    "n_taxa": r"Input data:\s*(\d+)\s+sequences",
    "log_likelihood": r"Log-likelihood of the tree:\s*([-0-9.]+)",
    "bic": r"Bayesian information criterion \(BIC\) score:\s*([-0-9.]+)",
    "elapsed_seconds": r"Total wall-clock time used:\s*([0-9.]+)",
}

JOBS = [
    ("tier1_L", "aa", "BUNV_UG_RefSeq"),
    ("tier1_M", "aa", "BUNV_UG_RefSeq"),
    ("tier1_S", "aa", "BUNV_UG_RefSeq"),
    ("tier2_L", "nt", "SHAV_NG_IbAn5550"),
    ("tier2_M", "nt", "SHAV_NG_IbAn5550"),
    ("tier2_S", "nt", "SHAV_NG_IbAn5550"),
    ("tier2_LMS", "nt", "SHAV_NG_IbAn5550"),
]


def find_iqtree_bin() -> str:
    for candidate in ("iqtree2", "iqtree"):
        path = shutil.which(candidate)
        if path:
            return path
    raise FileNotFoundError("Neither 'iqtree2' nor 'iqtree' found on PATH.")


def parse_iqtree_report(iqtree_path: Path) -> dict[str, str]:
    txt = iqtree_path.read_text(encoding="utf-8", errors="ignore")
    metrics = {}
    for key, pat in IQ_PATTERNS.items():
        m = re.search(pat, txt, re.M | re.I)
        metrics[key] = m.group(1) if m else "NA"
    return metrics


def summarise_tree(
    dataset: str,
    moltype: str,
    tree_path: Path,
    metrics: dict[str, str],
    min_alrt: float,
    min_ufb: float,
    outgroup: str,
) -> dict[str, object]:
    tree = Phylo.read(str(tree_path), "newick")
    tips = [t.name for t in tree.find_clades(terminal=True) if t.name]
    n_internal, n_supported = 0, 0
    for clade in tree.find_clades():
        if clade.is_terminal() or not clade.name:
            continue
        parts = clade.name.split("/")
        if len(parts) != 2:
            continue
        try:
            alrt, ufb = float(parts[0]), float(parts[1])
        except ValueError:
            continue
        n_internal += 1
        if alrt >= min_alrt and ufb >= min_ufb:
            n_supported += 1

    return {
        "dataset": dataset,
        "moltype": moltype,
        "n_taxa": len(tips),
        "n_sites": metrics.get("n_sites", "NA"),
        "best_model": metrics.get("model", "NA"),
        "log_likelihood": metrics.get("log_likelihood", "NA"),
        "bic": metrics.get("bic", "NA"),
        "n_internal_labelled": n_internal,
        "n_supported_nodes": n_supported,
        "supported_pct": round(100.0 * n_supported / n_internal, 1) if n_internal else 0.0,
        "rooting": f"outgroup ({outgroup})",
        "treefile": str(tree_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    pcfg = cfg["phylogenetics"]
    phylo_dir = workdir / "results" / "phylo"
    iq_bin = find_iqtree_bin()

    ufb = int(pcfg.get("ufb_replicates", 1000))
    ufb_max_iter = int(pcfg.get("ufb_max_iter", 250))
    alrt = int(pcfg.get("alrt_replicates", 1000))
    min_ufb = float(pcfg.get("min_ufb", 70))
    min_alrt = float(pcfg.get("min_alrt", 90))

    summaries = []
    for ds, mol, outgroup in JOBS:
        ds_dir = phylo_dir / ds
        aln = ds_dir / f"aln.trimmed.{mol}.fasta"
        prefix = ds_dir / f"iqtree_{mol}"
        tree_out = ds_dir / f"ml_tree.{mol}.newick"
        part_nex = ds_dir / f"partitions.{mol}.nex"
        seqtype = "DNA" if mol == "nt" else "AA"

        cmd = [
            iq_bin,
            "-s", str(aln),
            "-st", seqtype,
            "-m", str(pcfg.get("iqtree_model", "MFP")),
            "-B", str(ufb),
            "--nmax", str(ufb_max_iter),
            "-alrt", str(alrt),
            "-o", outgroup,
            "-T", str(args.threads),
            "-pre", str(prefix),
            "-redo",
        ]
        if part_nex.exists():
            cmd.extend(["-p", str(part_nex)])

        with open(ds_dir / f"iqtree_{mol}.run.log", "w", encoding="utf-8") as log_fh:
            subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT, check=True)

        shutil.copyfile(str(prefix) + ".treefile", tree_out)
        metrics = parse_iqtree_report(Path(str(prefix) + ".iqtree"))
        row = summarise_tree(ds, mol, tree_out, metrics, min_alrt, min_ufb, outgroup)
        summaries.append(row)
        print(
            f"[IQ-TREE2] {ds:10s} ({mol.upper()}): model={row['best_model']}, "
            f"sites={row['n_sites']}, supported={row['n_supported_nodes']}/{row['n_internal_labelled']}",
            file=sys.stderr,
        )

    summary_tsv = phylo_dir / "phylo_summary_all.tsv"
    with open(summary_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summaries[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(summaries)
    return 0


if __name__ == "__main__":
    sys.exit(main())
