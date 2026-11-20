#!/usr/bin/env python3
"""Step 4: Maximum-Likelihood phylogenetic inference with IQ-TREE 2 + named support summaries.

Directly implements the IQ-TREE 2 conventions from ahfitzpa/conifer_pest_virome
(rules/09.phylogenetics.smk, scripts/phylo_support.py, scripts/phylo_summary.py):
  - ModelFinder (`-m MFP`), 1,000 Ultrafast Bootstrap (`-B 1000`), and
    1,000 SH-aLRT (`-alrt 1000`) replicates
  - Partitioned edge-linked ML model (`-p partitions.{mol}.nex`) for `LM_concat`
  - Explicit outgroup rooting (`-o BUNV_UG_RefSeq`)
  - Named support & model audit tables (`support.{mol}.tsv`, `phylo_summary_all.tsv`)
    using the `SH-aLRT >= 90 and UFB >= 70` node-support criterion.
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
    "model": r"(?:Best-fit model|Model of evolution):\s*(\S+)",
    "n_sites": r"Input data:\s*\d+\s+sequences\s+with\s+(\d+)\s+",
    "n_taxa": r"Input data:\s*(\d+)\s+sequences",
    "log_likelihood": r"Log-likelihood of the tree:\s*([-0-9.]+)",
    "aic": r"Akaike information criterion \(AIC\) score:\s*([-0-9.]+)",
    "bic": r"Bayesian information criterion \(BIC\) score:\s*([-0-9.]+)",
    "elapsed_seconds": r"Total wall-clock time used:\s*([0-9.]+)",
}


def find_iqtree_bin() -> str:
    for candidate in ("iqtree2", "iqtree"):
        path = shutil.which(candidate)
        if path:
            return path
    raise FileNotFoundError("Neither 'iqtree2' nor 'iqtree' found on PATH.")


def parse_iqtree_report(iqtree_path: Path, out_tsv: Path) -> dict[str, str]:
    txt = iqtree_path.read_text(encoding="utf-8", errors="ignore")
    metrics = {}
    rows = []
    for key, pat in IQ_PATTERNS.items():
        m = re.search(pat, txt, re.M | re.I)
        val = m.group(1) if m else "NA"
        metrics[key] = val
        rows.append({"metric": key, "value": val})
    with open(out_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=["metric", "value"], delimiter="\t")
        w.writeheader()
        w.writerows(rows)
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
    n_internal = 0
    n_supported = 0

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
        "support_criterion": f"SH-aLRT>={min_alrt:g} and UFB>={min_ufb:g}",
        "rooting": f"outgroup ({outgroup})",
        "treefile": str(tree_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    pcfg = cfg["phylogenetics"]
    phylo_dir = workdir / "results" / "phylo"
    iq_bin = find_iqtree_bin()

    ufb = int(pcfg.get("ufb_replicates", 1000))
    alrt = int(pcfg.get("alrt_replicates", 1000))
    min_ufb = float(pcfg.get("min_ufb", 70))
    min_alrt = float(pcfg.get("min_alrt", 90))
    outgroup = "BUNV_UG_RefSeq"

    datasets = ["L", "M", "S", "S_window", "LM_concat"]
    summaries = []

    for ds in datasets:
        ds_dir = phylo_dir / ds
        if not ds_dir.exists():
            continue
        for mol in ["nt", "aa"]:
            aln = ds_dir / f"aln.trimmed.{mol}.fasta"
            if not aln.exists():
                continue
            prefix = ds_dir / f"iqtree_{mol}"
            part_nex = ds_dir / f"partitions.{mol}.nex"
            seqtype = "DNA" if mol == "nt" else "AA"

            cmd = [
                iq_bin,
                "-s", str(aln),
                "-st", seqtype,
                "-m", str(pcfg.get("iqtree_model", "MFP")),
                "-B", str(ufb),
                "-alrt", str(alrt),
                "-o", outgroup,
                "-T", str(args.threads),
                "-redo",
                "-pre", str(prefix),
            ]
            if part_nex.exists():
                cmd.extend(["-p", str(part_nex)])

            log_path = ds_dir / f"iqtree_{mol}.run.log"
            with open(log_path, "w", encoding="utf-8") as log_fh:
                subprocess.run(cmd, stdout=log_fh, stderr=subprocess.STDOUT, check=True)

            tree_out = ds_dir / f"ml_tree.{mol}.newick"
            shutil.copyfile(str(prefix) + ".treefile", tree_out)

            metrics = parse_iqtree_report(
                Path(str(prefix) + ".iqtree"),
                ds_dir / f"support.{mol}.tsv",
            )
            row = summarise_tree(
                dataset=ds,
                moltype=mol,
                tree_path=tree_out,
                metrics=metrics,
                min_alrt=min_alrt,
                min_ufb=min_ufb,
                outgroup=outgroup,
            )
            summaries.append(row)
            print(
                f"[IQ-TREE2] {ds:9s} ({mol.upper()}): model={row['best_model']}, "
                f"sites={row['n_sites']}, lnL={row['log_likelihood']}, "
                f"supported={row['n_supported_nodes']}/{row['n_internal_labelled']}",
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
