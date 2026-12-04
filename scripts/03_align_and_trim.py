#!/usr/bin/env python3
"""Step 3: Two-tier MAFFT alignments, trimming, LMS supermatrix, ICTV demarcation,
EU-2026 pairwise SNP matrix, and Irish non-synonymous amino acid substitution audit."""
from __future__ import annotations

import argparse
import csv
import shlex
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
import shamonda_utils as utils


def run_mafft(
    in_fa: Path,
    out_aln: Path,
    moltype: str,
    threads: int = 4,
    strategy: str = "--auto",
) -> None:
    extra = ["--anysymbol"] if moltype == "aa" else ["--nuc"]
    strategy_args = shlex.split(strategy) if strategy else ["--auto"]
    cmd = ["mafft", *strategy_args, "--thread", str(threads), *extra, str(in_fa)]
    tmp_aln = out_aln.with_suffix(out_aln.suffix + ".tmp")
    with open(tmp_aln, "w", encoding="utf-8") as out_fh, open(
        str(out_aln) + ".log", "w", encoding="utf-8"
    ) as log_fh:
        subprocess.run(cmd, stdout=out_fh, stderr=log_fh, check=True)
    recs = utils.read_fasta(tmp_aln)
    utils.write_records_fasta(out_aln, [(h, s.upper()) for h, s in recs])
    tmp_aln.unlink(missing_ok=True)


def run_trimal(in_aln: Path, out_trimmed: Path, strategy: str = "-automated1") -> None:
    trimal_bin = shutil.which("trimal")
    if trimal_bin:
        strat_args = shlex.split(strategy) if strategy else ["-automated1"]
        subprocess.run(
            [trimal_bin, *strat_args, "-in", str(in_aln), "-out", str(out_trimmed)],
            check=True,
        )
        return
    import pytrimal

    method = strategy.lstrip("-") if strategy else "automated1"
    recs = utils.read_fasta(in_aln)
    aln_obj = pytrimal.Alignment([r[0].encode("utf-8") for r in recs], [r[1] for r in recs])
    trimmed = pytrimal.AutomaticTrimmer(method).trim(aln_obj)
    utils.write_records_fasta(
        out_trimmed,
        [(n.decode("utf-8"), s) for n, s in zip(trimmed.names, trimmed.sequences, strict=True)],
    )


def light_gap_filter(in_aln: Path, out_aln: Path, max_gap_frac: float = 0.10) -> int:
    """For high-resolution Tier 2 EU-2026 NT alignments: keep columns with <=max_gap_frac gaps."""
    return utils.light_gap_filter(in_aln, out_aln, max_gap_frac=max_gap_frac)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    pcfg = cfg.get("phylogenetics", {})
    mafft_strategy = str(pcfg.get("mafft_strategy", "--auto"))
    trimal_strategy = str(pcfg.get("trimal_strategy", "-automated1"))
    max_gap_frac = float(pcfg.get("max_gap_frac_tier2", 0.10))
    ictv_aa_thresh = float(pcfg.get("ictv_rdrp_aa_threshold", 90.0))

    phylo_dir = workdir / "results" / "phylo"
    demarc_dir = workdir / "results" / "demarcation"
    diag_dir = workdir / "results" / "diagnostics"
    demarc_dir.mkdir(parents=True, exist_ok=True)
    diag_dir.mkdir(parents=True, exist_ok=True)

    query_ids = [utils.safe_id(s["sample_id"]) for s in cfg["samples"]]
    map_ref_id = utils.resolve_mapping_ref_id(cfg)

    iso_meta: dict[str, dict[str, str]] = {}
    with open(phylo_dir / "isolates_metadata.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            iso_meta[r["isolate_key"]] = r

    # 1. Full panel alignments (all_{L,M,S}) -> Pairwise ID, ICTV, AA substitutions
    pairwise_rows: list[dict[str, object]] = []
    aa_sub_rows: list[dict[str, object]] = []
    for seg in ("L", "M", "S"):
        seg_dir = phylo_dir / f"all_{seg}"
        nt_aln = seg_dir / "aln.nt.fasta"
        aa_aln = seg_dir / "aln.aa.fasta"
        run_mafft(seg_dir / "combined.cds.nt.fasta", nt_aln, "nt", args.threads, mafft_strategy)
        run_mafft(seg_dir / "combined.aa.fasta", aa_aln, "aa", args.threads, mafft_strategy)

        nt_map = dict(utils.read_fasta(nt_aln))
        aa_map = dict(utils.read_fasta(aa_aln))

        # Pairwise NT & AA identity for each query isolate vs all other isolates (incl. query-vs-query)
        for qid in query_ids:
            q_nt, q_aa = nt_map[qid], aa_map[qid]
            for tid, r_nt in nt_map.items():
                if tid == qid:
                    continue
                r_aa = aa_map[tid]
                nt_comp = [(a, b) for a, b in zip(q_nt, r_nt, strict=True) if a in "ACGT" and b in "ACGT"]
                nt_m = sum(1 for a, b in nt_comp if a == b)
                aa_comp = [(a, b) for a, b in zip(q_aa, r_aa, strict=True) if a not in "-X*" and b not in "-X*"]
                aa_m = sum(1 for a, b in aa_comp if a == b)
                m = iso_meta.get(tid, {})
                pairwise_rows.append({
                    "segment": seg,
                    "query": qid,
                    "reference_id": tid,
                    "virus": m.get("virus", "NA"),
                    "clade_group": m.get("clade_group", "NA"),
                    "country": m.get("country", "NA"),
                    "year": m.get("year", "NA"),
                    "nt_compared_sites": len(nt_comp),
                    "nt_snps": len(nt_comp) - nt_m,
                    "nt_identity_pct": round(100.0 * nt_m / len(nt_comp), 3) if nt_comp else 0.0,
                    "aa_compared_sites": len(aa_comp),
                    "aa_substitutions": len(aa_comp) - aa_m,
                    "aa_identity_pct": round(100.0 * aa_m / len(aa_comp), 3) if aa_comp else 0.0,
                })

        # Non-synonymous AA substitutions in query isolates vs SHAV-EU2 consensus & mapping ref
        eu2_ids = [
            k for k, m in iso_meta.items() if m.get("clade_group") == "SHAV-EU2 (Europe 2026)"
        ]
        ref_aa = aa_map[map_ref_id]
        ref_pos = 0
        for aln_idx, r_c in enumerate(ref_aa):
            if r_c == "-":
                continue
            ref_pos += 1
            eu2_chars = [aa_map[t][aln_idx] for t in eu2_ids if aa_map[t][aln_idx] not in "-X*"]
            if not eu2_chars:
                continue
            eu2_cons, _ = Counter(eu2_chars).most_common(1)[0]
            ie_states = {qid: aa_map[qid][aln_idx] for qid in query_ids}
            valid_ie = {c for c in ie_states.values() if c not in "-X*"}
            if not valid_ie:
                continue
            if any(c != eu2_cons for c in valid_ie) or len(valid_ie) > 1:
                eu2_alt_count = sum(1 for c in eu2_chars if c != eu2_cons)
                diff_ies = [
                    q for q in query_ids if ie_states[q] not in "-X*" and ie_states[q] != eu2_cons
                ]
                if len(diff_ies) == len(query_ids):
                    category = f"Shared by all {len(query_ids)} Irish isolates"
                elif len(diff_ies) >= 2:
                    category = f"Shared by {'+'.join(diff_ies)}"
                elif len(diff_ies) == 1:
                    category = f"Unique to {diff_ies[0]}"
                else:
                    category = "Polymorphic"
                row: dict[str, object] = {
                    "segment": seg,
                    "aa_pos_ref": ref_pos,
                    "eu2_consensus": eu2_cons,
                    "mapping_ref_DE": r_c,
                }
                for qid in query_ids:
                    row[qid] = ie_states.get(qid, "-")
                row["eu2_non_consensus_n"] = eu2_alt_count
                row["eu2_total_n"] = len(eu2_chars)
                row["category"] = category
                aa_sub_rows.append(row)

    pairwise_rows.sort(
        key=lambda x: (str(x["segment"]), str(x["query"]), -float(str(x["nt_identity_pct"])))
    )
    utils.write_tsv(demarc_dir / "pairwise_identity_all_segments.tsv", pairwise_rows)
    utils.write_tsv(
        diag_dir / "irish_aa_substitutions.tsv",
        aa_sub_rows,
        fieldnames=[
            "segment",
            "aa_pos_ref",
            "eu2_consensus",
            "mapping_ref_DE",
            *query_ids,
            "eu2_non_consensus_n",
            "eu2_total_n",
            "category",
        ],
    )

    # ICTV L-segment RdRp demarcation summary
    ictv_rows: list[dict[str, object]] = []
    for qid in query_ids:
        for seg in ("L", "M", "S"):
            sub = [
                r for r in pairwise_rows
                if r["query"] == qid and r["segment"] == seg and r["reference_id"] not in query_ids
            ]
            top = sub[0]
            top_aa = max(
                sub,
                key=lambda r: (float(str(r["aa_identity_pct"])), float(str(r["nt_identity_pct"]))),
            )
            eu1_top = next((r for r in sub if r["clade_group"] == "SHAV-EU1 (Europe 2026)"), None)
            sbv_top = next((r for r in sub if r["clade_group"] == "Schmallenberg virus"), None)
            ictv_rows.append({
                "sample_id": qid,
                "segment": seg,
                "top_hit_id": top["reference_id"],
                "top_hit_clade": top["clade_group"],
                "top_hit_country": top["country"],
                "top_nt_id_pct": top["nt_identity_pct"],
                "top_nt_snps": top["nt_snps"],
                "top_aa_id_pct": top_aa["aa_identity_pct"],
                "top_aa_subs": top_aa["aa_substitutions"],
                "best_eu1_nt_id_pct": eu1_top["nt_identity_pct"] if eu1_top else "NA",
                "best_sbv_nt_id_pct": sbv_top["nt_identity_pct"] if sbv_top else "NA",
                "ictv_species_call": utils.classify_ictv_species(
                    seg, top, top_aa, aa_threshold=ictv_aa_thresh
                ),
            })
    utils.write_tsv(demarc_dir / "ictv_demarcation_summary.tsv", ictv_rows)

    # 2. Tier 1 (Broad Simbu AA): MAFFT + trimAl
    for seg in ("L", "M", "S"):
        d = phylo_dir / f"tier1_{seg}"
        run_mafft(d / "combined.aa.fasta", d / "aln.aa.fasta", "aa", args.threads, mafft_strategy)
        run_trimal(d / "aln.aa.fasta", d / "aln.trimmed.aa.fasta", trimal_strategy)

    # 3. Tier 2 (High-Resolution EU-2026 + Historical SHAV NT): MAFFT + gap filter + LMS_concat
    t2_seqs: dict[str, dict[str, str]] = {}
    t2_lens: dict[str, int] = {}
    taxon_order: list[str] = []
    for seg in ("L", "M", "S"):
        d = phylo_dir / f"tier2_{seg}"
        run_mafft(
            d / "combined.cds.nt.fasta", d / "aln.nt.fasta", "nt", args.threads, mafft_strategy
        )
        kept_len = light_gap_filter(
            d / "aln.nt.fasta", d / "aln.trimmed.nt.fasta", max_gap_frac=max_gap_frac
        )
        recs = utils.read_fasta(d / "aln.trimmed.nt.fasta")
        if not taxon_order:
            taxon_order = [h for h, _ in recs]
        t2_seqs[seg] = dict(recs)
        t2_lens[seg] = kept_len
        print(
            f"  [Tier 2] tier2_{seg}: {len(recs)} taxa, {kept_len} nt sites retained",
            file=sys.stderr,
        )

    # Build Tier 2 concatenated L+M+S supermatrix + NEXUS partition file
    lms_dir = phylo_dir / "tier2_LMS"
    lms_dir.mkdir(parents=True, exist_ok=True)
    concat_recs = [
        (t, t2_seqs["L"][t] + t2_seqs["M"][t] + t2_seqs["S"][t])
        for t in taxon_order
    ]
    utils.write_records_fasta(lms_dir / "aln.trimmed.nt.fasta", concat_recs)
    l_end = t2_lens["L"]
    m_start, m_end = l_end + 1, l_end + t2_lens["M"]
    s_start, s_end = m_end + 1, m_end + t2_lens["S"]
    part_nex = (
        "#nexus\n"
        "begin sets;\n"
        f"    charset L = 1-{l_end};\n"
        f"    charset M = {m_start}-{m_end};\n"
        f"    charset S = {s_start}-{s_end};\n"
        "end;\n"
    )
    (lms_dir / "partitions.nt.nex").write_text(part_nex, encoding="utf-8")

    # All-vs-all pairwise SNP matrix across query + 2026 European isolates (L, M, S, total LMS)
    eu2026_taxa = [
        t for t in taxon_order
        if iso_meta.get(t, {}).get("status_group") == "Query"
        or iso_meta.get(t, {}).get("clade_group") in {
            "SHAV-EU2 (Europe 2026)",
            "SHAV-EU1 (Europe 2026)",
        }
    ]
    snp_rows: list[dict[str, object]] = []
    for t1 in eu2026_taxa:
        for t2 in eu2026_taxa:
            snps: dict[str, int] = {}
            comp: dict[str, int] = {}
            for seg in ("L", "M", "S"):
                s1, s2 = t2_seqs[seg][t1], t2_seqs[seg][t2]
                pairs = [(a, b) for a, b in zip(s1, s2, strict=True) if a in "ACGT" and b in "ACGT"]
                comp[seg] = len(pairs)
                snps[seg] = sum(1 for a, b in pairs if a != b)
            tot_snps = snps["L"] + snps["M"] + snps["S"]
            tot_comp = comp["L"] + comp["M"] + comp["S"]
            snp_rows.append({
                "taxon_a": t1,
                "taxon_b": t2,
                "clade_a": iso_meta[t1]["clade_group"],
                "clade_b": iso_meta[t2]["clade_group"],
                "country_a": iso_meta[t1]["country"],
                "country_b": iso_meta[t2]["country"],
                "snps_L": snps["L"],
                "snps_M": snps["M"],
                "snps_S": snps["S"],
                "snps_LMS": tot_snps,
                "compared_nt_LMS": tot_comp,
                "nt_identity_LMS_pct": round(100.0 * (1.0 - tot_snps / tot_comp), 3) if tot_comp else 0.0,
            })
    utils.write_tsv(diag_dir / "eu2026_pairwise_snps.tsv", snp_rows)
    print(
        f"Wrote EU-2026 pairwise SNP matrix ({len(eu2026_taxa)}x{len(eu2026_taxa)})",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
