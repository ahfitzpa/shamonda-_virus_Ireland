#!/usr/bin/env python3
"""Step 3: Two-tier MAFFT alignments, trimming, LMS supermatrix, ICTV demarcation,
EU-2026 pairwise SNP matrix, and Irish non-synonymous amino acid substitution audit."""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import yaml


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    hdr, chunks = None, []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    records.append((hdr, "".join(chunks).upper()))
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(chunks).upper()))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")


def write_tsv(path: Path, rows: list[dict[str, object]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and not fieldnames:
        return
    cols = fieldnames or list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def run_mafft(in_fa: Path, out_aln: Path, moltype: str, threads: int = 4) -> None:
    extra = ["--anysymbol"] if moltype == "aa" else ["--nuc"]
    cmd = ["mafft", "--auto", "--thread", str(threads), *extra, str(in_fa)]
    with open(out_aln, "w", encoding="utf-8") as out_fh, open(
        str(out_aln) + ".log", "w", encoding="utf-8"
    ) as log_fh:
        subprocess.run(cmd, stdout=out_fh, stderr=log_fh, check=True)
    recs = read_fasta(out_aln)
    write_fasta(out_aln, [(h, s.upper()) for h, s in recs])


def run_trimal(in_aln: Path, out_trimmed: Path) -> None:
    trimal_bin = shutil.which("trimal")
    if trimal_bin:
        subprocess.run([trimal_bin, "-automated1", "-in", str(in_aln), "-out", str(out_trimmed)], check=True)
        return
    import pytrimal

    recs = read_fasta(in_aln)
    aln_obj = pytrimal.Alignment([r[0].encode("utf-8") for r in recs], [r[1] for r in recs])
    trimmed = pytrimal.AutomaticTrimmer("automated1").trim(aln_obj)
    write_fasta(out_trimmed, [(n.decode("utf-8"), s) for n, s in zip(trimmed.names, trimmed.sequences)])


def light_gap_filter(in_aln: Path, out_aln: Path, max_gap_frac: float = 0.10) -> int:
    """For high-resolution Tier 2 EU-2026 NT alignments: keep every column with <=10% gaps."""
    recs = read_fasta(in_aln)
    n_seq = len(recs)
    aln_len = len(recs[0][1])
    keep = [
        i for i in range(aln_len)
        if sum(1 for _, s in recs if s[i] == "-") / n_seq <= max_gap_frac
    ]
    filtered = [(h, "".join(s[i] for i in keep)) for h, s in recs]
    write_fasta(out_aln, filtered)
    return len(keep)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    phylo_dir = workdir / "results" / "phylo"
    demarc_dir = workdir / "results" / "demarcation"
    diag_dir = workdir / "results" / "diagnostics"
    demarc_dir.mkdir(parents=True, exist_ok=True)
    diag_dir.mkdir(parents=True, exist_ok=True)

    query_ids = [s["sample_id"] for s in cfg["samples"]]

    # Load isolate metadata
    iso_meta = {}
    with open(phylo_dir / "isolates_metadata.tsv", encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            iso_meta[r["isolate_key"]] = r

    # ------------------------------------------------------------------
    # 1. Full 46-isolate alignments (all_{L,M,S}) -> Pairwise ID, ICTV, AA subs
    # ------------------------------------------------------------------
    pairwise_rows = []
    aa_sub_rows = []
    for seg in ("L", "M", "S"):
        seg_dir = phylo_dir / f"all_{seg}"
        nt_aln = seg_dir / "aln.nt.fasta"
        aa_aln = seg_dir / "aln.aa.fasta"
        run_mafft(seg_dir / "combined.cds.nt.fasta", nt_aln, "nt", args.threads)
        run_mafft(seg_dir / "combined.aa.fasta", aa_aln, "aa", args.threads)

        nt_map = dict(read_fasta(nt_aln))
        aa_map = dict(read_fasta(aa_aln))

        # Pairwise NT & AA identity for each Irish isolate vs all 43 references
        for qid in query_ids:
            q_nt, q_aa = nt_map[qid], aa_map[qid]
            for tid, r_nt in nt_map.items():
                if tid in query_ids and tid == qid:
                    continue
                r_aa = aa_map[tid]
                nt_comp = [(a, b) for a, b in zip(q_nt, r_nt) if a in "ACGT" and b in "ACGT"]
                nt_m = sum(1 for a, b in nt_comp if a == b)
                aa_comp = [(a, b) for a, b in zip(q_aa, r_aa) if a not in "-X*" and b not in "-X*"]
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

        # Non-synonymous AA substitutions in Irish isolates vs SHAV-EU2 consensus & Mapping Ref
        eu2_ids = [k for k, m in iso_meta.items() if m.get("clade_group") == "SHAV-EU2 (Europe 2026)"]
        map_ref_id = "SHAV_DE_2026BVD09793"
        ref_aa = aa_map[map_ref_id]
        ref_pos = 0
        for aln_idx in range(len(ref_aa)):
            r_c = ref_aa[aln_idx]
            if r_c != "-":
                ref_pos += 1
            eu2_chars = [aa_map[t][aln_idx] for t in eu2_ids if aa_map[t][aln_idx] not in "-X*"]
            if not eu2_chars:
                continue
            eu2_cons, eu2_cnt = Counter(eu2_chars).most_common(1)[0]
            ie_states = {qid: aa_map[qid][aln_idx] for qid in query_ids}
            valid_ie = {c for c in ie_states.values() if c not in "-X*"}
            if not valid_ie:
                continue
            # Report position if ANY Irish isolate differs from EU2 consensus OR Irish isolates differ from each other
            if any(c != eu2_cons for c in valid_ie) or len(valid_ie) > 1:
                eu2_alt_count = sum(1 for c in eu2_chars if c != eu2_cons)
                # Classify: shared by all 3 Irish, shared by NF1180+SB3, unique to one Irish isolate, etc.
                diff_ies = [q for q in query_ids if ie_states[q] not in "-X*" and ie_states[q] != eu2_cons]
                if len(diff_ies) == len(query_ids):
                    category = "Shared by all 3 Irish isolates"
                elif len(diff_ies) == 2:
                    category = f"Shared by {'+'.join(diff_ies)}"
                elif len(diff_ies) == 1:
                    category = f"Unique to {diff_ies[0]}"
                else:
                    category = "Polymorphic"
                aa_sub_rows.append({
                    "segment": seg,
                    "aa_pos_ref": ref_pos,
                    "eu2_consensus": eu2_cons,
                    "mapping_ref_DE": r_c,
                    "NF1180": ie_states.get("NF1180", "-"),
                    "SB3": ie_states.get("SB3", "-"),
                    "SB2": ie_states.get("SB2", "-"),
                    "eu2_non_consensus_n": eu2_alt_count,
                    "eu2_total_n": len(eu2_chars),
                    "category": category,
                })

    pairwise_rows.sort(key=lambda x: (x["segment"], x["query"], -float(x["nt_identity_pct"])))
    write_tsv(demarc_dir / "pairwise_identity_all_segments.tsv", pairwise_rows)
    write_tsv(
        diag_dir / "irish_aa_substitutions.tsv",
        aa_sub_rows,
        fieldnames=[
            "segment", "aa_pos_ref", "eu2_consensus", "mapping_ref_DE",
            "NF1180", "SB3", "SB2", "eu2_non_consensus_n", "eu2_total_n", "category",
        ],
    )

    # ICTV L-segment RdRp demarcation summary (90% AA threshold for Orthobunyavirus species)
    ictv_rows = []
    for qid in query_ids:
        for seg in ("L", "M", "S"):
            sub = [
                r for r in pairwise_rows
                if r["query"] == qid and r["segment"] == seg and r["reference_id"] not in query_ids
            ]
            top = sub[0]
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
                "top_aa_id_pct": top["aa_identity_pct"],
                "top_aa_subs": top["aa_substitutions"],
                "best_eu1_nt_id_pct": eu1_top["nt_identity_pct"] if eu1_top else "NA",
                "best_sbv_nt_id_pct": sbv_top["nt_identity_pct"] if sbv_top else "NA",
                "ictv_species_call": (
                    "Orthobunyavirus schmallenbergense (Shamonda virus; L-RdRp >=90% AA)"
                    if seg == "L" and float(top["aa_identity_pct"]) >= 90.0
                    else ("Concordant SHAV-EU2 segment" if top["clade_group"] == "SHAV-EU2 (Europe 2026)" else "Check")
                ),
            })
    write_tsv(demarc_dir / "ictv_demarcation_summary.tsv", ictv_rows)

    # ------------------------------------------------------------------
    # 2. Tier 1 (Broad Simbu AA): MAFFT + trimAl -automated1
    # ------------------------------------------------------------------
    for seg in ("L", "M", "S"):
        d = phylo_dir / f"tier1_{seg}"
        run_mafft(d / "combined.aa.fasta", d / "aln.aa.fasta", "aa", args.threads)
        run_trimal(d / "aln.aa.fasta", d / "aln.trimmed.aa.fasta")

    # ------------------------------------------------------------------
    # 3. Tier 2 (High-Resolution EU-2026 + Historical SHAV NT):
    #    MAFFT + light gap filter (preserves 100% of 2026 SNPs!) + LMS_concat
    # ------------------------------------------------------------------
    t2_seqs: dict[str, dict[str, str]] = {}
    t2_lens: dict[str, int] = {}
    taxon_order: list[str] = []
    for seg in ("L", "M", "S"):
        d = phylo_dir / f"tier2_{seg}"
        run_mafft(d / "combined.cds.nt.fasta", d / "aln.nt.fasta", "nt", args.threads)
        kept_len = light_gap_filter(d / "aln.nt.fasta", d / "aln.trimmed.nt.fasta", max_gap_frac=0.10)
        recs = read_fasta(d / "aln.trimmed.nt.fasta")
        if not taxon_order:
            taxon_order = [h for h, _ in recs]
        t2_seqs[seg] = dict(recs)
        t2_lens[seg] = kept_len
        print(f"  [Tier 2] tier2_{seg}: {len(recs)} taxa, {kept_len} nt sites retained", file=sys.stderr)

    # Build Tier 2 concatenated L+M+S supermatrix + NEXUS partition file
    lms_dir = phylo_dir / "tier2_LMS"
    lms_dir.mkdir(parents=True, exist_ok=True)
    concat_recs = [
        (t, t2_seqs["L"][t] + t2_seqs["M"][t] + t2_seqs["S"][t])
        for t in taxon_order
    ]
    write_fasta(lms_dir / "aln.trimmed.nt.fasta", concat_recs)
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

    # All-vs-all pairwise SNP matrix across Ireland + EU-2026 isolates (L, M, S, and total LMS)
    eu2026_taxa = [
        t for t in taxon_order
        if iso_meta.get(t, {}).get("clade_group") in {
            "Ireland 2026 (Waterford / Kildare)",
            "SHAV-EU2 (Europe 2026)",
            "SHAV-EU1 (Europe 2026)",
        }
    ]
    snp_rows = []
    for i, t1 in enumerate(eu2026_taxa):
        for t2 in eu2026_taxa:
            snps = {}
            comp = {}
            for seg in ("L", "M", "S"):
                s1, s2 = t2_seqs[seg][t1], t2_seqs[seg][t2]
                pairs = [(a, b) for a, b in zip(s1, s2) if a in "ACGT" and b in "ACGT"]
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
    write_tsv(diag_dir / "eu2026_pairwise_snps.tsv", snp_rows)
    print(f"Wrote EU-2026 pairwise SNP matrix ({len(eu2026_taxa)}x{len(eu2026_taxa)})", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
