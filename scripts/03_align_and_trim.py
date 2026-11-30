#!/usr/bin/env python3
"""Step 3: Multiple sequence alignment (MAFFT), trimming (trimAl/pytrimal),
concatenated L+M supermatrix construction, pairwise identity tables, and
diagnostic site extraction.

Follows ahfitzpa/conifer_pest_virome (Phase 3 rules 09 & 12):
  - Reference-first L-INS-i alignment (`mafft --localpair --maxiterate 1000`)
    followed by `--add <query> --keeplength` so N/X-masked draft dropout tracts
    never distort the reference alignment.
  - Automated trimming via `trimal` CLI (conda/HPC) with transparent fallback
    to `pytrimal` (`AutomatedTrimmer("automated1")`).
  - Concatenated high-confidence L+M supermatrix (`LM_concat`, Zowalaty Fig. 5
    analog) + NEXUS partition file for IQ-TREE edge-linked partition models.
  - Pairwise NT & AA identity over non-ambiguous callable sites (`demarcation`
    analog) and informative polymorphism tables (`diagnostic_residues` analog).
"""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import sys
from pathlib import Path

import yaml


def read_fasta(path: Path) -> list[tuple[str, str]]:
    records = []
    hdr, chunks = None, []
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            if s.startswith(">"):
                if hdr is not None:
                    records.append((hdr, "".join(chunks)))
                hdr = s[1:].split()[0]
                chunks = []
            else:
                chunks.append(s)
    if hdr is not None:
        records.append((hdr, "".join(chunks)))
    return records


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")


def run_mafft_ref_plus_query(
    combined_fasta: Path,
    out_aln: Path,
    query_id: str,
    moltype: str,
    threads: int = 4,
) -> None:
    recs = read_fasta(combined_fasta)
    q_recs = [(h, s) for h, s in recs if h == query_id]
    r_recs = [(h, s) for h, s in recs if h != query_id]

    tmp_dir = out_aln.parent / "_tmp_aln"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    ref_fa = tmp_dir / f"refs.{moltype}.fa"
    q_fa = tmp_dir / f"query.{moltype}.fa"
    ref_aln = tmp_dir / f"refs.aln.{moltype}.fa"
    write_fasta(ref_fa, r_recs)
    write_fasta(q_fa, q_recs)

    extra = ["--anysymbol"] if moltype == "aa" else ["--nuc"]
    # 1. Align complete references (mafft --auto: L-INS-i on AA, FFT-NS-i on long NT)
    cmd_ref = [
        "mafft", "--auto", "--thread", str(threads),
        *extra, str(ref_fa),
    ]
    with open(ref_aln, "w", encoding="utf-8") as out_fh, open(
        str(out_aln) + ".ref.log", "w", encoding="utf-8"
    ) as log_fh:
        subprocess.run(cmd_ref, stdout=out_fh, stderr=log_fh, check=True)

    # 2. Add gapped query sequence preserving reference alignment columns
    cmd_add = [
        "mafft", "--thread", str(threads), *extra,
        "--add", str(q_fa), "--keeplength", str(ref_aln),
    ]
    with open(out_aln, "w", encoding="utf-8") as out_fh, open(
        str(out_aln) + ".add.log", "w", encoding="utf-8"
    ) as log_fh:
        subprocess.run(cmd_add, stdout=out_fh, stderr=log_fh, check=True)

    # Clean uppercase output and place query first
    aligned = read_fasta(out_aln)
    ordered = (
        [(h, s.upper()) for h, s in aligned if h == query_id]
        + [(h, s.upper()) for h, s in aligned if h != query_id]
    )
    write_fasta(out_aln, ordered)
    shutil.rmtree(tmp_dir, ignore_errors=True)


def run_trim(in_aln: Path, out_trimmed: Path, moltype: str) -> None:
    """Trim alignment using `trimal -automated1` or `pytrimal`."""
    trimal_bin = shutil.which("trimal")
    if trimal_bin:
        cmd = [trimal_bin, "-automated1", "-in", str(in_aln), "-out", str(out_trimmed)]
        subprocess.run(cmd, check=True)
        return

    import pytrimal

    recs = read_fasta(in_aln)
    names = [r[0].encode("utf-8") for r in recs]
    seqs = [r[1] for r in recs]
    # pytrimal validates alphabet strictly; replace X/N only if needed? No, IUPAC includes N and X!
    aln_obj = pytrimal.Alignment(names, seqs)
    trimmer = pytrimal.AutomaticTrimmer("automated1")
    trimmed = trimmer.trim(aln_obj)
    out_recs = [
        (n.decode("utf-8"), s)
        for n, s in zip(trimmed.names, trimmed.sequences)
    ]
    write_fasta(out_trimmed, out_recs)


def compute_pairwise_identity(
    nt_aln: Path,
    aa_aln: Path,
    meta_tsv: Path,
    query_id: str,
    seg: str,
    out_tsv: Path,
) -> None:
    nt_map = dict(read_fasta(nt_aln))
    aa_map = dict(read_fasta(aa_aln))
    meta_map = {}
    with open(meta_tsv, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta_map[r["taxon_id"]] = r

    q_nt = nt_map[query_id]
    q_aa = aa_map[query_id]
    q_nt_called = sum(1 for c in q_nt if c in "ACGT")
    q_aa_called = sum(1 for c in q_aa if c not in "-X*")

    rows = []
    for tid, r_nt in nt_map.items():
        if tid == query_id:
            continue
        r_aa = aa_map[tid]
        nt_comp = [(a, b) for a, b in zip(q_nt, r_nt) if a in "ACGT" and b in "ACGT"]
        nt_matches = sum(1 for a, b in nt_comp if a == b)
        nt_id = 100.0 * nt_matches / len(nt_comp) if nt_comp else 0.0

        aa_comp = [
            (a, b) for a, b in zip(q_aa, r_aa)
            if a not in "-X*" and b not in "-X*"
        ]
        aa_matches = sum(1 for a, b in aa_comp if a == b)
        aa_id = 100.0 * aa_matches / len(aa_comp) if aa_comp else 0.0

        m = meta_map.get(tid, {})
        rows.append({
            "segment": seg,
            "query": query_id,
            "reference_id": tid,
            "accession": m.get("accession", "NA"),
            "virus": m.get("virus", "NA"),
            "clade_group": m.get("clade_group", "NA"),
            "country": m.get("country", "NA"),
            "year": m.get("year", "NA"),
            "nt_compared_sites": len(nt_comp),
            "nt_snps": len(nt_comp) - nt_matches,
            "nt_identity_pct": round(nt_id, 2),
            "aa_compared_sites": len(aa_comp),
            "aa_substitutions": len(aa_comp) - aa_matches,
            "aa_identity_pct": round(aa_id, 2),
            "query_callable_nt": q_nt_called,
            "query_callable_aa": q_aa_called,
        })

    rows.sort(key=lambda x: (-float(x["nt_identity_pct"]), -float(x["aa_identity_pct"])))
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def extract_diagnostic_sites(
    aln_path: Path,
    meta_tsv: Path,
    query_id: str,
    seg: str,
    moltype: str,
    out_tsv: Path,
) -> None:
    """Identify alignment positions where Sham_UCD_Draft is called and Simbu/Shamonda taxa vary."""
    seqs = dict(read_fasta(aln_path))
    meta = {}
    with open(meta_tsv, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            meta[r["taxon_id"]] = r

    # Focus diagnostic panel on Shamonda (SHAV-EU2, SHAV-EU1, Historical), Schmallenberg, and Sathuperi/Douglas
    focus_groups = {
        "Query (UCD Ireland)",
        "SHAV-EU2 (Europe 2026)",
        "SHAV-EU1 (Europe 2026)",
        "Shamonda (Europe 2026)",
        "Shamonda (Historical)",
        "Schmallenberg virus",
        "Sathuperi / Douglas",
    }
    focus_taxa = [
        t for t in seqs
        if meta.get(t, {}).get("clade_group") in focus_groups
    ]
    sham_eu2_taxa = [
        t for t in focus_taxa
        if meta.get(t, {}).get("clade_group") in {"SHAV-EU2 (Europe 2026)", "Shamonda (Europe 2026)"}
    ]
    sham_eu_all_taxa = [
        t for t in focus_taxa
        if meta.get(t, {}).get("clade_group") in {
            "SHAV-EU2 (Europe 2026)",
            "SHAV-EU1 (Europe 2026)",
            "Shamonda (Europe 2026)",
        }
    ]

    q_seq = seqs[query_id]
    valid_chars = set("ACGT") if moltype == "nt" else set("ACDEFGHIKLMNPQRSTVWY")
    rows = []

    for idx in range(len(q_seq)):
        q_c = q_seq[idx]
        if q_c not in valid_chars:
            continue
        eu2_chars = {seqs[t][idx] for t in sham_eu2_taxa if seqs[t][idx] in valid_chars}
        eu_all_chars = {seqs[t][idx] for t in sham_eu_all_taxa if seqs[t][idx] in valid_chars}
        all_chars = {seqs[t][idx] for t in focus_taxa if seqs[t][idx] in valid_chars}
        if len(all_chars) < 2:
            continue

        # Classify polymorphism relevance: within SHAV-EU2 (UCD's outbreak clade) vs broader EU 2026
        differs_within_eu2 = int(len(eu2_chars | {q_c}) > 1)
        unique_to_ucd_vs_eu2 = int(bool(eu2_chars) and q_c not in eu2_chars)
        differs_within_eu_all = int(len(eu_all_chars | {q_c}) > 1)

        row = {
            "segment": seg,
            "moltype": moltype,
            "aln_pos_1based": idx + 1,
            "ucd_state": q_c,
            "eu2026_polymorphic": differs_within_eu2,
            "eu2026_all_polymorphic": differs_within_eu_all,
            "ucd_private_vs_eu2026": unique_to_ucd_vs_eu2,
        }
        for t in focus_taxa:
            row[t] = seqs[t][idx]
        rows.append(row)

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if rows:
        with open(out_tsv, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(rows)


def build_s_callable_window(phylo_dir: Path, query_id: str, flank_nt: int = 30) -> None:
    """Create a targeted S-segment window alignment spanning the callable read of Sham_UCD_Draft_S."""
    s_nt = read_fasta(phylo_dir / "S" / "aln.nt.fasta")
    s_aa = read_fasta(phylo_dir / "S" / "aln.aa.fasta")
    q_nt = dict(s_nt)[query_id]
    q_aa = dict(s_aa)[query_id]

    called_nt_idx = [i for i, c in enumerate(q_nt) if c in "ACGT"]
    called_aa_idx = [i for i, c in enumerate(q_aa) if c not in "-X*"]
    if not called_nt_idx:
        return

    w_dir = phylo_dir / "S_window"
    w_dir.mkdir(parents=True, exist_ok=True)
    s_nt0 = max(0, min(called_nt_idx) - flank_nt)
    e_nt0 = min(len(q_nt), max(called_nt_idx) + 1 + flank_nt)
    write_fasta(w_dir / "aln.trimmed.nt.fasta", [(h, seq[s_nt0:e_nt0]) for h, seq in s_nt])

    if called_aa_idx:
        s_aa0 = max(0, min(called_aa_idx) - max(5, flank_nt // 3))
        e_aa0 = min(len(q_aa), max(called_aa_idx) + 1 + max(5, flank_nt // 3))
        write_fasta(w_dir / "aln.trimmed.aa.fasta", [(h, seq[s_aa0:e_aa0]) for h, seq in s_aa])

    shutil.copyfile(phylo_dir / "S" / "taxa_metadata.tsv", w_dir / "taxa_metadata.tsv")


def build_lm_concat(phylo_dir: Path) -> None:
    """Concatenate trimmed L + M alignments (NT and AA) with an IQ-TREE NEXUS partition file."""
    c_dir = phylo_dir / "LM_concat"
    c_dir.mkdir(parents=True, exist_ok=True)

    for mol in ["nt", "aa"]:
        l_recs = dict(read_fasta(phylo_dir / "L" / f"aln.trimmed.{mol}.fasta"))
        m_recs = dict(read_fasta(phylo_dir / "M" / f"aln.trimmed.{mol}.fasta"))
        len_l = len(next(iter(l_recs.values())))
        len_m = len(next(iter(m_recs.values())))
        concat_recs = [(tid, l_recs[tid] + m_recs[tid]) for tid in l_recs if tid in m_recs]
        write_fasta(c_dir / f"aln.trimmed.{mol}.fasta", concat_recs)

        part_file = c_dir / f"partitions.{mol}.nex"
        part_file.write_text(
            "#nexus\nbegin sets;\n"
            f"  charset seg_L = 1-{len_l};\n"
            f"  charset seg_M = {len_l + 1}-{len_l + len_m};\n"
            "end;\n",
            encoding="utf-8",
        )

    shutil.copyfile(phylo_dir / "L" / "taxa_metadata.tsv", c_dir / "taxa_metadata.tsv")


def write_ictv_demarcation_summary(all_pairwise: list[dict], query_id: str, out_tsv: Path) -> None:
    """Summarise primary L-segment ICTV demarcation vs closest RefSeqs & L/M reassortment status."""
    by_seg = {"L": [], "M": [], "S": []}
    for r in all_pairwise:
        by_seg.setdefault(r["segment"], []).append(r)

    top_L = by_seg["L"][0]
    top_M = by_seg["M"][0]

    def lookup_ref(seg: str, ref_id: str, field: str) -> str:
        for r in by_seg.get(seg, []):
            if r["reference_id"] == ref_id:
                return str(r[field])
        return "NA"

    l_aa_top = float(top_L["aa_identity_pct"])
    ictv_species = (
        "Orthobunyavirus schmallenbergense (>=90.5% L RdRp AA identity)"
        if l_aa_top >= 90.5
        else "Putative distinct Orthobunyavirus species (<90.5% L RdRp AA identity)"
    )
    reassort = (
        f"CONCORDANT_NON_REASSORTANT (L={top_L['virus']}, M={top_M['virus']})"
        if top_L["virus"] == top_M["virus"]
        else f"POTENTIAL_REASSORTANT (L={top_L['virus']}, M={top_M['virus']})"
    )

    summary_row = {
        "query": query_id,
        "primary_discriminator_segment": "L (RdRp)",
        "ictv_species_call": ictv_species,
        "lineage_call_by_L": f"{top_L['virus']} ({top_L['clade_group']})",
        "reassortment_assessment": reassort,
        "closest_L_isolate": top_L["reference_id"],
        "closest_L_accession": top_L["accession"],
        "L_closest_nt_pct": top_L["nt_identity_pct"],
        "L_closest_aa_pct": top_L["aa_identity_pct"],
        "L_ICTV_Shamonda_NC018463_nt_pct": lookup_ref("L", "SHAV_NG_IbAn5550", "nt_identity_pct"),
        "L_ICTV_Shamonda_NC018463_aa_pct": lookup_ref("L", "SHAV_NG_IbAn5550", "aa_identity_pct"),
        "L_ICTV_Schmallenberg_NC043583_nt_pct": lookup_ref("L", "SBV_RefSeq_F6", "nt_identity_pct"),
        "L_ICTV_Schmallenberg_NC043583_aa_pct": lookup_ref("L", "SBV_RefSeq_F6", "aa_identity_pct"),
        "L_ICTV_Sathuperi_NC018461_nt_pct": lookup_ref("L", "SATV_IN_RefSeq", "nt_identity_pct"),
        "L_ICTV_Sathuperi_NC018461_aa_pct": lookup_ref("L", "SATV_IN_RefSeq", "aa_identity_pct"),
        "closest_M_isolate": top_M["reference_id"],
        "closest_M_accession": top_M["accession"],
        "M_closest_nt_pct": top_M["nt_identity_pct"],
        "M_closest_aa_pct": top_M["aa_identity_pct"],
        "M_ICTV_Shamonda_NC018467_aa_pct": lookup_ref("M", "SHAV_NG_IbAn5550", "aa_identity_pct"),
        "M_ICTV_Schmallenberg_NC043584_aa_pct": lookup_ref("M", "SBV_RefSeq_F6", "aa_identity_pct"),
    }

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary_row.keys()), delimiter="\t")
        w.writeheader()
        w.writerow(summary_row)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    phylo_dir = workdir / "results" / "phylo"
    demar_dir = workdir / "results" / "demarcation"
    diag_dir = workdir / "results" / "diagnostics"
    query_id = cfg["sample"]["sample_id"]

    all_pairwise = []
    for seg in ["L", "M", "S"]:
        seg_dir = phylo_dir / seg
        run_mafft_ref_plus_query(
            seg_dir / "combined.cds.nt.fasta",
            seg_dir / "aln.nt.fasta",
            query_id=query_id,
            moltype="nt",
            threads=args.threads,
        )
        run_trim(seg_dir / "aln.nt.fasta", seg_dir / "aln.trimmed.nt.fasta", "nt")

        run_mafft_ref_plus_query(
            seg_dir / "combined.aa.fasta",
            seg_dir / "aln.aa.fasta",
            query_id=query_id,
            moltype="aa",
            threads=args.threads,
        )
        run_trim(seg_dir / "aln.aa.fasta", seg_dir / "aln.trimmed.aa.fasta", "aa")

        pw_out = demar_dir / f"pairwise_identity_{seg}.tsv"
        compute_pairwise_identity(
            seg_dir / "aln.nt.fasta",
            seg_dir / "aln.aa.fasta",
            seg_dir / "taxa_metadata.tsv",
            query_id=query_id,
            seg=seg,
            out_tsv=pw_out,
        )
        with open(pw_out, encoding="utf-8") as fh:
            all_pairwise.extend(list(csv.DictReader(fh, delimiter="\t")))

        extract_diagnostic_sites(
            seg_dir / "aln.nt.fasta",
            seg_dir / "taxa_metadata.tsv",
            query_id=query_id,
            seg=seg,
            moltype="nt",
            out_tsv=diag_dir / f"diagnostic_sites_{seg}.nt.tsv",
        )
        extract_diagnostic_sites(
            seg_dir / "aln.aa.fasta",
            seg_dir / "taxa_metadata.tsv",
            query_id=query_id,
            seg=seg,
            moltype="aa",
            out_tsv=diag_dir / f"diagnostic_sites_{seg}.aa.tsv",
        )

        nt_cols = len(read_fasta(seg_dir / "aln.trimmed.nt.fasta")[0][1])
        aa_cols = len(read_fasta(seg_dir / "aln.trimmed.aa.fasta")[0][1])
        print(
            f"[{seg}] MAFFT + trimAl complete: trimmed_NT={nt_cols} cols, trimmed_AA={aa_cols} cols",
            file=sys.stderr,
        )

    # Combined pairwise summary + ICTV L-segment demarcation & reassortment call
    with open(demar_dir / "pairwise_identity_all_segments.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(all_pairwise[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(all_pairwise)

    write_ictv_demarcation_summary(
        all_pairwise,
        query_id=query_id,
        out_tsv=demar_dir / "ictv_demarcation_and_reassortment.tsv",
    )

    build_s_callable_window(
        phylo_dir, query_id=query_id, flank_nt=int(cfg["qc_thresholds"].get("s_window_flank_nt", 30))
    )
    build_lm_concat(phylo_dir)
    print("Built S_window, LM_concat, and ICTV L-segment demarcation summary.", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())

