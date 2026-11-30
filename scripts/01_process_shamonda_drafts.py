#!/usr/bin/env python3
""" Step 1: Parse, QC, and frame-project Shamonda UCD draft consensus sequences.

Handles:
  - Raw FASTA files (including pasted sequences missing a leading '>' on line 1)
  - Combined `samtools coverage` + summary (`max_depth=...`) statistics
  - Caching and CDS coordinate discovery on mapping-reference GenBank records
    (OZ541464.1 [L], OZ541465.1 [M], OZ541466.1 [S]), even when rapid ENA
    submissions omit explicit CDS feature annotations
  - Callable-tract (`ACGT`) vs dropout (`N`) interval mapping for genome maps
  - Reference-guided codon-frame projection & translation so N-masked regions
    become 'X' in protein space and any low-depth 1-2 nt indels are audited
    without corrupting downstream reading frames.

Outputs:
  results/processed/sham_ucd_standardized.fasta
  results/processed/sham_ucd_{L,M,S}.nt.fasta
  results/processed/sham_ucd_{L,M,S}.cds.nt.fasta
  results/processed/sham_ucd_{L,M,S}.aa.fasta
  results/qc/draft_segment_qc.tsv
  results/qc/callable_tracts.tsv
  results/qc/anchor_variants.tsv
"""
from __future__ import annotations

import argparse
import csv
import io
import re
import sys
import time
import urllib.request
from pathlib import Path

import yaml
from Bio import Align, SeqIO
from Bio.Data import CodonTable
from Bio.Seq import Seq


IUPAC_NT = set("ACGTRYKMSWBDHVN-")


def parse_resilient_fasta(path: Path) -> list[tuple[str, str]]:
    """Parse FASTA, tolerating a missing '>' on the first header line."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []

    with open(path, encoding="utf-8", errors="ignore") as fh:
        for idx, raw in enumerate(fh):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].strip().split()[0]
                chunks = []
            elif idx == 0 and header is None and set(line.upper()) - IUPAC_NT:
                # First line is a bare identifier without leading '>'
                header = line.split()[0]
                chunks = []
            else:
                if header is None:
                    raise ValueError(f"Sequence data encountered before header in {path}")
                chunks.append(re.sub(r"\s+", "", line))
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def parse_coverage_stats(path: Path) -> dict[str, dict[str, float | int]]:
    """Parse combined `samtools coverage` table and key=value depth summary lines."""
    stats: dict[str, dict[str, float | int]] = {}
    if not path.exists():
        return stats

    with open(path, encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            acc = parts[0]
            stats.setdefault(acc, {})
            if any("=" in p for p in parts[1:]):
                for tok in parts[1:]:
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        try:
                            stats[acc][k] = float(v) if "." in v else int(v)
                        except ValueError:
                            pass
            elif len(parts) >= 9:
                stats[acc].update({
                    "startpos": int(parts[1]),
                    "endpos": int(parts[2]),
                    "numreads": int(parts[3]),
                    "covbases": int(parts[4]),
                    "coverage_pct": float(parts[5]),
                    "meandepth": float(parts[6]),
                    "meanbaseq": float(parts[7]),
                    "meanmapq": float(parts[8]),
                })
    return stats


def fetch_genbank_cached(acc: str, cache_dir: Path) -> str:
    cache_dir.mkdir(parents=True, exist_ok=True)
    gb_path = cache_dir / f"{acc}.gb"
    if gb_path.exists() and gb_path.stat().st_size > 100:
        return gb_path.read_text(encoding="utf-8", errors="ignore")
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={acc}&rettype=gb&retmode=text"
    )
    last_err: Exception | None = None
    for attempt in range(5):
        try:
            txt = urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "ignore")
            if len(txt) > 100 and "LOCUS" in txt:
                gb_path.write_text(txt, encoding="utf-8")
                time.sleep(0.42)
                return txt
        except Exception as exc:
            last_err = exc
        time.sleep(1.2 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch GenBank record {acc}: {last_err}")


def find_primary_cds(seq_str: str, rec, min_aa: int = 150) -> tuple[str, int, int, str]:
    """Return (positive_sense_nt_seq, cds_start_0based, cds_end_0based, aa_seq).

    Uses GenBank CDS annotations if present and sufficiently long (honouring
    `codon_start` on 5'-partial records and mapping ambiguous N-containing
    codons to 'X'); otherwise scans all 6 reading frames to identify the
    primary Orthobunyavirus ORF (L = RdRp, M = GPC, S = Nucleocapsid N) and
    normalizes to positive sense.
    """
    seq_upper = seq_str.upper()

    # 1. Check annotated CDS features first (choose longest primary ORF; avoids S-segment NSs)
    best_feat = None
    for feat in getattr(rec, "features", []):
        if feat.type != "CDS":
            continue
        prod = " ".join(feat.qualifiers.get("product", [""])).lower()
        if "non-structural" in prod or "nonstructural" in prod or prod.strip() == "nss":
            continue
        codon_start = int(feat.qualifiers.get("codon_start", ["1"])[0])
        offset = max(0, codon_start - 1)
        strand = feat.location.strand or 1
        s0 = int(feat.location.start)
        e0 = int(feat.location.end)
        if strand == -1:
            rc_seq = str(Seq(seq_upper).reverse_complement())
            L = len(seq_upper)
            rs0 = L - e0 + offset
            re0 = L - s0
            cds_nt = rc_seq[rs0:re0]
            trim_rem = len(cds_nt) % 3
            if trim_rem:
                re0 -= trim_rem
                cds_nt = rc_seq[rs0:re0]
            aa, _ = translate_ambiguous_cds(cds_nt)
            if len(aa) >= min_aa and (best_feat is None or len(aa) > best_feat[0]):
                best_feat = (len(aa), rc_seq, rs0, re0, aa)
        else:
            fs0 = s0 + offset
            fe0 = e0
            cds_nt = seq_upper[fs0:fe0]
            trim_rem = len(cds_nt) % 3
            if trim_rem:
                fe0 -= trim_rem
                cds_nt = seq_upper[fs0:fe0]
            aa, _ = translate_ambiguous_cds(cds_nt)
            if len(aa) >= min_aa and (best_feat is None or len(aa) > best_feat[0]):
                best_feat = (len(aa), seq_upper, fs0, fe0, aa)

    if best_feat is not None:
        _, norm_seq, s0, e0, aa = best_feat
        return norm_seq, s0, e0, aa

    # 2. Unannotated assembly (e.g. ENA OZ541464-66): scan 6 reading frames for longest ATG..STOP ORF
    best_orf = None  # (aa_len, strand_label, norm_seq, start0, end0, aa_seq)
    for strand_label, cand_seq in [("+", seq_upper), ("-", str(Seq(seq_upper).reverse_complement()))]:
        n = len(cand_seq)
        for frame in range(3):
            # Translate full frame to locate longest ATG-initiated (or 5'-partial) ORF
            sub = cand_seq[frame : frame + ((n - frame) // 3) * 3]
            aa_full = str(Seq(sub).translate(to_stop=False))
            pos_aa = 0
            for chunk in aa_full.split("*"):
                # Prefer first 'M' if close to start of chunk or if chunk starts after a stop
                m_idx = chunk.find("M")
                if m_idx != -1 and (len(chunk) - m_idx) >= min_aa:
                    orf_aa = chunk[m_idx:]
                    s0 = frame + (pos_aa + m_idx) * 3
                    e0 = min(n, s0 + len(orf_aa) * 3 + 3)
                    if best_orf is None or len(orf_aa) > best_orf[0]:
                        best_orf = (len(orf_aa), strand_label, cand_seq, s0, e0, orf_aa)
                elif len(chunk) >= min_aa:
                    s0 = frame + pos_aa * 3
                    e0 = min(n, s0 + len(chunk) * 3 + 3)
                    if best_orf is None or len(chunk) > best_orf[0]:
                        best_orf = (len(chunk), strand_label, cand_seq, s0, e0, chunk)
                pos_aa += len(chunk) + 1

    if best_orf is None:
        raise RuntimeError("Could not identify primary ORF in reference sequence")
    _, _, norm_seq, s0, e0, aa = best_orf
    return norm_seq, s0, e0, aa


def translate_ambiguous_cds(cds_nt: str) -> tuple[str, int]:
    """Translate codon-by-codon, mapping ambiguous codons or low-depth internal stops to 'X'."""
    table = CodonTable.unambiguous_dna_by_id[1]
    aa_out = []
    internal_stops = 0
    n_codons = len(cds_nt) // 3
    for idx in range(n_codons):
        codon = cds_nt[idx * 3 : (idx + 1) * 3].upper()
        if codon in table.stop_codons:
            if idx == n_codons - 1:
                break
            internal_stops += 1
            aa_out.append("X")
        else:
            aa_out.append(table.forward_table.get(codon, "X"))
    return "".join(aa_out), internal_stops


def align_draft_to_anchor(draft_seq: str, anchor_seq: str) -> tuple[str, str]:
    """Global alignment of draft consensus to its mapping-reference segment.

    Gives 'N' zero mismatch penalty against ACGT so N-masked dropout tracts stay
    co-linear with the reference rather than opening artificial alignment gaps.
    """
    if len(draft_seq) == len(anchor_seq):
        # Reference-length consensus: check if already co-linear
        matches = sum(
            1 for d, r in zip(draft_seq, anchor_seq) if d != "N" and d == r
        )
        called = sum(1 for d in draft_seq if d in "ACGT")
        if called > 0 and matches / called > 0.90:
            return draft_seq, anchor_seq

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    # Custom scoring matrix where N vs ACGT = 0, exact match = +2, SNP = -1
    alphabet = "ACGTN"
    import numpy as np

    mat = np.full((5, 5), -1.0)
    for i in range(4):
        mat[i, i] = 2.0
        mat[i, 4] = 0.0
        mat[4, i] = 0.0
    mat[4, 4] = 0.0
    aligner.substitution_matrix = Align.substitution_matrices.Array(alphabet, dims=2, data=mat)
    aligner.open_gap_score = -6.0
    aligner.extend_gap_score = -1.5

    # Clean non-ACGTN IUPAC codes to N for alignment matrix lookup
    d_clean = "".join(c if c in "ACGTN" else "N" for c in draft_seq)
    r_clean = "".join(c if c in "ACGTN" else "N" for c in anchor_seq)
    aln = aligner.align(d_clean, r_clean)[0]
    return aln[0], aln[1]


def extract_tracts(seq: str, seg: str) -> list[dict[str, object]]:
    """Segment sequence into contiguous CALLED (ACGT) vs N_MASKED tracts (1-based)."""
    tracts = []
    if not seq:
        return tracts
    cur_type = "N_MASKED" if seq[0] == "N" else "CALLED"
    start = 1
    for pos in range(2, len(seq) + 1):
        t = "N_MASKED" if seq[pos - 1] == "N" else "CALLED"
        if t != cur_type:
            tracts.append({
                "segment": seg,
                "tract_type": cur_type,
                "start_1based": start,
                "end_1based": pos - 1,
                "length_nt": pos - start,
            })
            cur_type = t
            start = pos
    tracts.append({
        "segment": seg,
        "tract_type": cur_type,
        "start_1based": start,
        "end_1based": len(seq),
        "length_nt": len(seq) - start + 1,
    })
    return tracts


def write_fasta(path: Path, header: str, seq: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i : i + 70] + "\n")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))

    raw_fasta = workdir / cfg["sample"]["draft_fasta"]
    cov_file = workdir / cfg["sample"]["coverage_stats"]
    cache_dir = workdir / "references" / "ncbi"
    proc_dir = workdir / "results" / "processed"
    qc_dir = workdir / "results" / "qc"
    proc_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    draft_records = dict(parse_resilient_fasta(raw_fasta))
    cov_stats = parse_coverage_stats(cov_file)

    # Save standardized FASTA with clean '>' headers
    std_fasta = proc_dir / "sham_ucd_standardized.fasta"
    with open(std_fasta, "w", encoding="utf-8") as fh:
        for hdr, s in draft_records.items():
            fh.write(f">{hdr}\n")
            for i in range(0, len(s), 70):
                fh.write(s[i : i + 70] + "\n")

    qc_rows = []
    all_tracts = []
    variant_rows = []
    qc_cfg = cfg["qc_thresholds"]

    for seg, scfg in cfg["segments"].items():
        draft_id = scfg["draft_id"]
        anchor_acc = scfg["anchor_accession"]
        if draft_id not in draft_records:
            raise KeyError(f"Expected draft sequence '{draft_id}' not found in {raw_fasta}")
        raw_seq = draft_records[draft_id]

        # Fetch mapping-reference GenBank and locate primary ORF
        gb_txt = fetch_genbank_cached(anchor_acc, cache_dir)
        rec = SeqIO.read(io.StringIO(gb_txt), "genbank")
        min_aa = 150 if seg == "S" else (900 if seg == "M" else 1500)
        anchor_nt, cds_s0, cds_e0, anchor_aa = find_primary_cds(str(rec.seq), rec, min_aa=min_aa)

        # Check if draft is reverse-complemented relative to positive-sense anchor
        aln_fwd_d, aln_fwd_r = align_draft_to_anchor(raw_seq, anchor_nt)
        rc_raw = str(Seq(raw_seq).reverse_complement())
        aln_rev_d, aln_rev_r = align_draft_to_anchor(rc_raw, anchor_nt)
        fwd_matches = sum(1 for d, r in zip(aln_fwd_d, aln_fwd_r) if d in "ACGT" and d == r)
        rev_matches = sum(1 for d, r in zip(aln_rev_d, aln_rev_r) if d in "ACGT" and d == r)
        if rev_matches > fwd_matches:
            aln_d, aln_r = aln_rev_d, aln_rev_r
            strand_note = "reverse_complemented_to_cRNA"
        else:
            aln_d, aln_r = aln_fwd_d, aln_fwd_r
            strand_note = "positive_cRNA"

        # Project draft onto exact anchor coordinate space (1..len(anchor_nt))
        # Recording SNPs, insertions, and deletions for full reproducibility
        projected = []
        ref_pos = 0
        snps = 0
        ins_events = 0
        del_bases = 0
        for col_d, col_r in zip(aln_d, aln_r):
            if col_r == "-":
                # Insertion in draft relative to anchor
                ins_events += 1
                variant_rows.append({
                    "segment": seg,
                    "anchor_accession": anchor_acc,
                    "anchor_pos_1based": ref_pos,
                    "variant_type": "INS_IN_DRAFT",
                    "anchor_base": "-",
                    "draft_base": col_d,
                })
            elif col_d == "-":
                # Deletion in draft relative to anchor -> pad with N to preserve coordinate/codon frame
                ref_pos += 1
                del_bases += 1
                projected.append("N")
                variant_rows.append({
                    "segment": seg,
                    "anchor_accession": anchor_acc,
                    "anchor_pos_1based": ref_pos,
                    "variant_type": "DEL_IN_DRAFT",
                    "anchor_base": col_r,
                    "draft_base": "-",
                })
            else:
                ref_pos += 1
                projected.append(col_d)
                if col_d in "ACGT" and col_r in "ACGT" and col_d != col_r:
                    snps += 1
                    variant_rows.append({
                        "segment": seg,
                        "anchor_accession": anchor_acc,
                        "anchor_pos_1based": ref_pos,
                        "variant_type": "SNP",
                        "anchor_base": col_r,
                        "draft_base": col_d,
                    })

        proj_nt = "".join(projected)
        proj_cds_nt = proj_nt[cds_s0:cds_e0]
        proj_aa, internal_stops = translate_ambiguous_cds(proj_cds_nt)

        raw_len = len(raw_seq)
        called_raw = sum(1 for c in raw_seq if c in "ACGT")
        n_count_raw = sum(1 for c in raw_seq if c == "N")
        called_proj = sum(1 for c in proj_nt if c in "ACGT")
        called_pct = 100.0 * called_proj / len(anchor_nt)
        aa_called = sum(1 for c in proj_aa if c != "X")
        aa_called_pct = 100.0 * aa_called / len(proj_aa) if proj_aa else 0.0
        anchor_nt_id = (
            100.0 * (called_proj - snps) / called_proj if called_proj > 0 else 0.0
        )
        aa_matches = sum(
            1 for a, b in zip(proj_aa, anchor_aa) if a != "X" and a == b
        )
        anchor_aa_id = 100.0 * aa_matches / aa_called if aa_called > 0 else 0.0

        cinfo = cov_stats.get(anchor_acc, {})
        mean_depth = float(cinfo.get("meandepth", cinfo.get("mean_depth", 0.0)))
        max_depth = int(cinfo.get("max_depth", 0))
        num_reads = int(cinfo.get("numreads", 0))

        passes_qc = (
            called_pct >= qc_cfg["min_called_pct"]
            and called_proj >= qc_cfg["min_called_nt"]
            and mean_depth >= qc_cfg["min_mean_depth"]
        )
        qc_status = "PASS_PRIMARY_PHYLO" if passes_qc else "LOW_COVERAGE_PLACEMENT_ONLY"

        taxon_id = f"UCD|Sham_UCD_Draft|{seg}"
        write_fasta(proc_dir / f"sham_ucd_{seg}.nt.fasta", taxon_id, proj_nt)
        write_fasta(proc_dir / f"sham_ucd_{seg}.cds.nt.fasta", taxon_id, proj_cds_nt)
        write_fasta(proc_dir / f"sham_ucd_{seg}.aa.fasta", taxon_id, proj_aa)

        seg_tracts = extract_tracts(proj_nt, seg)
        all_tracts.extend(seg_tracts)
        n_called_blocks = sum(1 for t in seg_tracts if t["tract_type"] == "CALLED")
        longest_block = max(
            (int(t["length_nt"]) for t in seg_tracts if t["tract_type"] == "CALLED"),
            default=0,
        )

        qc_rows.append({
            "segment": seg,
            "draft_id": draft_id,
            "taxon_id": taxon_id,
            "anchor_accession": anchor_acc,
            "protein_product": scfg["protein_name"],
            "raw_length_nt": raw_len,
            "anchor_length_nt": len(anchor_nt),
            "cds_start_1based": cds_s0 + 1,
            "cds_end_1based": cds_e0,
            "called_bases_nt": called_proj,
            "n_bases_nt": len(anchor_nt) - called_proj,
            "called_pct": round(called_pct, 2),
            "n_called_tracts": n_called_blocks,
            "longest_called_tract_nt": longest_block,
            "num_reads": num_reads,
            "mean_depth": round(mean_depth, 2),
            "max_depth": max_depth,
            "snps_vs_anchor": snps,
            "deletions_vs_anchor_nt": del_bases,
            "insertions_vs_anchor_events": ins_events,
            "nt_identity_vs_anchor_pct": round(anchor_nt_id, 2),
            "protein_length_aa": len(proj_aa),
            "called_residues_aa": aa_called,
            "called_residues_pct": round(aa_called_pct, 2),
            "internal_stops_masked_aa": internal_stops,
            "aa_identity_vs_anchor_pct": round(anchor_aa_id, 2),
            "orientation": strand_note,
            "qc_status": qc_status,
        })

        print(
            f"[{seg}] {draft_id}: raw={raw_len} nt, anchor={len(anchor_nt)} nt, "
            f"called={called_proj} ({called_pct:.2f}%), SNPs_vs_{anchor_acc}={snps}, "
            f"dels={del_bases}, ins={ins_events}, NT_id={anchor_nt_id:.2f}%, "
            f"AA={aa_called}/{len(proj_aa)} ({anchor_aa_id:.2f}% id) -> {qc_status}",
            file=sys.stderr,
        )

    with open(qc_dir / "draft_segment_qc.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)

    with open(qc_dir / "callable_tracts.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(
            fh,
            fieldnames=["segment", "tract_type", "start_1based", "end_1based", "length_nt"],
            delimiter="\t",
        )
        w.writeheader()
        w.writerows(all_tracts)

    with open(qc_dir / "anchor_variants.tsv", "w", newline="", encoding="utf-8") as fh:
        fields = [
            "segment", "anchor_accession", "anchor_pos_1based",
            "variant_type", "anchor_base", "draft_base",
        ]
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(variant_rows)

    return 0


if __name__ == "__main__":
    sys.exit(main())
