#!/usr/bin/env python3
"""Step 1: Parse, QC, and extract primary CDS/AA sequences for Irish 2026 Shamonda isolates."""
from __future__ import annotations

import argparse
import csv
import io
import sys
from pathlib import Path

import yaml
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module

legacy_step1 = import_module("01_process_shamonda_drafts")


def write_fasta(path: Path, header: str, seq: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(f">{header}\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i : i + 70] + "\n")


def project_to_anchor_cds(
    query_seq: str, anchor_norm: str, s0: int, e0: int
) -> tuple[str, str, int]:
    """Align complete/near-complete query segment to positive-sense anchor and extract exact CDS."""
    aln_q, aln_r = legacy_step1.align_draft_to_anchor(query_seq, anchor_norm)
    cds_chars: list[str] = []
    ref_pos = 0
    for q_ch, r_ch in zip(aln_q, aln_r):
        if r_ch != "-":
            if s0 <= ref_pos < e0:
                cds_chars.append("N" if q_ch == "-" else q_ch)
            ref_pos += 1
    cds_nt = "".join(cds_chars)
    trim_rem = len(cds_nt) % 3
    if trim_rem:
        cds_nt = cds_nt[:-trim_rem]
    aa_seq, internal_stops = legacy_step1.translate_ambiguous_cds(cds_nt)
    return cds_nt, aa_seq, internal_stops


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    cache_dir = workdir / "references" / "ncbi"
    proc_dir = workdir / "results" / "processed"
    qc_dir = workdir / "results" / "qc"
    proc_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    # Load mapping-reference anchors (OZ541464.1, OZ541465.1, OZ541466.1) for frame verification
    anchors: dict[str, tuple[str, int, int, str]] = {}
    for seg in ("L", "M", "S"):
        acc = cfg["segments"][seg]["anchor_accession"]
        gb_txt = legacy_step1.fetch_genbank_cached(acc, cache_dir)
        rec = SeqIO.read(io.StringIO(gb_txt), "genbank")
        min_aa = 140 if seg == "S" else (850 if seg == "M" else 1400)
        anchors[seg] = legacy_step1.find_primary_cds(str(rec.seq), rec, min_aa=min_aa)

    qc_rows = []
    for scfg in cfg["samples"]:
        sid = scfg["sample_id"]
        fa_path = workdir / scfg["fasta"]
        recs = dict(legacy_step1.parse_resilient_fasta(fa_path))

        for seg in ("L", "M", "S"):
            hdr = scfg["segment_headers"][seg]
            if hdr not in recs:
                raise KeyError(f"Expected header '{hdr}' not found in {fa_path} (found: {list(recs)})")
            seq = recs[hdr].upper()
            anchor_norm, s0, e0, _ = anchors[seg]
            cds_nt, aa_seq, internal_stops = project_to_anchor_cds(seq, anchor_norm, s0, e0)

            n_total = len(seq)
            n_ambig = sum(1 for c in seq if c not in "ACGT")
            called_pct = round(100.0 * (n_total - n_ambig) / n_total, 2) if n_total else 0.0
            cds_ambig = sum(1 for c in cds_nt if c not in "ACGT")

            write_fasta(proc_dir / f"{sid}_{seg}.cds.nt.fasta", f"{sid}_{seg}", cds_nt)
            write_fasta(proc_dir / f"{sid}_{seg}.aa.fasta", f"{sid}_{seg}", aa_seq)

            qc_rows.append({
                "sample_id": sid,
                "segment": seg,
                "fasta_header": hdr,
                "region": scfg.get("region", "Ireland"),
                "country": scfg.get("country", "Ireland"),
                "host": scfg.get("host", "Bos taurus"),
                "year": scfg.get("year", "2026"),
                "genome_length_nt": n_total,
                "n_ambiguous_nt": n_ambig,
                "called_pct": called_pct,
                "cds_length_nt": len(cds_nt),
                "cds_ambiguous_nt": cds_ambig,
                "protein_length_aa": len(aa_seq),
                "internal_stops": internal_stops,
                "qc_status": "COMPLETE_HIGH_CONFIDENCE" if called_pct >= 98.0 and internal_stops == 0 else "CHECK_QC",
            })
            print(
                f"  [QC] {sid}_{seg}: len={n_total} nt, N={n_ambig} ({called_pct:.2f}%), "
                f"CDS={len(cds_nt)} nt ({len(aa_seq)} aa), stops={internal_stops}",
                file=sys.stderr,
            )

    qc_tsv = qc_dir / "irish_genome_qc.tsv"
    with open(qc_tsv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(qc_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(qc_rows)

    print(f"Wrote QC summary ({len(qc_rows)} segments) -> {qc_tsv}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
