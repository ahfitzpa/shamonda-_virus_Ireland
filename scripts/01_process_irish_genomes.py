#!/usr/bin/env python3
"""Step 1: Parse, QC, and extract primary CDS/AA sequences for Irish 2026 Shamonda isolates."""
from __future__ import annotations

import argparse
import io
import sys
from pathlib import Path

import yaml
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
import shamonda_utils as utils

QC_FIELDNAMES = [
    "sample_id",
    "segment",
    "fasta_header",
    "region",
    "country",
    "host",
    "year",
    "orientation",
    "genome_length_nt",
    "n_ambiguous_nt",
    "called_pct",
    "cds_length_nt",
    "cds_ambiguous_nt",
    "cds_insertions_vs_anchor",
    "protein_length_aa",
    "internal_stops",
    "qc_status",
]


def project_to_anchor_cds(
    query_seq: str, anchor_norm: str, s0: int, e0: int
) -> tuple[str, str, int, int, str]:
    """Normalise strand against positive-sense anchor and project primary CDS."""
    aln_fwd_q, aln_fwd_r = utils.align_draft_to_anchor(query_seq, anchor_norm)
    fwd_matches = sum(1 for q, r in zip(aln_fwd_q, aln_fwd_r, strict=True) if q in "ACGT" and q == r)
    fwd_called = sum(1 for q in aln_fwd_q if q in "ACGT")

    if fwd_called > 0 and (fwd_matches / fwd_called) > 0.80:
        aln_q, aln_r = aln_fwd_q, aln_fwd_r
        orientation = "positive_cRNA"
    else:
        rc_query = utils.reverse_complement(query_seq)
        aln_rev_q, aln_rev_r = utils.align_draft_to_anchor(rc_query, anchor_norm)
        rev_matches = sum(1 for q, r in zip(aln_rev_q, aln_rev_r, strict=True) if q in "ACGT" and q == r)

        if rev_matches > fwd_matches:
            aln_q, aln_r = aln_rev_q, aln_rev_r
            orientation = "reverse_complemented_to_cRNA"
        else:
            aln_q, aln_r = aln_fwd_q, aln_fwd_r
            orientation = "positive_cRNA"

    cds_nt, aa_seq, internal_stops, insertions = utils.project_aligned_cds(aln_q, aln_r, s0, e0)
    return cds_nt, aa_seq, internal_stops, insertions, orientation


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    qc_cfg = cfg.get("qc_thresholds", {})
    min_called_pct = float(qc_cfg.get("min_called_pct", 98.0))
    max_internal_stops = int(qc_cfg.get("max_internal_stops", 0))

    cache_dir = workdir / "references" / "ncbi"
    proc_dir = workdir / "results" / "processed"
    qc_dir = workdir / "results" / "qc"
    proc_dir.mkdir(parents=True, exist_ok=True)
    qc_dir.mkdir(parents=True, exist_ok=True)

    # Load mapping-reference anchors for coordinate and reading-frame verification
    anchors: dict[str, tuple[str, int, int, str]] = {}
    for seg in ("L", "M", "S"):
        acc = cfg["segments"][seg]["anchor_accession"]
        gb_txt = utils.fetch_genbank_cached(acc, cache_dir)
        rec = SeqIO.read(io.StringIO(gb_txt), "genbank")
        min_aa = 140 if seg == "S" else (850 if seg == "M" else 1400)
        anchors[seg] = utils.find_primary_cds(str(rec.seq), rec, min_aa=min_aa)

    qc_rows: list[dict[str, object]] = []
    for scfg in cfg["samples"]:
        sid = utils.safe_id(scfg["sample_id"])
        fa_path = workdir / scfg["fasta"]
        recs: dict[str, str] = {}
        for rec_hdr, rec_seq in utils.parse_resilient_fasta(fa_path):
            if rec_hdr in recs:
                raise ValueError(f"Duplicate FASTA header '{rec_hdr}' in {fa_path}")
            recs[rec_hdr] = rec_seq

        for seg in ("L", "M", "S"):
            hdr = scfg["segment_headers"][seg]
            if hdr not in recs:
                raise KeyError(f"Expected header '{hdr}' not found in {fa_path} (found: {list(recs)})")
            seq = recs[hdr].upper()
            anchor_norm, s0, e0, _ = anchors[seg]
            cds_nt, aa_seq, internal_stops, insertions, orientation = project_to_anchor_cds(
                seq, anchor_norm, s0, e0
            )

            n_total = len(seq)
            n_ambig = sum(1 for c in seq if c not in "ACGT")
            called_pct = round(100.0 * (n_total - n_ambig) / n_total, 2) if n_total else 0.0
            cds_ambig = sum(1 for c in cds_nt if c not in "ACGT")
            passes_qc = called_pct >= min_called_pct and internal_stops <= max_internal_stops

            utils.write_fasta(proc_dir / f"{sid}_{seg}.cds.nt.fasta", f"{sid}_{seg}", cds_nt)
            utils.write_fasta(proc_dir / f"{sid}_{seg}.aa.fasta", f"{sid}_{seg}", aa_seq)

            if orientation != "positive_cRNA":
                print(
                    f"  [WARN] {sid}_{seg}: reverse-complemented input to match positive-sense anchor",
                    file=sys.stderr,
                )
            if insertions > 0:
                print(
                    f"  [WARN] {sid}_{seg}: {insertions} inserted base(s) relative to anchor CDS skipped during projection",
                    file=sys.stderr,
                )

            qc_rows.append({
                "sample_id": sid,
                "segment": seg,
                "fasta_header": hdr,
                "region": scfg.get("region", "Ireland"),
                "country": scfg.get("country", "Ireland"),
                "host": scfg.get("host", "Bos taurus"),
                "year": scfg.get("year", "2026"),
                "orientation": orientation,
                "genome_length_nt": n_total,
                "n_ambiguous_nt": n_ambig,
                "called_pct": called_pct,
                "cds_length_nt": len(cds_nt),
                "cds_ambiguous_nt": cds_ambig,
                "cds_insertions_vs_anchor": insertions,
                "protein_length_aa": len(aa_seq),
                "internal_stops": internal_stops,
                "qc_status": "COMPLETE_HIGH_CONFIDENCE" if passes_qc else "CHECK_QC",
            })
            print(
                f"  [QC] {sid}_{seg}: len={n_total} nt, N={n_ambig} ({called_pct:.2f}%), "
                f"CDS={len(cds_nt)} nt ({len(aa_seq)} aa), stops={internal_stops}, "
                f"ins={insertions}, orient={orientation}",
                file=sys.stderr,
            )

    qc_tsv = qc_dir / "irish_genome_qc.tsv"
    utils.write_tsv(qc_tsv, qc_rows, fieldnames=QC_FIELDNAMES)
    print(f"Wrote QC summary ({len(qc_rows)} segments) -> {qc_tsv}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
