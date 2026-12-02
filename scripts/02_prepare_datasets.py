#!/usr/bin/env python3
"""Step 2: Build matched two-tier phylogenetic datasets (Tier 1 Simbu + Tier 2 EU-2026)."""
from __future__ import annotations

import argparse
import csv
import io
import re
import sys
from pathlib import Path

import yaml
from Bio import SeqIO

sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module

legacy_step1 = import_module("01_process_shamonda_drafts")
legacy_step2 = import_module("02_fetch_simbu_refs")


def safe_id(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", (text or "").strip()).strip("_") or "NA"


def write_records_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")


def write_tsv(path: Path, rows: list[dict[str, object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--config", default="configs/shamonda_phylo.yaml")
    ap.add_argument("--workdir", default=".")
    args = ap.parse_args()

    workdir = Path(args.workdir).resolve()
    cfg = yaml.safe_load((workdir / args.config).read_text(encoding="utf-8"))
    cache_dir = workdir / "references" / "ncbi"
    proc_dir = workdir / "results" / "processed"
    phylo_dir = workdir / "results" / "phylo"
    phylo_dir.mkdir(parents=True, exist_ok=True)

    qc_map: dict[tuple[str, str], dict[str, str]] = {}
    with open(workdir / "results" / "qc" / "irish_genome_qc.tsv", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            qc_map[(row["sample_id"], row["segment"])] = row

    tier1_eu_reps = set(cfg.get("tier1_eu2026_representatives", []))

    all_nt: dict[str, list[tuple[str, str]]] = {"L": [], "M": [], "S": []}
    all_aa: dict[str, list[tuple[str, str]]] = {"L": [], "M": [], "S": []}
    all_meta: dict[str, list[dict[str, object]]] = {"L": [], "M": [], "S": []}

    t1_aa: dict[str, list[tuple[str, str]]] = {"L": [], "M": [], "S": []}
    t1_meta: dict[str, list[dict[str, object]]] = {"L": [], "M": [], "S": []}

    t2_nt: dict[str, list[tuple[str, str]]] = {"L": [], "M": [], "S": []}
    t2_meta: dict[str, list[dict[str, object]]] = {"L": [], "M": [], "S": []}

    isolate_rows = []

    # 1. Add the 3 Irish 2026 query isolates
    for scfg in cfg["samples"]:
        sid = safe_id(scfg["sample_id"])
        for seg in ("L", "M", "S"):
            _, q_nt = legacy_step2.read_single_fasta(proc_dir / f"{sid}_{seg}.cds.nt.fasta")
            _, q_aa = legacy_step2.read_single_fasta(proc_dir / f"{sid}_{seg}.aa.fasta")
            q_qc = qc_map[(sid, seg)]
            meta_row = {
                "taxon_id": sid,
                "isolate_key": sid,
                "segment": seg,
                "accession": f"{sid}_{seg}",
                "virus": "Shamonda virus",
                "clade_group": "Ireland 2026 (Waterford / Kildare)",
                "status_group": "Query",
                "isolate": sid,
                "country": scfg.get("country", "Ireland"),
                "region": scfg.get("region", "Waterford / Kildare"),
                "year": str(scfg.get("year", "2026")),
                "host_raw": scfg.get("host", "Bos taurus"),
                "host_group": legacy_step2.categorize_host(scfg.get("host", "Bos taurus")),
                "cds_length_nt": len(q_nt),
                "protein_length_aa": len(q_aa),
                "called_pct": q_qc["called_pct"],
                "qc_status": q_qc["qc_status"],
                "display_label": f"{sid} (Ireland, 2026)",
            }
            all_nt[seg].append((sid, q_nt))
            all_aa[seg].append((sid, q_aa))
            all_meta[seg].append(meta_row)

            t1_aa[seg].append((sid, q_aa))
            t1_meta[seg].append(meta_row)

            t2_nt[seg].append((sid, q_nt))
            t2_meta[seg].append(meta_row)

        isolate_rows.append({
            "isolate_key": sid,
            "virus": "Shamonda virus",
            "clade_group": "Ireland 2026 (Waterford / Kildare)",
            "status_group": "Query",
            "isolate": sid,
            "country": scfg.get("country", "Ireland"),
            "region": scfg.get("region", "Waterford / Kildare"),
            "year": str(scfg.get("year", "2026")),
            "host_group": legacy_step2.categorize_host(scfg.get("host", "Bos taurus")),
            "acc_L": f"{sid}_L",
            "acc_M": f"{sid}_M",
            "acc_S": f"{sid}_S",
        })

    # 2. Load cached NCBI references and partition into Tier 1 (Simbu) & Tier 2 (EU-2026 + Historical SHAV)
    for entry in cfg["reference_panel"]:
        ikey = safe_id(entry["isolate_key"])
        clade = entry["clade_group"]
        is_eu2026 = clade in {"SHAV-EU2 (Europe 2026)", "SHAV-EU1 (Europe 2026)"}
        is_hist_shav = clade == "Shamonda (Historical)"

        in_tier1 = (not is_eu2026) or (ikey in tier1_eu_reps)
        in_tier2 = is_eu2026 or is_hist_shav

        status_grp = (
            "Mapping_Ref" if entry.get("is_mapping_ref")
            else ("Outgroup" if entry.get("is_outgroup") else "Reference")
        )
        parsed_meta_any = {}
        for seg in ("L", "M", "S"):
            acc = entry["accessions"][seg]
            gb_txt = legacy_step1.fetch_genbank_cached(acc, cache_dir)
            rec = SeqIO.read(io.StringIO(gb_txt), "genbank")
            min_aa = 140 if seg == "S" else (850 if seg == "M" else 1400)
            norm_nt, s0, e0, aa_seq = legacy_step1.find_primary_cds(str(rec.seq), rec, min_aa=min_aa)
            cds_nt = norm_nt[s0:e0]
            gmeta = legacy_step2.parse_gb_metadata(rec, entry)
            parsed_meta_any = gmeta

            disp = f"{entry['virus']} | {entry['isolate']} ({gmeta['country']}, {gmeta['year']})"
            meta_row = {
                "taxon_id": ikey,
                "isolate_key": ikey,
                "segment": seg,
                "accession": acc,
                "virus": entry["virus"],
                "clade_group": clade,
                "status_group": status_grp,
                "isolate": entry["isolate"],
                "country": gmeta["country"],
                "region": gmeta["country"],
                "year": gmeta["year"],
                "host_raw": gmeta["host"],
                "host_group": legacy_step2.categorize_host(gmeta["host"]),
                "cds_length_nt": len(cds_nt),
                "protein_length_aa": len(aa_seq),
                "called_pct": 100.0,
                "qc_status": "REFERENCE_COMPLETE",
                "display_label": disp,
            }
            all_nt[seg].append((ikey, cds_nt))
            all_aa[seg].append((ikey, aa_seq))
            all_meta[seg].append(meta_row)

            if in_tier1:
                t1_aa[seg].append((ikey, aa_seq))
                t1_meta[seg].append(meta_row)
            if in_tier2:
                t2_nt[seg].append((ikey, cds_nt))
                t2_meta[seg].append(meta_row)

        isolate_rows.append({
            "isolate_key": ikey,
            "virus": entry["virus"],
            "clade_group": clade,
            "status_group": status_grp,
            "isolate": entry["isolate"],
            "country": parsed_meta_any.get("country", entry["country"]),
            "region": parsed_meta_any.get("country", entry["country"]),
            "year": parsed_meta_any.get("year", entry["year"]),
            "host_group": legacy_step2.categorize_host(parsed_meta_any.get("host", entry["host"])),
            "acc_L": entry["accessions"]["L"],
            "acc_M": entry["accessions"]["M"],
            "acc_S": entry["accessions"]["S"],
        })

    # Write all outputs
    for seg in ("L", "M", "S"):
        d_all = phylo_dir / f"all_{seg}"
        write_records_fasta(d_all / "combined.cds.nt.fasta", all_nt[seg])
        write_records_fasta(d_all / "combined.aa.fasta", all_aa[seg])
        write_tsv(d_all / "taxa_metadata.tsv", all_meta[seg])

        d_t1 = phylo_dir / f"tier1_{seg}"
        write_records_fasta(d_t1 / "combined.aa.fasta", t1_aa[seg])
        write_tsv(d_t1 / "taxa_metadata.tsv", t1_meta[seg])

        d_t2 = phylo_dir / f"tier2_{seg}"
        write_records_fasta(d_t2 / "combined.cds.nt.fasta", t2_nt[seg])
        write_tsv(d_t2 / "taxa_metadata.tsv", t2_meta[seg])

    write_tsv(phylo_dir / "isolates_metadata.tsv", isolate_rows)
    print(
        f"Prepared datasets: all={len(isolate_rows)}, tier1={len(t1_aa['L'])}, tier2={len(t2_nt['L'])}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
