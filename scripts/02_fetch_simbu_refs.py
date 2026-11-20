#!/usr/bin/env python3
"""Step 2: Fetch & cache Simbu serogroup / Orthobunyavirus references and build per-segment datasets.

Ported and adapted from ahfitzpa/conifer_pest_virome/phase3/scripts/fetch_refs.py
and phylo_prepare.py for tripartite Orthobunyavirus genomes (L, M, S).

Caches raw GenBank records in `references/ncbi/` so subsequent runs are offline.
Writes per segment (`L`, `M`, `S`):
  results/phylo/{seg}/combined.cds.nt.fasta
  results/phylo/{seg}/combined.aa.fasta
  results/phylo/{seg}/taxa_metadata.tsv

Also writes a unified isolate-level metadata table (`results/phylo/isolates_metadata.tsv`)
with shared `isolate_key` IDs so L-vs-M reassortment tanglegrams and ML-vs-NJ
co-phylogenies have 1-to-1 matched tips.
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
from Bio import SeqIO
from Bio.Seq import Seq

# Import helper functions from Step 1
sys.path.insert(0, str(Path(__file__).resolve().parent))
from importlib import import_module

step1 = import_module("01_process_shamonda_drafts")


def safe_id(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9._-]+", "_", (text or "").strip()).strip("_") or "NA"


def read_single_fasta(path: Path) -> tuple[str, str]:
    recs = step1.parse_resilient_fasta(path)
    if not recs:
        raise ValueError(f"Empty FASTA: {path}")
    return recs[0]


def write_records_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        for hdr, seq in records:
            fh.write(f">{hdr}\n")
            for i in range(0, len(seq), 70):
                fh.write(seq[i : i + 70] + "\n")


def parse_gb_metadata(rec, fallback: dict) -> dict[str, str]:
    host = fallback.get("host", "Unknown")
    country = fallback.get("country", "Unknown")
    year = str(fallback.get("year", "NA"))
    isolate = fallback.get("isolate", "NA")

    for feat in getattr(rec, "features", []):
        if feat.type == "source":
            q = feat.qualifiers
            if "host" in q and q["host"][0]:
                host = q["host"][0]
            if "geo_loc_name" in q and q["geo_loc_name"][0]:
                country = q["geo_loc_name"][0].split(":")[0].strip()
            elif "country" in q and q["country"][0]:
                country = q["country"][0].split(":")[0].strip()
            if "collection_date" in q and q["collection_date"][0]:
                m = re.search(r"(19\d{2}|20\d{2})", q["collection_date"][0])
                if m:
                    year = m.group(1)
            if "isolate" in q and q["isolate"][0] and "(RefSeq)" not in isolate and "(Mapping Ref)" not in isolate:
                isolate = q["isolate"][0]
            elif "strain" in q and q["strain"][0] and "(RefSeq)" not in isolate:
                isolate = q["strain"][0]
    return {
        "host": host,
        "country": country,
        "year": year,
        "isolate": isolate,
    }


def categorize_host(host_raw: str) -> str:
    h = (host_raw or "").lower()
    if any(k in h for k in ["bos ", "cattle", "bovine", "calf", "cow", "bubalus", "buffalo"]):
        return "Bovine / Buffalo"
    if any(k in h for k in ["ovis", "sheep", "capra", "goat", "ruminant"]):
        return "Small ruminant"
    if any(k in h for k in ["culicoides", "midge"]):
        return "Culicoides midge"
    if any(k in h for k in ["culex", "aedes", "mosquito", "anopheles"]):
        return "Mosquito"
    if any(k in h for k in ["homo", "human"]):
        return "Human"
    if any(k in h for k in ["equus", "horse"]):
        return "Equine"
    return "Other / Unknown"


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

    # Read QC summary for UCD draft segments
    qc_by_seg = {}
    with open(workdir / "results" / "qc" / "draft_segment_qc.tsv", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            qc_by_seg[row["segment"]] = row

    isolate_rows = []
    per_seg_nt: dict[str, list[tuple[str, str]]] = {"L": [], "M": [], "S": []}
    per_seg_aa: dict[str, list[tuple[str, str]]] = {"L": [], "M": [], "S": []}
    per_seg_meta: dict[str, list[dict[str, object]]] = {"L": [], "M": [], "S": []}

    # 1. Add UCD query isolate first (using clean isolate_key `Sham_UCD_Draft` across segments!)
    sample_cfg = cfg["sample"]
    q_key = safe_id(sample_cfg["sample_id"])
    for seg in ["L", "M", "S"]:
        _, q_cds_nt = read_single_fasta(proc_dir / f"sham_ucd_{seg}.cds.nt.fasta")
        _, q_aa = read_single_fasta(proc_dir / f"sham_ucd_{seg}.aa.fasta")
        q_qc = qc_by_seg[seg]
        per_seg_nt[seg].append((q_key, q_cds_nt))
        per_seg_aa[seg].append((q_key, q_aa))
        per_seg_meta[seg].append({
            "taxon_id": q_key,
            "isolate_key": q_key,
            "segment": seg,
            "accession": sample_cfg["sample_id"] + f"_{seg}",
            "virus": "Shamonda virus (UCD Draft)",
            "clade_group": "Query (UCD Ireland)",
            "status_group": "Query",
            "isolate": sample_cfg["sample_id"],
            "country": sample_cfg["country"],
            "year": sample_cfg["year"],
            "host_raw": sample_cfg["host"],
            "host_group": categorize_host(sample_cfg["host"]),
            "cds_length_nt": len(q_cds_nt),
            "protein_length_aa": len(q_aa),
            "called_pct": q_qc["called_pct"],
            "qc_status": q_qc["qc_status"],
            "display_label": f"Sham_UCD_Draft ({sample_cfg['country']}, {sample_cfg['year']}) [{q_qc['called_pct']}% cov]",
        })

    isolate_rows.append({
        "isolate_key": q_key,
        "virus": "Shamonda virus (UCD Draft)",
        "clade_group": "Query (UCD Ireland)",
        "status_group": "Query",
        "country": sample_cfg["country"],
        "year": sample_cfg["year"],
        "host_group": categorize_host(sample_cfg["host"]),
        "acc_L": "Sham_UCD_Draft_L",
        "acc_M": "Sham_UCD_Draft_M",
        "acc_S": "Sham_UCD_Draft_S_rubbish",
    })

    # 2. Fetch and extract all tripartite reference isolates
    for entry in cfg["reference_panel"]:
        ikey = safe_id(entry["isolate_key"])
        status_grp = (
            "Mapping_Ref" if entry.get("is_mapping_ref")
            else ("Outgroup" if entry.get("is_outgroup") else "Reference")
        )
        parsed_meta_any = {}
        for seg in ["L", "M", "S"]:
            acc = entry["accessions"][seg]
            gb_txt = step1.fetch_genbank_cached(acc, cache_dir)
            rec = SeqIO.read(io.StringIO(gb_txt), "genbank")
            min_aa = 140 if seg == "S" else (850 if seg == "M" else 1400)
            norm_nt, s0, e0, aa_seq = step1.find_primary_cds(str(rec.seq), rec, min_aa=min_aa)
            cds_nt = norm_nt[s0:e0]
            gmeta = parse_gb_metadata(rec, entry)
            parsed_meta_any = gmeta

            disp = f"{entry['virus']} | {entry['isolate']} ({gmeta['country']}, {gmeta['year']}) [{acc}]"
            per_seg_nt[seg].append((ikey, cds_nt))
            per_seg_aa[seg].append((ikey, aa_seq))
            per_seg_meta[seg].append({
                "taxon_id": ikey,
                "isolate_key": ikey,
                "segment": seg,
                "accession": acc,
                "virus": entry["virus"],
                "clade_group": entry["clade_group"],
                "status_group": status_grp,
                "isolate": entry["isolate"],
                "country": gmeta["country"],
                "year": gmeta["year"],
                "host_raw": gmeta["host"],
                "host_group": categorize_host(gmeta["host"]),
                "cds_length_nt": len(cds_nt),
                "protein_length_aa": len(aa_seq),
                "called_pct": 100.0,
                "qc_status": "REFERENCE_COMPLETE",
                "display_label": disp,
            })

        print(
            f"  fetched {ikey:24s} ({entry['virus']:20s}, {parsed_meta_any.get('country','')}, "
            f"{parsed_meta_any.get('year','')}) L/M/S OK",
            file=sys.stderr,
        )
        isolate_rows.append({
            "isolate_key": ikey,
            "virus": entry["virus"],
            "clade_group": entry["clade_group"],
            "status_group": status_grp,
            "country": parsed_meta_any.get("country", entry["country"]),
            "year": parsed_meta_any.get("year", entry["year"]),
            "host_group": categorize_host(parsed_meta_any.get("host", entry["host"])),
            "acc_L": entry["accessions"]["L"],
            "acc_M": entry["accessions"]["M"],
            "acc_S": entry["accessions"]["S"],
        })

    # Write per-segment FASTAs and metadata TSVs
    for seg in ["L", "M", "S"]:
        seg_dir = phylo_dir / seg
        seg_dir.mkdir(parents=True, exist_ok=True)
        write_records_fasta(seg_dir / "combined.cds.nt.fasta", per_seg_nt[seg])
        write_records_fasta(seg_dir / "combined.aa.fasta", per_seg_aa[seg])
        with open(seg_dir / "taxa_metadata.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=list(per_seg_meta[seg][0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(per_seg_meta[seg])

    with open(phylo_dir / "isolates_metadata.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(isolate_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(isolate_rows)

    print(
        f"Prepared L, M, S datasets with {len(isolate_rows)} matched isolates -> {phylo_dir}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
