"""Shared sequence I/O, GenBank cache, ORF/translation, and diagnostic utilities."""
from __future__ import annotations

import csv
import re
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

IUPAC_NT = frozenset("ACGTRYKMSWBDHVN-")

_COMPLEMENT_TABLE = str.maketrans(
    "ACGTRYKMSWBDHVNacgtrykmswbdhvn-",
    "TGCAYRMKSWVHDBNtgcayrmkswvhdbn-",
)

_STOP_CODONS = frozenset({"TAA", "TAG", "TGA"})

_STANDARD_CODON_TABLE: dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y",
    "TGT": "C", "TGC": "C", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def safe_id(text: str) -> str:
    """Sanitise an identifier for FASTA headers and tree labels."""
    return re.sub(r"[^A-Za-z0-9._-]+", "_", (text or "").strip()).strip("_") or "NA"


def reverse_complement(seq: str) -> str:
    """Return the IUPAC-aware reverse complement of a nucleotide sequence."""
    return seq.translate(_COMPLEMENT_TABLE)[::-1]


def _parse_fasta(path: Path, *, allow_bare_header: bool) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    seen_non_empty = False

    with open(path, encoding="utf-8", errors="ignore") as fh:
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            is_first_line = not seen_non_empty
            seen_non_empty = True
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks).upper()))
                header = line[1:].strip().split()[0]
                chunks = []
            elif allow_bare_header and is_first_line and header is None and set(line.upper()) - IUPAC_NT:
                # First non-empty line is a bare identifier without leading '>'
                header = line.split()[0]
                chunks = []
            else:
                if header is None:
                    raise ValueError(f"Sequence data encountered before header in {path}")
                chunks.append(re.sub(r"\s+", "", line))
    if header is not None:
        records.append((header, "".join(chunks).upper()))
    return records


def parse_resilient_fasta(path: Path) -> list[tuple[str, str]]:
    """Parse FASTA, tolerating a missing '>' on the first non-empty header line."""
    return _parse_fasta(path, allow_bare_header=True)


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Read a standard FASTA file into (header_id, UPPER_SEQ) tuples."""
    return _parse_fasta(path, allow_bare_header=False)


def read_single_fasta(path: Path) -> tuple[str, str]:
    """Read the first record from a FASTA file, raising if empty."""
    recs = parse_resilient_fasta(path)
    if not recs:
        raise ValueError(f"Empty FASTA: {path}")
    return recs[0]


def write_fasta(path: Path, header: str, seq: str, wrap: int = 70) -> None:
    """Write a single wrapped FASTA record."""
    write_records_fasta(path, [(header, seq)], wrap=wrap)


def write_records_fasta(
    path: Path, records: Sequence[tuple[str, str]], wrap: int = 70
) -> None:
    """Write multiple wrapped FASTA records."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines: list[str] = []
    for hdr, seq in records:
        lines.append(f">{hdr}\n")
        if seq:
            lines.extend(f"{seq[i : i + wrap]}\n" for i in range(0, len(seq), wrap))
    with open(path, "w", encoding="utf-8") as fh:
        fh.writelines(lines)


def write_tsv(
    path: Path,
    rows: Sequence[Mapping[str, object]],
    fieldnames: Sequence[str] | None = None,
) -> None:
    """Write a tab-separated table, safely handling empty row sequences."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows and not fieldnames:
        raise ValueError(f"Cannot write empty TSV without fieldnames: {path}")
    cols = list(fieldnames) if fieldnames is not None else list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def _is_complete_genbank(txt: str) -> bool:
    return len(txt) > 100 and "LOCUS" in txt and "\n//" in txt


def fetch_genbank_cached(acc: str, cache_dir: Path) -> str:
    """Fetch a GenBank record from NCBI E-utilities with atomic local caching."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    gb_path = cache_dir / f"{acc}.gb"
    if gb_path.exists():
        cached = gb_path.read_text(encoding="utf-8", errors="ignore")
        if _is_complete_genbank(cached):
            return cached

    encoded_acc = urllib.parse.quote(acc, safe="._-")
    url = (
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        f"?db=nuccore&id={encoded_acc}&rettype=gb&retmode=text"
    )
    last_err: Exception | None = None
    for attempt in range(5):
        try:
            with urllib.request.urlopen(url, timeout=60) as resp:
                txt = resp.read().decode("utf-8", "ignore")
            if _is_complete_genbank(txt):
                with tempfile.NamedTemporaryFile(
                    mode="w",
                    encoding="utf-8",
                    dir=cache_dir,
                    prefix=f".{acc}.",
                    suffix=".tmp",
                    delete=False,
                ) as tmp_fh:
                    tmp_fh.write(txt)
                    tmp_path = Path(tmp_fh.name)
                tmp_path.replace(gb_path)
                time.sleep(0.42)
                return txt
        except (urllib.error.URLError, TimeoutError, OSError) as exc:
            last_err = exc
        time.sleep(1.2 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch GenBank record {acc}: {last_err}")


def translate_ambiguous_cds(cds_nt: str) -> tuple[str, int]:
    """Translate codon-by-codon, mapping ambiguous codons or internal stops to 'X'."""
    aa_out: list[str] = []
    internal_stops = 0
    n_codons = len(cds_nt) // 3
    for idx in range(n_codons):
        codon = cds_nt[idx * 3 : (idx + 1) * 3].upper()
        if codon in _STOP_CODONS:
            if idx == n_codons - 1:
                break
            internal_stops += 1
            aa_out.append("X")
        else:
            aa_out.append(_STANDARD_CODON_TABLE.get(codon, "X"))
    return "".join(aa_out), internal_stops


def _translate_frame_full(seq_nt: str) -> str:
    n_codons = len(seq_nt) // 3
    out: list[str] = []
    for idx in range(n_codons):
        codon = seq_nt[idx * 3 : (idx + 1) * 3]
        if codon in _STOP_CODONS:
            out.append("*")
        else:
            out.append(_STANDARD_CODON_TABLE.get(codon, "X"))
    return "".join(out)


def find_primary_cds(seq_str: str, rec: Any, min_aa: int = 150) -> tuple[str, int, int, str]:
    """Return (positive_sense_nt_seq, cds_start_0based, cds_end_0based, aa_seq).

    Uses GenBank CDS annotations if present and sufficiently long (honouring
    `codon_start` on 5'-partial records and skipping overlapping S-segment NSs);
    otherwise scans all 6 reading frames for the longest primary Orthobunyavirus
    ORF and normalises to positive sense.
    """
    seq_upper = seq_str.upper()

    best_feat: tuple[int, str, int, int, str] | None = None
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
            rc_seq = reverse_complement(seq_upper)
            seq_len = len(seq_upper)
            rs0 = seq_len - e0 + offset
            re0 = seq_len - s0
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

    # Unannotated assembly fallback: scan all 6 reading frames for longest ORF
    best_orf: tuple[int, str, str, int, int, str] | None = None
    for strand_label, cand_seq in [("+", seq_upper), ("-", reverse_complement(seq_upper))]:
        n = len(cand_seq)
        for frame in range(3):
            sub_len = ((n - frame) // 3) * 3
            aa_full = _translate_frame_full(cand_seq[frame : frame + sub_len])
            pos_aa = 0
            chunks = aa_full.split("*")
            for chunk_idx, chunk in enumerate(chunks):
                has_stop = chunk_idx < len(chunks) - 1
                m_idx = chunk.find("M")
                if m_idx != -1 and (len(chunk) - m_idx) >= min_aa:
                    orf_aa = chunk[m_idx:]
                    s0 = frame + (pos_aa + m_idx) * 3
                    e0 = s0 + len(orf_aa) * 3 + (3 if has_stop else 0)
                    if best_orf is None or len(orf_aa) > best_orf[0]:
                        best_orf = (len(orf_aa), strand_label, cand_seq, s0, e0, orf_aa)
                elif len(chunk) >= min_aa:
                    s0 = frame + pos_aa * 3
                    e0 = s0 + len(chunk) * 3 + (3 if has_stop else 0)
                    if best_orf is None or len(chunk) > best_orf[0]:
                        best_orf = (len(chunk), strand_label, cand_seq, s0, e0, chunk)
                pos_aa += len(chunk) + 1

    if best_orf is None:
        raise RuntimeError("Could not identify primary ORF in reference sequence")
    _, _, norm_seq, s0, e0, aa = best_orf
    return norm_seq, s0, e0, aa


def restore_aligned_iupac(aligned_clean: str, original_seq: str) -> str:
    """Restore original IUPAC ambiguity codes onto non-gap positions of an alignment."""
    orig_iter = iter(original_seq)
    restored: list[str] = []
    for ch in aligned_clean:
        if ch == "-":
            restored.append("-")
        else:
            try:
                restored.append(next(orig_iter))
            except StopIteration as exc:
                raise ValueError("Aligned sequence has more bases than original sequence") from exc
    if next(orig_iter, None) is not None:
        raise ValueError("Original sequence has unaligned trailing bases")
    return "".join(restored)


def align_draft_to_anchor(draft_seq: str, anchor_seq: str) -> tuple[str, str]:
    """Global alignment of a query sequence to its mapping-reference segment.

    Gives 'N' zero mismatch penalty against ACGT so N-masked tracts stay
    co-linear with the reference rather than opening artificial gaps, while
    preserving non-N IUPAC ambiguity codes in the returned alignment.
    """
    draft_upper = re.sub(r"[\s-]+", "", draft_seq.upper())
    anchor_upper = re.sub(r"[\s-]+", "", anchor_seq.upper())

    if len(draft_upper) == len(anchor_upper):
        matches = sum(1 for d, r in zip(draft_upper, anchor_upper, strict=True) if d != "N" and d == r)
        called = sum(1 for d in draft_upper if d in "ACGT")
        if called > 0 and matches / called > 0.90:
            return draft_upper, anchor_upper

    import numpy as np
    from Bio import Align

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    alphabet = "ACGTN"
    mat = np.full((5, 5), -1.0)
    for i in range(4):
        mat[i, i] = 2.0
        mat[i, 4] = 0.0
        mat[4, i] = 0.0
    mat[4, 4] = 0.0
    aligner.substitution_matrix = Align.substitution_matrices.Array(alphabet, dims=2, data=mat)
    aligner.open_gap_score = -6.0
    aligner.extend_gap_score = -1.5

    d_clean = "".join(c if c in "ACGTN" else "N" for c in draft_upper)
    r_clean = "".join(c if c in "ACGTN" else "N" for c in anchor_upper)
    aln = aligner.align(d_clean, r_clean)[0]
    return restore_aligned_iupac(aln[0], draft_upper), restore_aligned_iupac(aln[1], anchor_upper)


def project_aligned_cds(
    aln_q: str, aln_r: str, s0: int, e0: int
) -> tuple[str, str, int, int]:
    """Project an aligned query onto anchor CDS coordinates [s0, e0).

    Returns (cds_nt, aa_seq, internal_stops, insertions_in_cds).
    """
    cds_chars: list[str] = []
    ref_pos = 0
    insertions_in_cds = 0
    for q_ch, r_ch in zip(aln_q, aln_r, strict=True):
        if r_ch == "-":
            if s0 < ref_pos < e0:
                insertions_in_cds += 1
        else:
            if s0 <= ref_pos < e0:
                cds_chars.append("N" if q_ch == "-" else q_ch)
            ref_pos += 1
    cds_nt = "".join(cds_chars)
    trim_rem = len(cds_nt) % 3
    if trim_rem:
        cds_nt = cds_nt[:-trim_rem]
    aa_seq, internal_stops = translate_ambiguous_cds(cds_nt)
    return cds_nt, aa_seq, internal_stops, insertions_in_cds


def parse_gb_metadata(rec: Any, fallback: Mapping[str, Any]) -> dict[str, str]:
    """Extract host, country, year, and isolate from a GenBank source feature."""
    host = str(fallback.get("host", "Unknown"))
    country = str(fallback.get("country", "Unknown"))
    year = str(fallback.get("year", "NA"))
    isolate = str(fallback.get("isolate", "NA"))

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
            if (
                "isolate" in q
                and q["isolate"][0]
                and "(RefSeq)" not in isolate
                and "(Mapping Ref)" not in isolate
            ):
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
    """Map raw host strings to standardised plotting categories."""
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


def resolve_mapping_ref_id(cfg: Mapping[str, Any]) -> str:
    """Locate the isolate_key flagged `is_mapping_ref: true` in reference_panel."""
    for entry in cfg.get("reference_panel", []):
        if entry.get("is_mapping_ref"):
            return safe_id(str(entry["isolate_key"]))
    raise ValueError("No entry with is_mapping_ref: true found in reference_panel")


def classify_ictv_species(
    segment: str,
    top_nt_hit: Mapping[str, Any],
    top_aa_hit: Mapping[str, Any],
    aa_threshold: float = 90.0,
) -> str:
    """Assign an ICTV species demarcation or segment concordance call."""
    if segment == "L":
        aa_id = float(top_aa_hit["aa_identity_pct"])
        virus_l = str(top_aa_hit.get("virus", "")).lower()
        clade_l = str(top_aa_hit.get("clade_group", "")).lower()
        is_shav = "shamonda" in virus_l or "shav" in clade_l
        is_sbv_complex = is_shav or any(
            k in virus_l for k in ("schmallenberg", "sathuperi", "douglas")
        )
        if aa_id >= aa_threshold and is_shav:
            return (
                f"Orthobunyavirus schmallenbergense (Shamonda virus; L-RdRp >={aa_threshold:.1f}% AA)"
            )
        if aa_id >= aa_threshold and is_sbv_complex:
            return (
                f"Orthobunyavirus schmallenbergense ({top_aa_hit.get('virus', 'NA')}; "
                f"L-RdRp >={aa_threshold:.1f}% AA)"
            )
        return f"Check (top L-RdRp AA hit: {top_aa_hit.get('virus', 'NA')} {aa_id:.1f}%)"
    if top_nt_hit.get("clade_group") == "SHAV-EU2 (Europe 2026)":
        return "Concordant SHAV-EU2 segment"
    return "Check"


def light_gap_filter(in_aln: Path, out_aln: Path, max_gap_frac: float = 0.10) -> int:
    """Keep alignment columns whose gap fraction is at most max_gap_frac."""
    recs = read_fasta(in_aln)
    if not recs:
        raise ValueError(f"Empty alignment passed to light_gap_filter: {in_aln}")
    n_seq = len(recs)
    aln_len = len(recs[0][1])
    if any(len(s) != aln_len for _, s in recs):
        raise ValueError(f"Unequal sequence lengths in alignment: {in_aln}")
    keep = [
        i for i in range(aln_len)
        if sum(1 for _, s in recs if s[i] == "-") / n_seq <= max_gap_frac
    ]
    if not keep:
        raise ValueError(
            f"No alignment columns retained at max_gap_frac={max_gap_frac} in {in_aln}"
        )
    filtered = [(h, "".join(s[i] for i in keep)) for h, s in recs]
    write_records_fasta(out_aln, filtered)
    return len(keep)


IQ_PATTERNS = {
    "model": r"(?:Best-fit model(?:\s+according\s+to\s+\w+)?|Model of evolution):\s*(\S+)",
    "n_sites": r"Input data:\s*\d+\s+sequences\s+with\s+(\d+)\s+",
    "n_taxa": r"Input data:\s*(\d+)\s+sequences",
    "log_likelihood": r"Log-likelihood of the tree:\s*([-0-9.]+)",
    "bic": r"Bayesian information criterion \(BIC\) score:\s*([-0-9.]+)",
    "elapsed_seconds": r"Total wall-clock time used:\s*([0-9.]+)",
}


def parse_iqtree_report(iqtree_path: Path) -> dict[str, str]:
    """Parse summary metrics from an IQ-TREE 2 `.iqtree` report file."""
    txt = iqtree_path.read_text(encoding="utf-8", errors="ignore")
    metrics: dict[str, str] = {}
    for key, pat in IQ_PATTERNS.items():
        m = re.search(pat, txt, re.MULTILINE | re.IGNORECASE)
        metrics[key] = m.group(1) if m else "NA"
    return metrics
