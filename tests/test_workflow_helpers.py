"""Offline unit tests for workflow utilities, demarcation logic, and repository integrity."""
from __future__ import annotations

import json
import re
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest
import shamonda_utils as utils

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_parse_resilient_fasta_standard_bare_and_leading_blanks(tmp_path: Path) -> None:
    standard = tmp_path / "std.fa"
    standard.write_text(">seq1 extra info\nacgt\nTGCA\n>seq2\nNNNN\n", encoding="utf-8")
    assert utils.parse_resilient_fasta(standard) == [("seq1", "ACGTTGCA"), ("seq2", "NNNN")]

    bare_with_blanks = tmp_path / "bare.fa"
    bare_with_blanks.write_text("\n\nSAMPLE_X\nACGT ACGT\n", encoding="utf-8")
    assert utils.parse_resilient_fasta(bare_with_blanks) == [("SAMPLE_X", "ACGTACGT")]

    empty = tmp_path / "empty.fa"
    empty.write_text("", encoding="utf-8")
    assert utils.parse_resilient_fasta(empty) == []

    no_header = tmp_path / "no_hdr.fa"
    no_header.write_text("ACGTACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Sequence data encountered before header"):
        utils.parse_resilient_fasta(no_header)


def test_reverse_complement_iupac() -> None:
    seq = "ACGTNRYKMSWBDHV-"
    assert utils.reverse_complement(seq) == "-BDHVWSKMRYNACGT"
    assert utils.reverse_complement(utils.reverse_complement(seq)) == seq


def test_translate_ambiguous_cds_stops_and_ambiguities() -> None:
    # ATG (M) GCT (A) TAA (terminal stop, excluded)
    aa, stops = utils.translate_ambiguous_cds("ATGGCTTAA")
    assert aa == "MA"
    assert stops == 0

    # ATG (M) TGA (internal stop -> X) ATN (ambiguous -> X) GCT (A) TAG (terminal stop)
    aa, stops = utils.translate_ambiguous_cds("ATGTGAATNGCTTAG")
    assert aa == "MXXA"
    assert stops == 1


def test_find_primary_cds_six_frame_fallback_strands_and_3prime_partial() -> None:
    # Coding frame 0 is stop-free (ATG..TAA); all five alternate frames contain stop codons
    orf_nt = "ATG" + "CTAGCTAATGCTCAT" * 3 + "TAA"
    expected_aa = "M" + "LANAH" * 3
    utr5 = "TAATAGTGA"
    utr3 = "TAGTGATAA"

    norm, s0, e0, aa = utils.find_primary_cds(utr5 + orf_nt + utr3, SimpleNamespace(features=[]), min_aa=10)
    assert norm[s0:e0] == orf_nt
    assert aa == expected_aa

    # Reverse-complemented (vRNA) input should normalize to positive sense
    vrna = utils.reverse_complement(utr5 + orf_nt + utr3)
    norm_rc, s0_rc, e0_rc, aa_rc = utils.find_primary_cds(vrna, SimpleNamespace(features=[]), min_aa=10)
    assert norm_rc[s0_rc:e0_rc] == orf_nt
    assert aa_rc == expected_aa

    # 3'-partial ORF without stop codon + 2 trailing nucleotides stays multiple-of-3
    partial = utr5 + "ATG" + "CTAGCTAATGCTCAT" * 3 + "CC"
    _, ps0, pe0, paa = utils.find_primary_cds(partial, SimpleNamespace(features=[]), min_aa=10)
    assert (pe0 - ps0) % 3 == 0
    assert paa == expected_aa


def test_project_aligned_cds_masks_deletions_and_counts_insertions() -> None:
    # Anchor: 0..15, CDS at [3, 15) = ATGGCTGCTTAA (12 nt)
    # Query has a 1-nt deletion at ref_pos=4 and a 2-nt insertion between ref_pos=6 and 7
    aln_r = "AAAATGG--CTGCTTAA"
    aln_q = "AAAA-GGCCCTGCTTAA"
    cds_nt, aa_seq, internal_stops, ins = utils.project_aligned_cds(aln_q, aln_r, s0=3, e0=15)
    assert cds_nt == "ANGGCTGCTTAA"
    assert aa_seq == "XAA"
    assert internal_stops == 0
    assert ins == 2


def test_light_gap_filter_threshold_and_error_guards(tmp_path: Path) -> None:
    in_fa = tmp_path / "aln.fa"
    out_fa = tmp_path / "trimmed.fa"
    # 10 sequences; col 0 has 1 gap (10%, kept), col 1 has 2 gaps (20%, dropped), col 2 has 0 gaps (kept)
    records = [(f"t{i}", ("-" if i == 0 else "A") + ("-" if i < 2 else "C") + "G") for i in range(10)]
    utils.write_records_fasta(in_fa, records)

    kept = utils.light_gap_filter(in_fa, out_fa, max_gap_frac=0.10)
    assert kept == 2
    out_recs = dict(utils.read_fasta(out_fa))
    assert out_recs["t0"] == "-G"
    assert out_recs["t5"] == "AG"

    empty_fa = tmp_path / "empty.fa"
    empty_fa.write_text("", encoding="utf-8")
    with pytest.raises(ValueError, match="Empty alignment"):
        utils.light_gap_filter(empty_fa, out_fa)

    ragged_fa = tmp_path / "ragged.fa"
    utils.write_records_fasta(ragged_fa, [("a", "ACGT"), ("b", "ACG")])
    with pytest.raises(ValueError, match="Unequal sequence lengths"):
        utils.light_gap_filter(ragged_fa, out_fa)


def test_classify_ictv_species_requires_taxon_match_and_threshold() -> None:
    shav_hit = {"virus": "Shamonda virus", "clade_group": "SHAV-EU2 (Europe 2026)", "aa_identity_pct": 99.6}
    assert "Shamonda virus" in utils.classify_ictv_species("L", shav_hit, shav_hit, aa_threshold=90.0)

    # Unrelated virus >=90% AA must NOT be mislabelled as Shamonda virus
    bunv_hit = {"virus": "Bunyamwera virus", "clade_group": "Simbu basal / Outgroup", "aa_identity_pct": 95.0}
    call_bunv = utils.classify_ictv_species("L", bunv_hit, bunv_hit, aa_threshold=90.0)
    assert call_bunv.startswith("Check")
    assert "Shamonda" not in call_bunv

    # Below 90% AA threshold must flag Check
    low_shav = {"virus": "Shamonda virus", "clade_group": "Shamonda (Historical)", "aa_identity_pct": 88.2}
    assert utils.classify_ictv_species("L", low_shav, low_shav, aa_threshold=90.0).startswith("Check")

    # Non-L segments check EU2 concordance
    assert utils.classify_ictv_species("M", shav_hit, shav_hit) == "Concordant SHAV-EU2 segment"
    eu1_hit = {"virus": "Shamonda virus", "clade_group": "SHAV-EU1 (Europe 2026)", "aa_identity_pct": 97.0}
    assert utils.classify_ictv_species("S", eu1_hit, eu1_hit) == "Check"


def test_parse_iqtree_report_single_and_partitioned(tmp_path: Path) -> None:
    single = tmp_path / "single.iqtree"
    single.write_text(
        "Input data: 22 sequences with 2100 amino-acid sites\n"
        "Best-fit model according to BIC: Q.pfam+I+G4\n"
        "Log-likelihood of the tree: -15234.567\n"
        "Bayesian information criterion (BIC) score: 31001.234\n"
        "Total wall-clock time used: 42.5 seconds\n",
        encoding="utf-8",
    )
    m = utils.parse_iqtree_report(single)
    assert m == {
        "model": "Q.pfam+I+G4",
        "n_sites": "2100",
        "n_taxa": "22",
        "log_likelihood": "-15234.567",
        "bic": "31001.234",
        "elapsed_seconds": "42.5",
    }

    part = tmp_path / "part.iqtree"
    part.write_text(
        "Input data: 34 sequences with 11900 nucleotide sites\n"
        "Best-fit model according to BIC: TIM3e+G4:L,HKY+F+I:M,K2P:S\n",
        encoding="utf-8",
    )
    mp = utils.parse_iqtree_report(part)
    assert mp["model"] == "TIM3e+G4:L,HKY+F+I:M,K2P:S"
    assert mp["n_sites"] == "11900"
    assert mp["bic"] == "NA"


def test_fetch_genbank_cached_rejects_truncated_and_writes_atomically(tmp_path: Path) -> None:
    acc = "TEST00001.1"
    gb_path = tmp_path / f"{acc}.gb"
    # Pre-existing truncated file (>100 bytes, missing '//' terminator) must be re-fetched
    gb_path.write_text("LOCUS       TEST00001  " + "A" * 150 + "\n", encoding="utf-8")

    complete_record = "LOCUS       TEST00001  100 bp ss-RNA\nDEFINITION  Test.\n" + (" " * 80) + "\n//\n"

    class _FakeResp:
        def __enter__(self) -> _FakeResp:
            return self

        def __exit__(self, *args: object) -> None:
            return None

        def read(self) -> bytes:
            return complete_record.encode("utf-8")

    with patch("urllib.request.urlopen", return_value=_FakeResp()) as mock_open, patch("time.sleep"):
        fetched = utils.fetch_genbank_cached(acc, tmp_path)
        assert fetched == complete_record
        assert mock_open.call_count == 1
        # Second call must hit local cache with zero network requests
        cached = utils.fetch_genbank_cached(acc, tmp_path)
        assert cached == complete_record
        assert mock_open.call_count == 1
        assert list(tmp_path.glob("*.tmp")) == []


def test_read_fasta_strips_whitespace_and_rejects_pre_header_data(tmp_path: Path) -> None:
    spaced = tmp_path / "spaced.fa"
    spaced.write_text(">seq1\nac gt\nTG CA\n", encoding="utf-8")
    assert utils.read_fasta(spaced) == [("seq1", "ACGTTGCA")]

    bad = tmp_path / "bad.fa"
    bad.write_text("STRAY_LINE\n>seq1\nACGT\n", encoding="utf-8")
    with pytest.raises(ValueError, match="Sequence data encountered before header"):
        utils.read_fasta(bad)


def test_restore_aligned_iupac_preserves_ambiguities() -> None:
    restored = utils.restore_aligned_iupac("AA-NTNG-C", "AARTYGC")
    assert restored == "AA-RTYG-C"

    with pytest.raises(ValueError, match="more bases"):
        utils.restore_aligned_iupac("ACGT", "ACG")

    with pytest.raises(ValueError, match="unaligned trailing bases"):
        utils.restore_aligned_iupac("ACG", "ACGT")


def test_light_gap_filter_rejects_zero_retained_columns(tmp_path: Path) -> None:
    in_fa = tmp_path / "all_gapped.fa"
    out_fa = tmp_path / "trimmed.fa"
    utils.write_records_fasta(in_fa, [("t1", "-A"), ("t2", "A-")])
    with pytest.raises(ValueError, match="No alignment columns retained"):
        utils.light_gap_filter(in_fa, out_fa, max_gap_frac=0.10)


def test_write_tsv_and_metadata_helpers(tmp_path: Path) -> None:
    out = tmp_path / "empty_with_hdr.tsv"
    utils.write_tsv(out, [], fieldnames=["a", "b"])
    assert out.read_text(encoding="utf-8").strip() == "a\tb"

    with pytest.raises(ValueError, match="Cannot write empty TSV"):
        utils.write_tsv(tmp_path / "bad.tsv", [])

    assert utils.safe_id(" Farm 1 / Ireland ") == "Farm_1_Ireland"
    assert utils.categorize_host("Bos taurus") == "Bovine / Buffalo"
    assert utils.categorize_host("Bubalus bubalis") == "Bovine / Buffalo"
    assert utils.categorize_host("Homo sapiens") == "Human"
    assert utils.categorize_host("Culicoides obsoletus") == "Culicoides midge"
    assert utils.categorize_host("") == "Other / Unknown"


def test_repo_has_no_orphaned_scripts() -> None:
    snakefile_txt = (REPO_ROOT / "Snakefile").read_text(encoding="utf-8")
    active_scripts = sorted(p for p in (REPO_ROOT / "scripts").iterdir() if p.suffix in {".py", ".R"})
    referenced = {p.name for p in active_scripts if p.name in snakefile_txt}
    # Allow shared Python modules imported directly by active scripts
    active_bodies = "\n".join(
        (REPO_ROOT / "scripts" / name).read_text(encoding="utf-8")
        for name in referenced
        if name.endswith(".py")
    )
    orphaned = [
        p.name
        for p in active_scripts
        if p.name not in referenced and f"import {p.stem}" not in active_bodies
    ]
    assert orphaned == [], f"Orphaned script(s) not referenced by Snakefile: {orphaned}"


def test_config_and_geojson_integrity() -> None:
    cfg_txt = (REPO_ROOT / "configs" / "shamonda_phylo.yaml").read_text(encoding="utf-8")
    readme_txt = (REPO_ROOT / "README.md").read_text(encoding="utf-8")
    snakefile_txt = (REPO_ROOT / "Snakefile").read_text(encoding="utf-8")

    sample_ids = re.findall(r'sample_id:\s*"([^"]+)"', cfg_txt)
    ikeys = re.findall(r'isolate_key:\s*"([^"]+)"', cfg_txt)
    accs = re.findall(r'accessions:\s*\{L:\s*"([^"]+)",\s*M:\s*"([^"]+)",\s*S:\s*"([^"]+)"\}', cfg_txt)
    flat_accs = [a for tup in accs for a in tup]
    reps_match = re.search(r"tier1_eu2026_representatives:\n((?:\s+-\s+\"[^\"]+\"\n)+)", cfg_txt)
    assert reps_match is not None
    reps = set(re.findall(r'"([^"]+)"', reps_match.group(1)))

    assert len(sample_ids) == 3
    for sid in sample_ids:
        assert sid in readme_txt, f"Sample ID {sid!r} missing from README.md"
        assert f"{sid}.fasta" in readme_txt, f"FASTA filename {sid}.fasta missing from README.md"

    assert "workflow.configfiles[-1]" in snakefile_txt
    assert len(ikeys) == 43
    assert len(set(ikeys)) == len(ikeys)
    assert len(flat_accs) == 129
    assert len(set(flat_accs)) == len(flat_accs)
    assert reps.issubset(set(ikeys))
    assert "is_mapping_ref: true" in cfg_txt

    geo = json.loads((REPO_ROOT / "data" / "europe_countries_50m.geojson").read_text(encoding="utf-8"))
    geo_names = {f["properties"]["name"] for f in geo["features"]}
    required_countries = {"Ireland", "Germany", "Netherlands", "Belgium", "France", "Switzerland", "Italy"}
    assert required_countries.issubset(geo_names)


def test_repo_has_no_hardcoded_personal_paths_or_email() -> None:
    personal_path_re = re.compile(r"/(?:home|Users)/[A-Za-z0-9._-]+/|/scratch/(?!\$\{?USER\}?)[A-Za-z0-9._-]+")
    active_mail_re = re.compile(r"(?m)^#SBATCH\s+--mail-user=")
    checked_paths = [
        REPO_ROOT / "submit_sonic.sh",
        REPO_ROOT / "run_local.sh",
        REPO_ROOT / "Snakefile",
        REPO_ROOT / "README.md",
        *sorted((REPO_ROOT / "scripts").glob("*.py")),
        *sorted((REPO_ROOT / "scripts").glob("*.R")),
        *sorted((REPO_ROOT / "tests").glob("*.py")),
    ]
    for path in checked_paths:
        txt = path.read_text(encoding="utf-8")
        assert not personal_path_re.search(txt), f"Hardcoded personal path found in {path.name}"
        assert not active_mail_re.search(txt), f"Uncommented SLURM --mail-user found in {path.name}"
