"""
Unit tests for MGE handling (bofasa.mge): parsing of user-provided MGE coordinates,
geNomad result conversion, MGE protein assignment, extraction of MGEs as separate
genomes, and the sample-name / metadata helpers used downstream.
"""
import logging
import os

import pytest

from bofasa import mge


LOG = logging.getLogger("test_mge")


def _write(path, text):
    with open(path, "w") as handle:
        handle.write(text)
    return str(path)


@pytest.fixture
def genome(tmp_path):
    """A two-contig genome with a proteome and BED file (1-based gene coordinates)."""
    contig1 = "A" * 50 + "C" * 50 + "G" * 100  # 200 bp
    contig2 = "T" * 80  # 80 bp
    fna = _write(tmp_path / "S1.fna", f">ctg1\n{contig1}\n>ctg2\n{contig2}\n")
    genes = [
        ("ctg1", 1, 30, "g1", "+"),
        ("ctg1", 40, 70, "g2", "+"),   # spans region boundary at 50/51
        ("ctg1", 80, 120, "g3", "-"),
        ("ctg1", 150, 190, "g4", "+"),
        ("ctg2", 10, 60, "g5", "+"),
    ]
    bed = _write(tmp_path / "S1.bed", "".join(f"{c}\t{s}\t{e}\t{g}\t1\t{st}\n" for c, s, e, g, st in genes))
    faa = _write(tmp_path / "S1.faa", "".join(f">{g} {c} {s} {e} {st}\nMK{g.upper()}\n" for c, s, e, g, st in genes))
    return {"fna": fna, "bed": bed, "faa": faa}


# ---------------------------------------------------------------------------
# Coordinates file parsing
# ---------------------------------------------------------------------------

def test_build_sample_aliases():
    aliases = mge.build_sample_aliases(
        ["dir/Genome_A.fna", "Genome_B.gbk", "notes.txt"], ["annot/Prokka_C/"]
    )
    assert aliases["Genome_A"] == "Genome_A"
    assert aliases["Genome_A.fna"] == "Genome_A"
    assert aliases["dir/Genome_A.fna"] == "Genome_A"
    assert aliases["Genome_B.gbk"] == "Genome_B"
    assert aliases["Prokka_C"] == "Prokka_C"
    assert aliases["annot/Prokka_C"] == "Prokka_C"
    assert "notes" not in aliases


def test_parse_coordinates_file(tmp_path):
    aliases = mge.build_sample_aliases(["g/S1.fna", "g/S2.gbk"], ["ann/S3"])
    coords = _write(tmp_path / "coords.tsv", (
        "# a comment\n"
        "genome\tcontig\tstart\tend\tlabel\n"
        "S1\tctg1\t51\t100\tPlasmid\n"
        "\n"
        "S2.gbk\tchr\tNA\tNA\tplasmid\n"
        "S3\tc5\t1\t10\tPHAGE\n"
    ))
    regions, errors = mge.parse_mge_coordinates_file(coords, aliases)
    assert errors == []
    assert [(r.sample, r.contig, r.start, r.end, r.mge_type) for r in regions] == [
        ("S1", "ctg1", 51, 100, "plasmid"),
        ("S2", "chr", None, None, "plasmid"),
        ("S3", "c5", 1, 10, "phage"),
    ]
    assert regions[1].whole_contig


def test_parse_coordinates_file_errors(tmp_path):
    aliases = mge.build_sample_aliases(["S1.fna"], [])
    coords = _write(tmp_path / "coords.tsv", (
        "S1\tctg1\t10\t5\tplasmid\n"
        "Unknown\tctg1\t1\t5\tplasmid\n"
        "S1\tctg1\t1\t5\tICE\n"
        "S1\tctg1\tNA\t5\tphage\n"
        "S1\tctg1\t0\t5\tphage\n"
        "S1\tctg1\t1\n"
    ))
    regions, errors = mge.parse_mge_coordinates_file(coords, aliases)
    assert regions == []
    joined = "\n".join(errors)
    assert "line 1: end (5) is smaller than start (10)" in joined
    assert "line 2: genome 'Unknown'" in joined
    assert "line 3: invalid MGE label 'ICE' - must be one of: plasmid, phage" in joined
    assert "line 4: start/end" in joined
    assert "line 5: start must be at least 1" in joined
    assert "line 6: expected 5" in joined


@pytest.mark.parametrize("label,expected", [
    ("phage", "phage"), ("plasmid", "plasmid"), ("Plasmid", "plasmid"), (" PHAGE ", "phage"),
    ("ICE", None), ("island", None), ("prophage", None), ("", None),
])
def test_normalize_mge_label(label, expected):
    mge_type, error = mge.normalize_mge_label(label)
    assert mge_type == expected
    assert (error is None) == (expected is not None)


def test_validate_regions_against_genome(genome):
    regions = [
        mge.MGERegion("S1", "ctg1", 51, 100, "plasmid"),
        mge.MGERegion("S1", "missing", 1, 10, "plasmid"),
        mge.MGERegion("S1", "ctg2", 1, 500, "phage"),
        mge.MGERegion("S2", "ctg1", 1, 10, "phage"),
    ]
    errors = mge.validate_mge_regions(regions, {"S1": genome["fna"]}, {"S1": genome["bed"]})
    assert len(errors) == 3
    assert any("contig 'missing' not found" in e for e in errors)
    assert any("extends beyond the end of contig 'ctg2' (length 80)" in e for e in errors)
    assert any("S2: genome was not successfully processed" in e for e in errors)


def test_validate_regions_overlaps(genome):
    regions = [
        mge.MGERegion("S1", "ctg1", 51, 100, "plasmid"),
        mge.MGERegion("S1", "ctg1", 90, 150, "phage"),
        mge.MGERegion("S1", "ctg2", None, None, "plasmid"),
    ]
    wgs, beds = {"S1": genome["fna"]}, {"S1": genome["bed"]}
    assert mge.validate_mge_regions(regions, wgs, beds) == []
    errors = mge.validate_mge_regions(regions, wgs, beds, require_no_overlaps=True)
    assert len(errors) == 1 and "overlap" in errors[0]


# ---------------------------------------------------------------------------
# Sample names
# ---------------------------------------------------------------------------

def test_find_mge_like_sample_names():
    names = ["Ecoli", "Ecoli_phage_1", "Kp_Plasmid_12", "Saureus_ICE_3", "Bsub_phage", "Kp_plasmid_free"]
    assert mge.find_mge_like_sample_names(names) == ["Ecoli_phage_1", "Kp_Plasmid_12"]


def test_extracted_mge_ids_and_parsing():
    ids = {"A", "A_phage_1", "A_plasmid_2", "B_phage_1", "A_ICE_1"}
    # B is not a sample, so B_phage_1 is not an extracted MGE of it; ICE is not an MGE type
    assert mge.extracted_mge_ids(ids) == {"A_phage_1", "A_plasmid_2"}
    assert mge.parse_extracted_mge_id("Staph_aureus_plasmid_3") == ("Staph_aureus", "plasmid")
    assert mge.parse_extracted_mge_id("Staph_aureus_ICE_3") is None
    assert mge.parse_extracted_mge_id("Staph_aureus") is None


# ---------------------------------------------------------------------------
# geNomad results
# ---------------------------------------------------------------------------

def test_load_genomad_mge_regions(tmp_path):
    summary = tmp_path / "S1" / "S1_summary"
    summary.mkdir(parents=True)
    _write(summary / "S1_plasmid_summary.tsv", "seq_name\tlength\ttopology\nctg2\t80\tNo terminal repeats\n")
    _write(summary / "S1_virus_summary.tsv", (
        "seq_name\tlength\ttopology\tcoordinates\n"
        "ctg1|provirus_51_100\t50\tProvirus\t51-100\n"
        "ctg3\t300\tNo terminal repeats\tNA\n"
    ))
    regions = mge.load_genomad_mge_regions(str(tmp_path / "S1"), "S1")
    assert [(r.contig, r.start, r.end, r.mge_type, r.name) for r in regions] == [
        ("ctg2", None, None, "plasmid", "ctg2"),
        ("ctg1", 51, 100, "phage", "ctg1|provirus_51_100"),
        ("ctg3", None, None, "phage", "ctg3"),
    ]


def test_load_genomad_mge_regions_missing(tmp_path):
    (tmp_path / "S1").mkdir()
    with pytest.raises(FileNotFoundError):
        mge.load_genomad_mge_regions(str(tmp_path / "S1"), "S1")


# ---------------------------------------------------------------------------
# Protein listing
# ---------------------------------------------------------------------------

def test_assign_proteins_and_listing_round_trip(genome, tmp_path):
    regions = [
        mge.MGERegion("S1", "ctg1", 51, 100, "plasmid"),
        mge.MGERegion("S1", "ctg1", 60, 140, "phage"),
        mge.MGERegion("S1", "ctg2", None, None, "plasmid"),
    ]
    entries = mge.assign_proteins_to_mge_regions(regions, {"S1": genome["bed"]})
    assert sorted(entries) == sorted([
        ("S1", "g2", "plasmid"), ("S1", "g3", "plasmid"),
        ("S1", "g2", "phage"), ("S1", "g3", "phage"),
        ("S1", "g5", "plasmid"),
    ])

    prep_dir = tmp_path / "prep"
    prep_dir.mkdir()
    mge.write_mge_protein_listing(entries, str(prep_dir / mge.MGE_PROTEINS_FILE), mge.COORDINATES_SOURCE)
    type_proteins, source = mge.load_mge_protein_annotations(str(prep_dir))
    assert type_proteins == {"plasmid": {"g2", "g3", "g5"}, "phage": {"g2", "g3"}}
    assert source == mge.COORDINATES_SOURCE

    columns, _, annotated = mge.mge_report_columns(str(prep_dir))
    assert annotated
    assert columns == [
        "Percentage instances on plasmid (based on user-provided coordinates annotation)",
        "Percentage instances on phage (based on user-provided coordinates annotation)",
    ]


def test_phage_only_annotation_still_reports_both_types(tmp_path):
    mge.write_mge_protein_listing([("S1", "g1", "phage")], str(tmp_path / mge.MGE_PROTEINS_FILE), mge.COORDINATES_SOURCE)
    type_proteins, _ = mge.load_mge_protein_annotations(str(tmp_path))
    assert type_proteins == {"plasmid": set(), "phage": {"g1"}}
    columns, _, _ = mge.mge_report_columns(str(tmp_path))
    assert len(columns) == 2


def test_report_columns_without_annotation_keep_genomad_layout(tmp_path):
    columns, type_proteins, annotated = mge.mge_report_columns(str(tmp_path))
    assert not annotated and type_proteins == {}
    assert columns == [
        "Percentage instances on plasmid (based on geNomad annotation)",
        "Percentage instances on phage (based on geNomad annotation)",
    ]


def test_legacy_listing_files(tmp_path):
    _write(tmp_path / mge.LEGACY_PHAGE_PROTEINS_FILE, "S1\tg1\nS1\tg2\n")
    type_proteins, source = mge.load_mge_protein_annotations(str(tmp_path))
    assert type_proteins == {"plasmid": set(), "phage": {"g1", "g2"}}
    assert source == mge.GENOMAD_SOURCE


def test_regions_file_round_trip(tmp_path):
    regions = [mge.MGERegion("S1", "ctg1", 5, 9, "phage", "ctg1:5-9"), mge.MGERegion("S1", "ctg2", None, None, "plasmid", "x")]
    path = str(tmp_path / mge.MGE_REGIONS_FILE)
    mge.write_mge_regions_file(regions, path, mge.COORDINATES_SOURCE)
    loaded, source = mge.read_mge_regions_file(path)
    assert loaded == regions and source == mge.COORDINATES_SOURCE


# ---------------------------------------------------------------------------
# Extraction (-emg)
# ---------------------------------------------------------------------------

def _gp_layout(tmp_path, genome):
    gp = tmp_path / "out" / "Genome_Processing"
    for sub in ("Genomes", "Proteomes", "BEDs"):
        (gp / sub).mkdir(parents=True)
    paths = {}
    for key, sub, ext in (("fna", "Genomes", ".fna"), ("faa", "Proteomes", ".faa"), ("bed", "BEDs", ".bed")):
        dst = gp / sub / f"S1{ext}"
        dst.write_text(open(genome[key]).read())
        paths[key] = str(dst)
    return str(tmp_path / "out"), paths


def _bed_ids(path):
    return [line.split("\t")[3] for line in open(path) if line.strip()]


def test_extract_mge_genomes_from_regions(tmp_path, genome):
    out_dir, paths = _gp_layout(tmp_path, genome)
    regions = [
        mge.MGERegion("S1", "ctg1", 51, 100, "plasmid", "ctg1:51-100"),
        mge.MGERegion("S1", "ctg1", 101, 140, "plasmid", "ctg1:101-140"),  # g3 already taken by plasmid_1 -> skipped
        mge.MGERegion("S1", "ctg1", 191, 200, "phage", "ctg1:191-200"),    # no genes -> skipped
        mge.MGERegion("S1", "ctg2", None, None, "plasmid", "ctg2:NA-NA"),
        mge.MGERegion("S1", "ctg1", 141, 200, "phage", "ctg1:141-200"),
    ]
    mge_data = mge.extract_mge_genomes_from_regions(
        regions, {"S1": paths["fna"]}, {"S1": paths["faa"]}, {"S1": paths["bed"]}, out_dir, LOG
    )
    assert sorted(mge_data["mge_info"]) == ["S1_phage_1", "S1_plasmid_1", "S1_plasmid_2"]
    assert mge_data["mge_info"]["S1_plasmid_1"] == ("plasmid", "S1")
    assert _bed_ids(mge_data["mge_beds"]["S1_plasmid_1"]) == ["g2", "g3"]
    assert _bed_ids(mge_data["mge_beds"]["S1_plasmid_2"]) == ["g5"]
    assert _bed_ids(mge_data["mge_beds"]["S1_phage_1"]) == ["g4"]

    # The MGE sequence is the (1-based, inclusive) region of the parent contig
    seq = open(mge_data["mge_wgs"]["S1_plasmid_1"]).read().split("\n")[1]
    assert seq == "C" * 50
    assert open(mge_data["mge_wgs"]["S1_plasmid_2"]).read().split("\n")[1] == "T" * 80

    # MGE genes are removed from the parent, with unfiltered backups kept
    assert _bed_ids(paths["bed"]) == ["g1"]
    assert "g2" not in open(paths["faa"]).read()
    backup_bed = os.path.join(out_dir, "Genome_Processing", "Pre_MGE_Filtering_Backups", "S1.bed")
    assert _bed_ids(backup_bed) == ["g1", "g2", "g3", "g4", "g5"]

    # Rerunning (e.g. after an interruption) reads from the backups and gives the same result
    mge_data2 = mge.extract_mge_genomes_from_regions(
        regions, {"S1": paths["fna"]}, {"S1": paths["faa"]}, {"S1": paths["bed"]}, out_dir, LOG
    )
    assert mge_data2["mge_info"] == mge_data["mge_info"]
    assert _bed_ids(paths["bed"]) == ["g1"]

    # Listing entries of moved proteins point to the MGE genome; others keep the parent
    entries = [("S1", "g2", "plasmid"), ("S1", "g3", "phage"), ("S1", "g5", "plasmid"), ("S1", "g1", "phage")]
    assert mge.remap_mge_protein_entries(entries, mge_data) == [
        ("S1_plasmid_1", "g2", "plasmid"), ("S1_plasmid_1", "g3", "phage"),
        ("S1_plasmid_2", "g5", "plasmid"), ("S1", "g1", "phage"),
    ]


# ---------------------------------------------------------------------------
# Sample metadata
# ---------------------------------------------------------------------------

def test_sample_metadata_round_trip_and_legacy(tmp_path):
    path = str(tmp_path / mge.MGE_METADATA_FILE)
    mge.write_mge_sample_metadata(path, ["A", "A_plasmid_1"], {"A_plasmid_1": ("plasmid", "A")})
    assert mge.load_mge_sample_metadata(path) == {"A": (False, None, None), "A_plasmid_1": (True, "plasmid", "A")}
    assert mge.mge_samples_from_metadata(path) == {"A_plasmid_1"}

    _write(path, "Sample\tIs_MGE\nA\tFalse\nA_phage_2\tTrue\n")
    assert mge.load_mge_sample_metadata(path) == {"A": (False, None, None), "A_phage_2": (True, "phage", "A")}


def test_mge_sample_checker(tmp_path):
    run_dir = tmp_path / "run"
    (run_dir / "Final_Results").mkdir(parents=True)
    legacy_checker = mge.mge_sample_checker(str(run_dir))
    assert legacy_checker("A_phage_1") and not legacy_checker("A_ICE_1")

    mge.write_mge_sample_metadata(
        str(run_dir / "Final_Results" / mge.MGE_METADATA_FILE), ["A", "A_plasmid_1"], {"A_plasmid_1": ("plasmid", "A")}
    )
    checker = mge.mge_sample_checker(str(run_dir))
    assert checker("A_plasmid_1") and not checker("A")
