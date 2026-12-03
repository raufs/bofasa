"""Tests for the query_og_pfam_domains.py helper script."""
import importlib.util
import os

import pytest

# Load the script by path - bofasa/scripts/__init__.py imports every script module.
_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir,
                       "src", "bofasa", "scripts", "query_og_pfam_domains.py")
_spec = importlib.util.spec_from_file_location("query_og_pfam_domains", _SCRIPT)
q = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(q)


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


@pytest.fixture
def bofasa_dirs(tmp_path):
    prep = tmp_path / "Prep"
    run = tmp_path / "Run"
    write(str(prep / q.DOMAIN_COORD_INFO_FILE),
          "Sample\tProtein\tAnnotation\tAnnotation_Iterator\tStart\tEnd\n"
          # listed out of order on purpose - architectures follow start coordinates
          "S1\tP1\tKinase\t1\t120\t200\n"
          "S1\tP1\tSH2\t1\t1\t80\n"
          "S1\tP1\tinter-domain_region\t1\t81\t119\n"
          "S2\tP2\tSH2\t1\t1\t80\n"
          "S2\tP2\tKinase\t1\t100\t180\n"
          "S2\tP3\tfull_protein\t1\t1\t300\n"
          "S3\tP4\tRpt\t1\t1\t30\n"
          "S3\tP4\tRpt\t2\t31\t60\n"
          "S3\tP4\tKinase\t1\t61\t140\n"
          "S3\tP5\tKinase\t1\t1\t90\n")
    write(str(run / "Final_Results" / "Protein_Ortholog_Groups.tsv"),
          "OG/Sample\tS1\tS2\tS3\n"
          "OG1\tP1\tP2, P3\tP4\n"
          "OG2\t\t\tP5\n")
    write(str(run / "Parameter_Inputs.txt"), "Parameter\tValue\nbofasa_prep directory\tPrep/\n")
    return str(run), str(prep)


def test_format_architecture_collapses_repeats():
    assert q.format_architecture([]) == q.NO_DOMAINS_LABEL
    assert q.format_architecture(["A", "A", "B", "A"]) == "A(x2) - B - A"


def test_load_protein_domains_orders_by_start(bofasa_dirs):
    _, prep = bofasa_dirs
    doms = q.load_protein_domains(prep)
    assert doms[("S1", "P1")] == ["SH2", "Kinase"]
    assert doms[("S2", "P3")] == []
    assert doms[("S3", "P4")] == ["Rpt", "Rpt", "Kinase"]


def test_resolve_prep_dir_from_parameter_inputs(bofasa_dirs):
    run, prep = bofasa_dirs
    assert q.resolve_prep_dir(run, None) == os.path.abspath(prep)


def test_summarize_og(bofasa_dirs):
    run, prep = bofasa_dirs
    doms = q.load_protein_domains(prep)
    ogs = dict(q.load_protein_ortholog_groups(run, exclude_mge_genomes=False))

    s = q.summarize_og("OG1", ogs["OG1"], "SH2", doms, max_architectures=0)
    assert s["Total_Members"] == 4
    assert s["Members_with_Domain"] == 2
    assert s["Percent_Members_with_Domain"] == 50.0
    assert (s["Total_Samples"], s["Samples_with_Domain"]) == (3, 2)
    assert s["Distinct_Architectures"] == 3
    assert s["Most_Common_Architecture"] == "SH2 - Kinase"
    assert s["Architectures"].startswith("SH2 - Kinase (n=2, 50.0%)")

    capped = q.summarize_og("OG1", ogs["OG1"], "SH2", doms, max_architectures=1)
    assert capped["Architectures"].endswith("... (+2 more)")

    assert q.summarize_og("OG2", ogs["OG2"], "SH2", doms, max_architectures=0) is None


def test_resolve_query_domains_names_and_accessions(tmp_path):
    hmm = tmp_path / "Pfam-A.hmm"
    hmm.write_text("HMMER3/f\nNAME  Kinase\nACC   PF00069.30\n//\n")
    resolved = q.resolve_query_domains(["kinase", "PF00069", "SH2"], {"Kinase", "SH2"}, str(hmm))
    # duplicates (by resolved name) are dropped
    assert resolved == [("kinase", "Kinase"), ("SH2", "SH2")]
