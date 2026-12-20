"""Tests for the extract_og_sequences.py helper script."""
import importlib.util
import os
import subprocess
import sys

import pytest

# Load the script by path - bofasa/scripts/__init__.py imports every script module.
_SCRIPT = os.path.join(os.path.dirname(os.path.abspath(__file__)), os.pardir,
                       "src", "bofasa", "scripts", "extract_og_sequences.py")
_spec = importlib.util.spec_from_file_location("extract_og_sequences", _SCRIPT)
x = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(x)

# ctg1: gene a1 on + (1-based 1-9: ATG AAA TAA), gene a2 on - (13-21), MGE gene m1 on + (25-33)
CTG1 = "ATGAAATAA" + "CCC" + "TTACTTCAT" + "GGG" + "ATGGGCTAA"


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


@pytest.fixture
def bofasa_dirs(tmp_path):
    prep, run = str(tmp_path / "Prep"), str(tmp_path / "Run")
    gp = os.path.join(prep, "Genome_Processing")
    write(os.path.join(gp, "Genomes", "S1.fna"), f">ctg1\n{CTG1}\n")
    write(os.path.join(gp, "Genomes", "S1_plasmid_1.fna"), f">S1_plasmid_1 ctg1:25-33\n{CTG1[24:33]}\n")
    write(os.path.join(gp, "BEDs", "S1.bed"), "ctg1\t1\t9\ta1\t1\t+\nctg1\t13\t21\ta2\t1\t-\n")
    # MGE genes keep the coordinates of the parent contig
    write(os.path.join(gp, "BEDs", "S1_plasmid_1.bed"), "ctg1\t25\t33\tm1\t1\t+\n")
    write(os.path.join(gp, "Proteomes", "S1.faa"), ">a1\nMK\n>a2\nMK\n")
    write(os.path.join(gp, "Proteomes", "S1_plasmid_1.faa"), ">m1\nMG\n")
    write(os.path.join(prep, "Sample_MGE_Metadata.txt"),
          "Sample\tIs_MGE\tMGE_Type\tParent_Sample\nS1\tFalse\tNA\tNA\nS1_plasmid_1\tTrue\tplasmid\tS1\n")
    write(os.path.join(prep, "Domain_and_Interdomain_FASTAs", "S1.ccds.faa"),
          ">S1|a1|Dom|1\nMK\n>S1|a2|full_protein|1\nMK\n")
    write(os.path.join(run, "Final_Results", "Protein_Ortholog_Groups.tsv"),
          "OG/Sample\tS1\tS1_plasmid_1\nOG000001\ta1, a2\tm1\nOG000010\ta2\t\n")
    write(os.path.join(run, "Final_Results", "Domain_Ortholog_Groups.tsv"),
          "OG/Sample\tS1\nOG0000000_0\tS1|a1|Dom|1, S1|a2|full_protein|1\n")
    write(os.path.join(run, "Final_Results", "Sample_MGE_Metadata.txt"),
          "Sample\tIs_MGE\tMGE_Type\tParent_Sample\nS1\tFalse\tNA\tNA\nS1_plasmid_1\tTrue\tplasmid\tS1\n")
    write(os.path.join(run, "Parameter_Inputs.txt"), "Parameter\tValue\nbofasa_prep directory\tPrep/\n")
    return run, prep


def test_find_og_members_exact_name(bofasa_dirs):
    run, _ = bofasa_dirs
    og_file = os.path.join(run, "Final_Results", "Protein_Ortholog_Groups.tsv")
    assert x.find_og_members(og_file, "OG000001") == [("S1", "a1"), ("S1", "a2"), ("S1_plasmid_1", "m1")]
    assert x.find_og_members(og_file, "OG00000") is None


def test_nucleotide_sequences_strand_and_mge_parent(bofasa_dirs):
    _, prep = bofasa_dirs
    members = [("S1", "a1"), ("S1", "a2"), ("S1_plasmid_1", "m1")]
    seqs = x.nucleotide_sequences(prep, members)
    assert seqs[("S1", "a1")] == "ATGAAATAA"
    assert seqs[("S1", "a2")] == "ATGAAGTAA"   # reverse complement of TTACTTCAT
    assert seqs[("S1_plasmid_1", "m1")] == "ATGGGCTAA"  # taken from the parent genome


def _run(args, cwd):
    env = dict(os.environ, PYTHONPATH=os.path.join(os.path.dirname(_SCRIPT), os.pardir, os.pardir))
    return subprocess.run([sys.executable, "-W", "ignore", _SCRIPT] + args, cwd=cwd,
                          capture_output=True, text=True, env=env)


def test_cli_protein_domain_and_mge_exclusion(bofasa_dirs, tmp_path):
    run, _ = bofasa_dirs
    res = _run(["-i", run, "-g", "OG000001"], str(tmp_path))
    assert res.returncode == 0, res.stderr
    assert res.stdout == ">S1|a1\nMK\n>S1|a2\nMK\n>S1_plasmid_1|m1\nMG\n"

    res = _run(["-i", run, "-g", "OG000001", "-emg"], str(tmp_path))
    assert res.stdout == ">S1|a1\nMK\n>S1|a2\nMK\n"

    res = _run(["-i", run, "-g", "OG0000000_0"], str(tmp_path))
    assert res.stdout == ">S1|a1|Dom|1\nMK\n>S1|a2|full_protein|1\nMK\n"

    res = _run(["-i", run, "-g", "OG0000000_0", "-n"], str(tmp_path))
    assert res.returncode == 1 and "only supported for protein ortholog groups" in res.stderr

    res = _run(["-i", run, "-g", "OG123456"], str(tmp_path))
    assert res.returncode == 1 and "not found" in res.stderr
