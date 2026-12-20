"""Tests for the core genome alignment (-cg) with MGE genomes extracted by prep -emg."""
import logging
import os
import stat

from bofasa import alignment
from bofasa.mge import MGE_METADATA_FILE


def _exe(bin_dir, name, body):
    exe = bin_dir / name
    exe.write_text("#!/bin/sh\n" + body)
    exe.chmod(exe.stat().st_mode | stat.S_IEXEC)


def _setup(tmp_path, monkeypatch, with_mge_metadata=True):
    # stand-ins: "famsa -t N in out" and "trimal -in X -out Y ..." just copy their input
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _exe(bin_dir, "famsa", 'cp "$3" "$4"\n')
    _exe(bin_dir, "trimal", 'cp "$2" "$4"\n')
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ['PATH']}")

    prep = tmp_path / "prep"
    fasta_dir = prep / "Domain_and_Interdomain_FASTAs"
    fasta_dir.mkdir(parents=True)
    seqs = {
        "G1": {"G1|a1|D1|1": "MKVLA", "G1|a2|D2|1": "MKKKK", "G1|a3|D2|1": "MKKKR", "G1|a4|D3|1": "MPPPP"},
        "G2": {"G2|b1|D1|1": "MKVLG", "G2|b2|D2|1": "MKKKA", "G2|b4|D3|1": "MPPPA"},
        "G3": {"G3|c1|D1|1": "MKVIA", "G3|c2|D2|1": "MKKKG"},
        "G1_plasmid_1": {"G1_plasmid_1|p1|D1|1": "MKVLT", "G1_plasmid_1|p2|D3|1": "MPPPT"},
    }
    # proteins written in reverse order to check that aligner input is sorted
    for sample, recs in seqs.items():
        with open(fasta_dir / f"{sample}.ccds.faa", "w") as out:
            for k in sorted(recs, reverse=True):
                out.write(f">{k}\n{recs[k]}\n")
    if with_mge_metadata:
        (prep / MGE_METADATA_FILE).write_text(
            "sample\tis_mge\tmge_type\tparent_sample\n"
            "G1\tFalse\tNA\tNA\nG2\tFalse\tNA\tNA\nG3\tFalse\tNA\tNA\n"
            "G1_plasmid_1\tTrue\tplasmid\tG1\n")
        # prep -emg points the MGE protein listing to the extracted MGE genome's proteins
        (prep / "Sample_MGE_Proteins.txt").write_text(
            "# source: geNomad\nG1_plasmid_1\tp1\tplasmid\nG1_plasmid_1\tp2\tplasmid\n")

    dogs = tmp_path / "Domain_Ortholog_Groups.tsv"
    dogs.write_text(
        "DOG\tG1\tG2\tG3\tG1_plasmid_1\n"
        # single-copy in all 3 genomes, plus a copy on the plasmid
        "DOG_D1\tG1|a1|D1|1\tG2|b1|D1|1\tG3|c1|D1|1\tG1_plasmid_1|p1|D1|1\n"
        # two copies in G1 -> 2/3 genomes single-copy
        "DOG_D2\tG1|a2|D2|1, G1|a3|D2|1\tG2|b2|D2|1\tG3|c2|D2|1\t\n"
        # 2/3 genomes + plasmid
        "DOG_D3\tG1|a4|D3|1\tG2|b4|D3|1\t\tG1_plasmid_1|p2|D3|1\n")
    return prep, dogs


def _run(tmp_path, prep, dogs, near_scc_prop=1.0):
    out = tmp_path / "out"
    seqs, algn, trim = out / "seqs", out / "algn", out / "trim"
    merged = out / "Core_Genome_Alignment.faa"
    out.mkdir()
    alignment.create_near_scc_resolved_domain_protein_alignments(
        str(prep), str(dogs), str(seqs) + "/", str(algn) + "/", str(trim) + "/", str(merged),
        logging.getLogger("test"), threads=1, near_scc_prop=near_scc_prop)
    records = {}
    name = None
    for line in merged.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
            records[name] = ""
        else:
            records[name] += line
    return seqs, records


def test_mge_samples_ignored_for_scc_and_alignment(tmp_path, monkeypatch):
    prep, dogs = _setup(tmp_path, monkeypatch)
    seqs, records = _run(tmp_path, prep, dogs)
    # DOG_D1 is single-copy in all genomes; the plasmid copy neither excludes it nor is aligned
    assert sorted(os.listdir(seqs)) == ["DOG_D1.faa"]
    headers = [l for l in (seqs / "DOG_D1.faa").read_text().splitlines() if l.startswith(">")]
    assert headers == [">G1|a1|D1|1", ">G2|b1|D1|1", ">G3|c1|D1|1"]  # sorted
    assert list(records) == ["G1", "G2", "G3"]  # no row for the plasmid
    assert records == {"G1": "MKVLA", "G2": "MKVLG", "G3": "MKVIA"}


def test_near_scc_proportion_counts_genomes_only(tmp_path, monkeypatch):
    prep, dogs = _setup(tmp_path, monkeypatch)
    seqs, records = _run(tmp_path, prep, dogs, near_scc_prop=0.6)
    # 2/3 genomes single-copy is enough at 0.6 (with the plasmid column it would be 2/4)
    assert sorted(os.listdir(seqs)) == ["DOG_D1.faa", "DOG_D2.faa", "DOG_D3.faa"]
    assert list(records) == ["G1", "G2", "G3"]
    assert records["G1"] == "MKVLA" + "-----" + "MPPPP"
    assert records["G3"] == "MKVIA" + "MKKKG" + "-----"


def test_without_extracted_mges_mge_proteins_still_exclude(tmp_path, monkeypatch):
    # without -emg, a DOG with a plasmid/phage protein inside a genome is not used
    prep, dogs = _setup(tmp_path, monkeypatch, with_mge_metadata=False)
    dogs.write_text(
        "DOG\tG1\tG2\tG3\n"
        "DOG_D1\tG1|a1|D1|1\tG2|b1|D1|1\tG3|c1|D1|1\n"
        "DOG_D2\tG1|a2|D2|1\tG2|b2|D2|1\tG3|c2|D2|1\n")
    (prep / "Sample_MGE_Proteins.txt").write_text("# source: geNomad\nG1\ta2\tplasmid\n")
    seqs, records = _run(tmp_path, prep, dogs)
    assert sorted(os.listdir(seqs)) == ["DOG_D1.faa"]
    assert list(records) == ["G1", "G2", "G3"]
