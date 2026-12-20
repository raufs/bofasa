"""bofasa prep outputs must not depend on the order of contigs/features in the input files."""
import os
import random

from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO

from bofasa import processing


def _contigs(rng, lengths=(9000, 6000, 6000, 3000)):
    # two contigs of equal length to exercise the tie-break by id
    return [(f"ctg{i}", "".join(rng.choice("ACGT") for _ in range(n))) for i, n in enumerate(lengths)]


def _genes(rng, contigs):
    genes = []
    n = 0
    for cid, seq in contigs:
        for pos in range(100, len(seq) - 400, 700):
            n += 1
            genes.append((cid, pos + 1, pos + 300, rng.choice("+-"), f"LT_{n:05d}",
                          "M" + "".join(rng.choice("ACDEFGHIKLMNPQRSTVWY") for _ in range(99))))
    return genes


def _write_genbank(path, contigs, genes, rng, shuffle):
    records = []
    for cid, seq in contigs:
        rec = SeqRecord(Seq(seq), id=cid, name=cid, description="", annotations={"molecule_type": "DNA"})
        feats = [g for g in genes if g[0] == cid]
        if shuffle:
            rng.shuffle(feats)
        for _, start, end, strand, lt, prot in feats:
            rec.features.append(SeqFeature(FeatureLocation(start - 1, end, 1 if strand == "+" else -1),
                                           type="CDS", qualifiers={"locus_tag": [lt], "translation": [prot]}))
        records.append(rec)
    if shuffle:
        rng.shuffle(records)
    SeqIO.write(records, str(path), "genbank")


def _write_prokka(d, contigs, genes, rng, shuffle):
    d.mkdir()
    contigs, genes = list(contigs), list(genes)
    if shuffle:
        rng.shuffle(contigs)
        rng.shuffle(genes)
    name = d.name
    with open(d / f"{name}.fna", "w") as out:
        for cid, seq in contigs:
            out.write(f">{cid}\n{seq}\n")
    with open(d / f"{name}.faa", "w") as out:
        for g in genes:
            out.write(f">{g[4]} hypothetical protein\n{g[5]}\n")
    with open(d / f"{name}.gff", "w") as out:
        out.write("##gff-version 3\n")
        for cid, start, end, strand, lt, _ in genes:
            out.write(f"{cid}\tProdigal:002006\tCDS\t{start}\t{end}\t.\t{strand}\t0\tID={lt};locus_tag={lt}\n")


def _prep_dir(path):
    for sub in ("BEDs", "Proteomes", "Genomes"):
        os.makedirs(path / sub)
    return path


def _read(*paths):
    return [open(p).read() for p in paths]


def test_genbank_outputs_independent_of_record_and_feature_order(tmp_path):
    rng = random.Random(1)
    contigs = _contigs(rng)
    genes = _genes(rng, contigs)
    for rename in ("ABC", None):
        outputs = []
        for tag, shuffle in (("orig", False), ("shuf", True)):
            gbk = tmp_path / f"{tag}_{rename}.gbk"
            _write_genbank(gbk, contigs, genes, random.Random(7), shuffle)
            out = tmp_path / f"out_{tag}_{rename}"
            out.mkdir()
            processing.process_genbank_file(str(gbk), str(out), "S", locus_tag=rename)
            outputs.append(_read(out / "S.bed", out / "S.faa", out / "S.fna", out / "S.name_map.txt"))
        assert outputs[0] == outputs[1]
    bed = outputs[0][0].splitlines()
    # contigs longest first, equal lengths by id; genes in coordinate order
    assert [l.split("\t")[0] for l in bed][0] == "ctg0"
    order = list(dict.fromkeys(l.split("\t")[0] for l in bed))
    assert order == ["ctg0", "ctg1", "ctg2", "ctg3"]
    starts = [int(l.split("\t")[1]) for l in bed if l.startswith("ctg0\t")]
    assert starts == sorted(starts)


def test_prokka_outputs_independent_of_record_order(tmp_path):
    rng = random.Random(2)
    contigs = _contigs(rng)
    genes = _genes(rng, contigs)
    for rename in ("ABC", None):
        outputs = []
        for tag, shuffle in (("orig", False), ("shuf", True)):
            d = tmp_path / f"{tag}_{rename}" / "Sample"
            d.parent.mkdir()
            _write_prokka(d, contigs, genes, random.Random(3), shuffle)
            out = _prep_dir(tmp_path / f"out_{tag}_{rename}")
            processing.process_prokka_directory(str(d), str(out), "S", locus_tag=rename)
            outputs.append(_read(out / "BEDs/S.bed", out / "Proteomes/S.faa", out / "Genomes/S.fna"))
        assert outputs[0] == outputs[1]
    # renamed locus tags follow the canonical order
    first = outputs[0][0].splitlines()[0].split("\t")
    assert first[0] == "ctg0" and first[3] == "LT_00001"


def test_gene_calling_independent_of_contig_order(tmp_path):
    rng = random.Random(4)
    contigs = _contigs(rng, lengths=(60000, 40000, 40000))
    outputs = []
    for tag, order in (("orig", contigs), ("shuf", contigs[::-1])):
        fasta = tmp_path / f"{tag}.fna"
        fasta.write_text("".join(f">{cid}\n{seq}\n" for cid, seq in order))
        out = _prep_dir(tmp_path / f"out_{tag}")
        sample, ok, err = processing._process_single_genome(
            ("S", str(fasta), str(out), "ABC", "pyrodigal", False, None, 20))
        assert ok, err
        outputs.append(_read(out / "BEDs/S.bed", out / "Proteomes/S.faa", out / "Genomes/S.fna"))
    assert outputs[0] == outputs[1]
    assert outputs[0][2].startswith(">ctg0\n")
