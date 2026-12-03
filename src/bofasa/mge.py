"""
Mobile genetic element (MGE) handling for bofasa.

MGE regions can come from two sources in 'bofasa prep':

- geNomad (-rg/--run-genomad)
- a user-provided coordinates file (-mc/--mge-coordinates)

Either way, each region is labelled as one of two MGE types, 'plasmid' or 'phage'
(MGE_TYPES). Other conjugative elements, such as ICEs, are labelled as plasmids,
as geNomad also does. Keeping the types fixed gives every run the same report
columns and extracted MGE names.

Both sources are converted into a common list of MGERegion objects, which drives
the listing of MGE proteins (Sample_MGE_Proteins.txt) and, with -emg, the
extraction of MGEs as separate genomes named '<parent>_<plasmid|phage>_<N>'.

This module only depends on the standard library and Biopython so that the
helper scripts can import it cheaply.
"""

import os
import re
import shutil
import traceback
from collections import defaultdict
from dataclasses import dataclass
from typing import Any, Dict, Iterable, List, Optional, Set, Tuple

from Bio import SeqIO

# The MGE types (labels) supported, in the order of their columns in reports
MGE_TYPES: Tuple[str, ...] = ("plasmid", "phage")

GENOMAD_SOURCE: str = "geNomad"
COORDINATES_SOURCE: str = "user-provided coordinates"

# Files written to the bofasa prep directory
MGE_PROTEINS_FILE: str = "Sample_MGE_Proteins.txt"
MGE_REGIONS_FILE: str = "Sample_MGE_Regions.txt"
MGE_METADATA_FILE: str = "Sample_MGE_Metadata.txt"
# Written by bofasa v1.3.0 and earlier (geNomad only) - still read for older prep directories
LEGACY_PLASMID_PROTEINS_FILE: str = "Sample_Plasmid_Proteins.txt"
LEGACY_PHAGE_PROTEINS_FILE: str = "Sample_Phage_Proteins.txt"

# Names of MGE genomes extracted with -emg: '<parent>_<plasmid|phage>_<N>'
_MGE_TYPES_REGEX = "|".join(MGE_TYPES)
MGE_NAME_PATTERN = re.compile(r"^(.+)_(" + _MGE_TYPES_REGEX + r")_(\d+)$")
_MGE_NAME_PATTERN_ICASE = re.compile(MGE_NAME_PATTERN.pattern, re.IGNORECASE)

# Values accepted for start/end in the coordinates file to denote the entire contig
WHOLE_CONTIG_VALUES = {"NA", "na", "."}

GENOME_FILE_EXTENSIONS = ("gbk", "gb", "genbank", "gbff", "fasta", "fa", "fna")


@dataclass
class MGERegion:
    """A region of a genome annotated as a mobile genetic element."""
    sample: str
    contig: str
    start: Optional[int]  # 1-based, inclusive; None means the entire contig
    end: Optional[int]
    mge_type: str
    name: str = ""  # identifier from the source (e.g. geNomad sequence name)

    @property
    def whole_contig(self) -> bool:
        return self.start is None

    def overlaps(self, gene_start: int, gene_end: int) -> bool:
        if self.whole_contig:
            return True
        return gene_start <= self.end and gene_end >= self.start

    def describe(self) -> str:
        if self.whole_contig:
            return f"{self.contig} (entire contig)"
        return f"{self.contig}:{self.start}-{self.end}"


# ---------------------------------------------------------------------------
# Labels and sample names
# ---------------------------------------------------------------------------

def normalize_mge_label(label: str) -> Tuple[Optional[str], Optional[str]]:
    """
    Return (MGE type, None) for a valid label ('plasmid' or 'phage', case-insensitive),
    else (None, error message).
    """
    mge_type = label.strip().lower()
    if mge_type in MGE_TYPES:
        return mge_type, None
    return None, (
        f"invalid MGE label '{label}' - must be one of: {', '.join(MGE_TYPES)} "
        "(label ICEs and other conjugative elements as plasmid)"
    )


def find_mge_like_sample_names(sample_names: Iterable[str]) -> List[str]:
    """
    Return the sample names that look like extracted MGE genomes, i.e. end in
    '_<plasmid|phage>_<N>' (case-insensitive). Such names would be confused with the
    MGE genomes bofasa creates with -emg.
    """
    return sorted(s for s in set(sample_names) if _MGE_NAME_PATTERN_ICASE.match(s))


def extracted_mge_ids(sample_ids: Iterable[str]) -> Set[str]:
    """
    Return the IDs among sample_ids that are MGE genomes extracted by prep, i.e. named
    '<parent>_<plasmid|phage>_<N>' where <parent> is itself one of the sample_ids.
    """
    sample_ids = set(sample_ids)
    parent_ids = set(s for s in sample_ids if not MGE_NAME_PATTERN.match(s))
    mge_ids = set()
    for s in sample_ids:
        match = MGE_NAME_PATTERN.match(s)
        if match and match.group(1) in parent_ids:
            mge_ids.add(s)
    return mge_ids


def parse_extracted_mge_id(sample_id: str) -> Optional[Tuple[str, str]]:
    """Return (parent, MGE type) for an extracted MGE ID '<parent>_<plasmid|phage>_<N>', else None."""
    match = MGE_NAME_PATTERN.match(sample_id)
    if not match:
        return None
    return match.group(1), match.group(2)


def build_sample_aliases(input_genomes: Iterable[str], annotation_dirs: Iterable[str]) -> Dict[str, str]:
    """
    Map the different ways a genome can be referred to in the MGE coordinates file
    (sample name, file/directory name, or path as given) to its bofasa sample name.
    """
    aliases: Dict[str, str] = {}
    for genome_file in input_genomes or []:
        if genome_file.split(".")[-1].lower() not in GENOME_FILE_EXTENSIONS:
            continue
        sample = os.path.splitext(os.path.basename(genome_file))[0]
        for alias in (sample, os.path.basename(genome_file), genome_file, os.path.abspath(genome_file)):
            aliases[alias] = sample
    for annotation_dir in annotation_dirs or []:
        sample = os.path.basename(annotation_dir.rstrip("/"))
        for alias in (sample, annotation_dir, annotation_dir.rstrip("/"), os.path.abspath(annotation_dir)):
            aliases[alias] = sample
    return aliases


# ---------------------------------------------------------------------------
# User-provided coordinates
# ---------------------------------------------------------------------------

def parse_mge_coordinates_file(
    coords_file: str, sample_aliases: Dict[str, str]
) -> Tuple[List[MGERegion], List[str]]:
    """
    Parse a user-provided MGE coordinates file.

    The file is tab-delimited with five columns: genome, contig/record, start, end
    and label ('plasmid' or 'phage', case-insensitive). The genome can be given as the sample name, the genome file name
    (FASTA/GenBank), the Prokka/Bakta directory name, or the path as given to prep.
    Coordinates are 1-based and inclusive; use NA for both start and end to mark an
    entire contig. Empty lines and lines starting with '#' are ignored, as is a
    header line (a first line whose start/end fields are not coordinates).

    Returns:
        (regions, errors): errors is a list of messages for invalid lines.
    """
    regions: List[MGERegion] = []
    errors: List[str] = []
    data_lines_seen = 0
    with open(coords_file) as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.rstrip("\n").rstrip("\r")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) != 5:
                fields = line.split()
            fields = [f.strip() for f in fields]
            data_lines_seen += 1
            if len(fields) != 5:
                errors.append(
                    f"line {line_number}: expected 5 tab-delimited columns "
                    f"(genome, contig, start, end, label) but found {len(fields)}"
                )
                continue
            genome, contig, start_str, end_str, label = fields

            def _is_coord(value: str) -> bool:
                return value.isdigit() or value in WHOLE_CONTIG_VALUES

            if data_lines_seen == 1 and not (_is_coord(start_str) and _is_coord(end_str)):
                continue  # header line

            line_errors = []
            sample = sample_aliases.get(genome)
            if sample is None:
                line_errors.append(f"genome '{genome}' does not match any input genome or annotation directory")
            mge_type, label_error = normalize_mge_label(label)
            if label_error:
                line_errors.append(label_error)

            start: Optional[int] = None
            end: Optional[int] = None
            if start_str in WHOLE_CONTIG_VALUES and end_str in WHOLE_CONTIG_VALUES:
                pass
            elif start_str.isdigit() and end_str.isdigit():
                start, end = int(start_str), int(end_str)
                if start < 1:
                    line_errors.append("start must be at least 1 (coordinates are 1-based)")
                if end < start:
                    line_errors.append(f"end ({end}) is smaller than start ({start})")
            else:
                line_errors.append(
                    f"start/end ('{start_str}', '{end_str}') must both be positive integers, "
                    "or both NA to mark the entire contig"
                )

            if line_errors:
                errors.extend(f"line {line_number}: {e}" for e in line_errors)
                continue
            regions.append(MGERegion(sample, contig, start, end, mge_type, f"{contig}:{start_str}-{end_str}"))

    if not regions and not errors:
        errors.append("no MGE regions found in the file")
    return regions, errors


def read_contig_lengths(genome_fasta: str) -> Dict[str, int]:
    lengths: Dict[str, int] = {}
    with open(genome_fasta) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            lengths[record.id] = len(record.seq)
    return lengths


def read_bed_contigs(bed_file: str) -> Set[str]:
    contigs: Set[str] = set()
    with open(bed_file) as handle:
        for line in handle:
            if line.strip():
                contigs.add(line.split("\t")[0])
    return contigs


def validate_mge_regions(
    regions: List[MGERegion],
    sample_wgs: Dict[str, str],
    sample_beds: Dict[str, str],
    require_no_overlaps: bool = False,
) -> List[str]:
    """
    Check MGE regions against the processed genomes: the sample must have been
    processed, the contig must exist and the coordinates must lie within it.
    With require_no_overlaps (used with -emg), regions of the same genome must not overlap.
    """
    errors: List[str] = []
    contig_cache: Dict[str, Tuple[Optional[Dict[str, int]], Set[str]]] = {}
    for region in regions:
        if region.sample not in sample_beds:
            errors.append(f"{region.sample}: genome was not successfully processed (region {region.describe()})")
            continue
        if region.sample not in contig_cache:
            lengths = None
            wgs = sample_wgs.get(region.sample)
            if wgs and os.path.isfile(wgs):
                lengths = read_contig_lengths(wgs)
            bed_contigs = read_bed_contigs(sample_beds[region.sample])
            contig_cache[region.sample] = (lengths, bed_contigs)
        lengths, bed_contigs = contig_cache[region.sample]
        known_contigs = set(lengths) if lengths is not None else bed_contigs
        if region.contig not in known_contigs:
            errors.append(f"{region.sample}: contig '{region.contig}' not found in the genome")
            continue
        if lengths is not None and not region.whole_contig and region.end > lengths[region.contig]:
            errors.append(
                f"{region.sample}: region {region.describe()} extends beyond the end of contig "
                f"'{region.contig}' (length {lengths[region.contig]})"
            )

    if require_no_overlaps:
        by_contig: Dict[Tuple[str, str], List[MGERegion]] = defaultdict(list)
        for region in regions:
            by_contig[(region.sample, region.contig)].append(region)
        for (sample, contig), contig_regions in by_contig.items():
            for i in range(len(contig_regions)):
                for j in range(i + 1, len(contig_regions)):
                    a, b = contig_regions[i], contig_regions[j]
                    if a.whole_contig or b.whole_contig or (a.start <= b.end and b.start <= a.end):
                        errors.append(
                            f"{sample}: MGE regions {a.describe()} ({a.mge_type}) and {b.describe()} "
                            f"({b.mge_type}) overlap - regions must not overlap when extracting MGE genomes (-emg)"
                        )
    return errors


# ---------------------------------------------------------------------------
# geNomad results
# ---------------------------------------------------------------------------

def load_genomad_mge_regions(genomad_results: str, sample: str) -> List[MGERegion]:
    """
    Convert the geNomad results of one sample into MGE regions (plasmids first,
    then viruses, each in the order geNomad reports them).
    """
    plasmid_summary_tsv = None
    virus_summary_tsv = None
    for subdir, _, files in os.walk(genomad_results):
        for file in files:
            filepath = os.path.join(subdir, file)
            if filepath.endswith("_plasmid_summary.tsv"):
                plasmid_summary_tsv = filepath
            elif filepath.endswith("_virus_summary.tsv"):
                virus_summary_tsv = filepath
    if not virus_summary_tsv or not os.path.isfile(virus_summary_tsv):
        raise FileNotFoundError(f"geNomad virus summary file not found for {sample}")
    if not plasmid_summary_tsv or not os.path.isfile(plasmid_summary_tsv):
        raise FileNotFoundError(f"geNomad plasmid summary file not found for {sample}")

    regions: List[MGERegion] = []
    with open(plasmid_summary_tsv) as handle:
        for i, line in enumerate(handle):
            if i == 0 or not line.strip():
                continue
            seq_name = line.rstrip("\n").split("\t")[0]
            regions.append(MGERegion(sample, seq_name, None, None, "plasmid", seq_name))

    with open(virus_summary_tsv) as handle:
        for i, line in enumerate(handle):
            if i == 0 or not line.strip():
                continue
            ls = line.rstrip("\n").split("\t")
            seq_name = ls[0]
            if ls[3] == "NA":
                regions.append(MGERegion(sample, seq_name, None, None, "phage", seq_name))
            else:
                contig = "|".join(seq_name.split("|")[:-1])
                start, end = (int(x) for x in ls[3].split("-"))
                regions.append(MGERegion(sample, contig, start, end, "phage", seq_name))
    return regions


# ---------------------------------------------------------------------------
# Region / protein listing files
# ---------------------------------------------------------------------------

def write_mge_regions_file(regions: List[MGERegion], regions_file: str, source: str) -> None:
    with open(regions_file, "w") as handle:
        handle.write(f"# source: {source}\n")
        handle.write("Sample\tContig\tStart\tEnd\tMGE_Type\tName\n")
        for r in regions:
            start = "NA" if r.whole_contig else str(r.start)
            end = "NA" if r.whole_contig else str(r.end)
            handle.write(f"{r.sample}\t{r.contig}\t{start}\t{end}\t{r.mge_type}\t{r.name}\n")


def read_mge_regions_file(regions_file: str) -> Tuple[List[MGERegion], Optional[str]]:
    regions: List[MGERegion] = []
    source = None
    with open(regions_file) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("# source:"):
                source = line.split(":", 1)[1].strip()
                continue
            if not line.strip() or line.startswith("#") or line.startswith("Sample\t"):
                continue
            sample, contig, start, end, mge_type, name = line.split("\t")
            regions.append(MGERegion(
                sample, contig, None if start == "NA" else int(start),
                None if end == "NA" else int(end), mge_type, name
            ))
    return regions, source


def read_bed_genes(bed_file: str) -> List[Tuple[str, int, int, str, str, str]]:
    """Return (scaffold, start, end, gene_id, score, strand) for each gene in a BED file."""
    genes = []
    with open(bed_file) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            ls = line.split("\t")
            score = ls[4] if len(ls) > 4 else "1"
            strand = ls[5] if len(ls) > 5 else "+"
            genes.append((ls[0], int(ls[1]), int(ls[2]), ls[3], score, strand))
    return genes


def assign_proteins_to_mge_regions(
    regions: List[MGERegion], sample_beds: Dict[str, str]
) -> List[Tuple[str, str, str]]:
    """
    Return (sample, protein, mge_type) for every protein overlapping an MGE region
    (each protein is listed at most once per MGE type).
    """
    regions_by_sample: Dict[str, Dict[str, List[MGERegion]]] = defaultdict(lambda: defaultdict(list))
    for region in regions:
        regions_by_sample[region.sample][region.contig].append(region)

    entries: List[Tuple[str, str, str]] = []
    for sample in regions_by_sample:
        bed_file = sample_beds.get(sample)
        if not bed_file or not os.path.isfile(bed_file):
            continue
        for scaffold, start, end, gene_id, _, _ in read_bed_genes(bed_file):
            seen_types = set()
            for region in regions_by_sample[sample].get(scaffold, []):
                if region.mge_type not in seen_types and region.overlaps(start, end):
                    seen_types.add(region.mge_type)
                    entries.append((sample, gene_id, region.mge_type))
    return entries


def write_mge_protein_listing(
    entries: List[Tuple[str, str, str]], listing_file: str, source: str
) -> None:
    """Write Sample_MGE_Proteins.txt (columns: sample, protein, MGE type)."""
    with open(listing_file, "w") as handle:
        handle.write(f"# source: {source}\n")
        for sample, protein, mge_type in entries:
            handle.write(f"{sample}\t{protein}\t{mge_type}\n")


def load_mge_protein_annotations(prep_dir: str) -> Tuple[Dict[str, Set[str]], Optional[str]]:
    """
    Load the MGE protein annotations of a bofasa prep directory.

    Returns:
        (type_to_proteins, source): type_to_proteins maps each of MGE_TYPES to its
        proteins (empty when no MGE annotation was performed); source is 'geNomad',
        'user-provided coordinates' or None when no MGE annotation was performed.
    """
    listing_file = os.path.join(prep_dir, MGE_PROTEINS_FILE)
    type_to_proteins: Dict[str, Set[str]] = {t: set() for t in MGE_TYPES}
    if os.path.isfile(listing_file):
        entries, source = read_mge_protein_listing(listing_file)
        for _, protein, mge_type in entries:
            if mge_type in type_to_proteins:
                type_to_proteins[mge_type].add(protein)
        return type_to_proteins, source or GENOMAD_SOURCE

    legacy_files = {
        "plasmid": os.path.join(prep_dir, LEGACY_PLASMID_PROTEINS_FILE),
        "phage": os.path.join(prep_dir, LEGACY_PHAGE_PROTEINS_FILE),
    }
    if any(os.path.isfile(f) for f in legacy_files.values()):
        for mge_type, legacy_file in legacy_files.items():
            if os.path.isfile(legacy_file):
                with open(legacy_file) as handle:
                    for line in handle:
                        ls = line.strip().split("\t")
                        if len(ls) >= 2:
                            type_to_proteins[mge_type].add(ls[1])
        return type_to_proteins, GENOMAD_SOURCE

    return {}, None


def mge_report_columns(prep_dir: str) -> Tuple[List[str], Dict[str, Set[str]], bool]:
    """
    Return (column_names, type_to_proteins, annotated) for the per-MGE-type
    percentage columns (one per MGE_TYPES, in that order) of the ortholog group
    context table and report. Without any MGE annotation the geNomad column names
    are used (filled with NA).
    """
    type_to_proteins, source = load_mge_protein_annotations(prep_dir)
    annotated = source is not None
    if not annotated:
        source = GENOMAD_SOURCE
    columns = [f"Percentage instances on {t} (based on {source} annotation)" for t in MGE_TYPES]
    return columns, type_to_proteins, annotated


# ---------------------------------------------------------------------------
# Sample metadata
# ---------------------------------------------------------------------------

def write_mge_sample_metadata(
    metadata_file: str, samples: Iterable[str], mge_info: Dict[str, Tuple[str, str]]
) -> None:
    """Write Sample_MGE_Metadata.txt; mge_info maps MGE sample -> (MGE type, parent sample)."""
    with open(metadata_file, "w") as handle:
        handle.write("Sample\tIs_MGE\tMGE_Type\tParent_Sample\n")
        for sample in samples:
            if sample in mge_info:
                mge_type, parent = mge_info[sample]
                handle.write(f"{sample}\tTrue\t{mge_type}\t{parent}\n")
            else:
                handle.write(f"{sample}\tFalse\tNA\tNA\n")


def load_mge_sample_metadata(metadata_file: str) -> Dict[str, Tuple[bool, Optional[str], Optional[str]]]:
    """
    Read Sample_MGE_Metadata.txt into sample -> (is_mge, MGE type, parent sample).
    Files from older versions only have the first two columns; the MGE type and
    parent are then recovered from '<parent>_<plasmid|phage>_<N>' names.
    """
    metadata: Dict[str, Tuple[bool, Optional[str], Optional[str]]] = {}
    if not os.path.isfile(metadata_file):
        return metadata
    with open(metadata_file) as handle:
        for i, line in enumerate(handle):
            if i == 0:
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2 or not parts[0]:
                continue
            sample, is_mge = parts[0], parts[1] == "True"
            mge_type = parent = None
            if is_mge:
                if len(parts) >= 4 and parts[2] != "NA":
                    mge_type, parent = parts[2], parts[3]
                else:
                    parsed = parse_extracted_mge_id(sample)
                    if parsed:
                        parent, mge_type = parsed
            metadata[sample] = (is_mge, mge_type, parent)
    return metadata


def mge_samples_from_metadata(metadata_file: str) -> Set[str]:
    return set(s for s, (is_mge, _, _) in load_mge_sample_metadata(metadata_file).items() if is_mge)


def legacy_is_mge_sample_name(sample_name: str) -> bool:
    """Name-based fallback used when no MGE metadata is available."""
    return parse_extracted_mge_id(sample_name) is not None


def mge_sample_checker(run_dir: str):
    """
    Return a function telling whether a sample (column) of a bofasa run is an extracted
    MGE genome. Uses Final_Results/Sample_MGE_Metadata.txt (copied there by bofasa run),
    falling back to '<sample>_<plasmid|phage>_<N>' names for results of older versions.
    """
    metadata_file = os.path.join(run_dir, "Final_Results", MGE_METADATA_FILE)
    if os.path.isfile(metadata_file):
        mge_samples = mge_samples_from_metadata(metadata_file)
        return lambda sample_name: sample_name.strip() in mge_samples
    return lambda sample_name: legacy_is_mge_sample_name(sample_name.strip())


# ---------------------------------------------------------------------------
# Extraction of MGEs as separate genomes (-emg)
# ---------------------------------------------------------------------------

def extract_mge_genomes_from_regions(
    regions: List[MGERegion],
    sample_wgs: Dict[str, str],
    sample_proteomes: Dict[str, str],
    sample_beds: Dict[str, str],
    output_dir: str,
    log_object: Any,
) -> Dict[str, Dict[str, Any]]:
    """
    Extract MGE regions as separate genomes named '<parent>_<plasmid|phage>_<N>', reusing the
    gene calls of the parent genome, and remove the MGE genes from the parent genome
    files to avoid double-counting.

    Parent proteome/BED files are backed up to Genome_Processing/Pre_MGE_Filtering_Backups/
    before being filtered in place; reruns read from the backups so that an interrupted
    run does not lose MGE genes.

    Returns:
        Dictionary with keys 'mge_wgs', 'mge_proteomes', 'mge_beds' (MGE sample -> path)
        and 'mge_info' (MGE sample -> (MGE type, parent sample)).
    """
    mge_data: Dict[str, Dict[str, Any]] = {
        "mge_wgs": {}, "mge_proteomes": {}, "mge_beds": {}, "mge_info": {}
    }
    gp_dir = os.path.join(output_dir, "Genome_Processing/")
    wgs_dir = os.path.join(gp_dir, "Genomes/")
    faa_dir = os.path.join(gp_dir, "Proteomes/")
    bed_dir = os.path.join(gp_dir, "BEDs/")
    pre_filter_dir = os.path.join(gp_dir, "Pre_MGE_Filtering_Backups/")
    os.makedirs(pre_filter_dir, exist_ok=True)

    log_object.info("Extracting MGE sequences with annotations from parent genomes...")

    regions_by_sample: Dict[str, List[MGERegion]] = defaultdict(list)
    for region in regions:
        regions_by_sample[region.sample].append(region)

    type_totals: Dict[str, int] = defaultdict(int)
    sample_mge_genes: Dict[str, Set[str]] = {}

    for sample in regions_by_sample:
        if sample not in sample_proteomes or sample not in sample_beds:
            log_object.warning(f"Parent genome annotations not found for {sample} - skipping its MGEs")
            continue
        genome_file = sample_wgs.get(sample)
        if not genome_file or not os.path.isfile(genome_file):
            log_object.warning(f"Genome sequence not available for {sample} - skipping extraction of its MGEs")
            continue

        parent_proteome = sample_proteomes[sample]
        parent_bed = sample_beds[sample]
        backup_proteome = os.path.join(pre_filter_dir, os.path.basename(parent_proteome))
        backup_bed = os.path.join(pre_filter_dir, os.path.basename(parent_bed))
        if os.path.isfile(backup_proteome) and os.path.isfile(backup_bed):
            log_object.info(f"Using unfiltered backup parent proteome/BED files for {sample}")
            parent_proteome, parent_bed = backup_proteome, backup_bed
        if not os.path.isfile(parent_proteome) or not os.path.isfile(parent_bed):
            log_object.warning(f"Parent genome annotations not found for {sample}")
            continue

        try:
            with open(parent_proteome) as handle:
                parent_proteins = {rec.id: rec for rec in SeqIO.parse(handle, "fasta")}
            parent_genes = read_bed_genes(parent_bed)
            with open(genome_file) as handle:
                contig_seqs = {rec.id: str(rec.seq) for rec in SeqIO.parse(handle, "fasta")}
        except Exception as e:
            log_object.warning(f"Could not load parent genome files for {sample}: {e}")
            continue

        sample_mge_genes[sample] = set()
        type_counts: Dict[str, int] = defaultdict(int)
        for region in regions_by_sample[sample]:
            try:
                if region.contig not in contig_seqs:
                    log_object.warning(f"Contig {region.contig} of MGE region {region.describe()} not found in genome of {sample}")
                    continue
                region_genes = []
                for gene in parent_genes:
                    scaffold, g_start, g_end, gene_id = gene[0], gene[1], gene[2], gene[3]
                    if scaffold != region.contig or not region.overlaps(g_start, g_end):
                        continue
                    if gene_id in sample_mge_genes[sample]:
                        log_object.warning(
                            f"Gene {gene_id} of {sample} overlaps more than one MGE region - "
                            f"keeping it only in the first one"
                        )
                        continue
                    region_genes.append(gene)

                if not region_genes:
                    log_object.warning(
                        f"No genes found for {region.mge_type} region {region.describe()} of {sample} "
                        f"(source ID: {region.name}) - skipping it"
                    )
                    continue

                type_counts[region.mge_type] += 1
                mge_id = f"{sample}_{region.mge_type}_{type_counts[region.mge_type]}"
                seq = contig_seqs[region.contig]
                if not region.whole_contig:
                    seq = seq[region.start - 1:region.end]

                output_fna = os.path.join(wgs_dir, f"{mge_id}.fna")
                output_faa = os.path.join(faa_dir, f"{mge_id}.faa")
                output_bed = os.path.join(bed_dir, f"{mge_id}.bed")
                with open(output_fna, "w") as out_handle:
                    out_handle.write(f">{mge_id} {region.name}\n{seq}\n")
                with open(output_faa, "w") as faa_handle:
                    for gene in region_genes:
                        if gene[3] in parent_proteins:
                            prot = parent_proteins[gene[3]]
                            faa_handle.write(f">{prot.id} {prot.description}\n{str(prot.seq)}\n")
                with open(output_bed, "w") as bed_handle:
                    for scaffold, g_start, g_end, gene_id, score, strand in region_genes:
                        bed_handle.write(f"{scaffold}\t{g_start}\t{g_end}\t{gene_id}\t{score}\t{strand}\n")
                sample_mge_genes[sample].update(gene[3] for gene in region_genes)

                mge_data["mge_wgs"][mge_id] = output_fna
                mge_data["mge_proteomes"][mge_id] = output_faa
                mge_data["mge_beds"][mge_id] = output_bed
                mge_data["mge_info"][mge_id] = (region.mge_type, sample)
                type_totals[region.mge_type] += 1
            except Exception as e:
                log_object.warning(f"Could not extract MGE region {region.describe()} from {sample}: {e}")
                log_object.warning(traceback.format_exc())

        for mge_type, count in type_counts.items():
            log_object.info(f"Extracted {count} {mge_type}(s) from {sample}")

    summary = ", ".join(f"{n} {t}(s)" for t, n in type_totals.items()) or "no MGEs"
    log_object.info(f"Extraction complete: {summary} extracted with annotations from parent genomes")

    # Filter MGE genes from parent genome files
    log_object.info("Filtering MGE genes from parent genome files to avoid double-counting...")
    total_filtered_genes = 0
    for sample, mge_gene_set in sample_mge_genes.items():
        if not mge_gene_set:
            continue
        try:
            parent_proteome = sample_proteomes[sample]
            parent_bed = sample_beds[sample]
            backup_proteome = os.path.join(pre_filter_dir, os.path.basename(parent_proteome))
            backup_bed = os.path.join(pre_filter_dir, os.path.basename(parent_bed))
            if not (os.path.isfile(backup_proteome) and os.path.isfile(backup_bed)):
                for src, dst in [(parent_proteome, backup_proteome), (parent_bed, backup_bed)]:
                    shutil.copyfile(src, dst + ".tmp")
                    os.replace(dst + ".tmp", dst)

            with open(backup_proteome) as handle:
                kept_proteins = [rec for rec in SeqIO.parse(handle, "fasta") if rec.id not in mge_gene_set]
            with open(parent_proteome + ".tmp", "w") as out_handle:
                SeqIO.write(kept_proteins, out_handle, "fasta")
            os.replace(parent_proteome + ".tmp", parent_proteome)

            with open(backup_bed) as bed_handle, open(parent_bed + ".tmp", "w") as out_handle:
                for line in bed_handle:
                    line = line.strip()
                    if line and line.split("\t")[3] not in mge_gene_set:
                        out_handle.write(line + "\n")
            os.replace(parent_bed + ".tmp", parent_bed)

            total_filtered_genes += len(mge_gene_set)
            log_object.info(f"Filtered {len(mge_gene_set)} MGE gene(s) from {sample}")
        except Exception as e:
            log_object.warning(f"Could not filter MGE genes from {sample}: {e}")
            log_object.warning(traceback.format_exc())

    if total_filtered_genes > 0:
        log_object.info(f"Total MGE genes filtered from parent genomes: {total_filtered_genes}")
    return mge_data


def remap_mge_protein_entries(
    entries: List[Tuple[str, str, str]], mge_data: Dict[str, Dict[str, Any]]
) -> List[Tuple[str, str, str]]:
    """
    After extraction, point listing entries of proteins that were moved into an
    extracted MGE genome to that MGE sample; proteins left in their parent genome
    (e.g. no genome sequence was available) keep their parent sample.
    """
    protein_to_mge: Dict[Tuple[str, str], str] = {}
    for mge_id, (_, parent) in mge_data["mge_info"].items():
        bed = mge_data["mge_beds"].get(mge_id)
        if not bed or not os.path.isfile(bed):
            continue
        for gene in read_bed_genes(bed):
            protein_to_mge[(parent, gene[3])] = mge_id
    return [(protein_to_mge.get((sample, protein), sample), protein, mge_type)
            for sample, protein, mge_type in entries]


def read_mge_protein_listing(listing_file: str) -> Tuple[List[Tuple[str, str, str]], Optional[str]]:
    """Read Sample_MGE_Proteins.txt into (entries, source)."""
    entries: List[Tuple[str, str, str]] = []
    source = None
    with open(listing_file) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith("# source:"):
                source = line.split(":", 1)[1].strip()
                continue
            if not line.strip() or line.startswith("#"):
                continue
            ls = line.split("\t")
            if len(ls) >= 3:
                entries.append((ls[0], ls[1], ls[2]))
    return entries, source
