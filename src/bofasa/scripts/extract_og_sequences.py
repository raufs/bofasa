#!/usr/bin/env python3

### Program: extract_og_sequences
### Authors: Rauf Salamzade, Eitan Yaffe, Aamuktha Kottapalli, Lindsay R. Kalan, David Relman
### Affiliation: University of Wisconsin - Madison, McMaster University, Stanford University

# BSD 3-Clause License
#
# Copyright (c) 2024, Rauf Salamzade
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice, this
#    list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

import argparse
import os
import sys
from typing import Dict, List, Optional, Set, Tuple

from Bio import SeqIO
from Bio.Seq import Seq
from rich_argparse import RawTextRichHelpFormatter

from bofasa import utils
from bofasa.mge import (
    MGE_METADATA_FILE, load_mge_sample_metadata, mge_sample_checker, parse_extracted_mge_id
)

PROTEIN_OG_FILE = 'Protein_Ortholog_Groups.tsv'
DOMAIN_OG_FILE = 'Domain_Ortholog_Groups.tsv'
DOMAIN_COORD_INFO_FILE = "Sample_Domain_and_InterDomain_Information.txt"
DOMAIN_COORDS_DIR = "Domain_and_Interdomain_Coordinates"

# (sample, sequence ID) - the sequence ID is a locus tag for protein ortholog groups
# and a 'sample|protein|annotation|iterator' chunk ID for domain ortholog groups
Member = Tuple[str, str]


def create_parser():
    """Parse arguments"""
    parser = argparse.ArgumentParser(
        description="""
Program: extract_og_sequences
Authors: Rauf Salamzade, Eitan Yaffe, Aamuktha Kottapalli, Lindsay R. Kalan, David Relman
Affiliation: University of Wisconsin - Madison, McMaster University, Stanford University

extract_og_sequences: extract the sequences of a single ortholog group from
bofasa results, by its name, as a FASTA file.

Both kinds of ortholog groups are supported and are recognized by name:
- protein ortholog groups (e.g. OG000123; Final_Results/Protein_Ortholog_Groups.tsv):
  full protein sequences, or with -n the nucleotide coding sequences.
- domain ortholog groups (e.g. OG0000101_0; Final_Results/Domain_Ortholog_Groups.tsv):
  the protein chunks (domains / inter-domain regions) in the group.

Sequences are named '<sample>|<locus tag>' for protein ortholog groups and keep
their bofasa chunk IDs ('<sample>|<locus tag>|<annotation>|<N>') for domain
ortholog groups.
""",
        formatter_class=RawTextRichHelpFormatter,
    )

    parser.add_argument(
        '-i',
        '--results-dir',
        help='Results directory from bofasa run.',
        required=True,
    )
    parser.add_argument(
        '-g',
        '--og',
        help='Name of the ortholog group (protein or domain ortholog group).',
        required=True,
    )
    parser.add_argument(
        '-p',
        '--prep-dir',
        help='Results directory from bofasa prep. By default, determined from the\n'
             'Parameter_Inputs.txt file of the bofasa run results directory.',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-o',
        '--output-file',
        help='Output FASTA file - default is standard output.',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-n',
        '--nucleotide',
        action='store_true',
        help='Extract nucleotide coding sequences instead of protein sequences\n'
             '(protein ortholog groups only).',
        required=False,
        default=False,
    )
    parser.add_argument(
        '-emg',
        '--exclude-mge-genomes',
        action='store_true',
        help='Exclude MGE genomes extracted by bofasa prep -emg (e.g. "<sample>_phage_N").',
        required=False,
        default=False,
    )
    parser.add_argument(
        '-v',
        '--version',
        action='store_true',
        help="Get version and exit.",
        required=False,
        default=False,
    )

    args = parser.parse_args()
    return args


def error_exit(msg: str) -> None:
    sys.stderr.write(f"Error: {msg}\n")
    sys.exit(1)


def resolve_prep_dir(results_dir: str, prep_dir: Optional[str]) -> str:
    """
    Return the bofasa prep directory - either the one provided or the one recorded in
    the Parameter_Inputs.txt file of the bofasa run results directory.
    """
    if prep_dir is not None:
        if not os.path.isdir(prep_dir):
            error_exit(f"bofasa prep directory not found: {prep_dir}")
        return os.path.abspath(prep_dir)

    param_file = os.path.join(results_dir, 'Parameter_Inputs.txt')
    recorded = None
    if os.path.isfile(param_file):
        with open(param_file) as opf:
            for line in opf:
                ls = line.rstrip('\n').split('\t')
                if len(ls) >= 2 and ls[0] == 'bofasa_prep directory':
                    recorded = ls[1]
                    break
    if recorded is None:
        error_exit(f"could not determine the bofasa prep directory from {param_file} - please provide it with -p.")

    # The recorded path may be relative to the directory bofasa run was launched from,
    # which is unknown - try the current directory and the parent of the run directory.
    candidates = [recorded] if os.path.isabs(recorded) else [
        recorded, os.path.join(os.path.dirname(os.path.normpath(results_dir)), recorded)
    ]
    for cand in candidates:
        if os.path.isdir(os.path.join(cand, 'Genome_Processing')):
            return os.path.abspath(cand)
    error_exit(f"could not locate the bofasa prep directory recorded for the run ({recorded}) - please provide it with -p.")


def find_og_members(og_file: str, og: str) -> Optional[List[Member]]:
    """Return the (sample, sequence ID) members of og in an ortholog group table, or None if absent."""
    if not os.path.isfile(og_file):
        return None
    with open(og_file) as oof:
        samples = oof.readline().rstrip('\n').split('\t')[1:]
        for line in oof:
            if not line.startswith(og + '\t'):
                continue
            ls = line.rstrip('\n').split('\t')
            members = []
            for sample, cell in zip(samples, ls[1:]):
                members.extend((sample, x.strip()) for x in cell.split(',') if x.strip())
            return members
    return None


def read_fasta_subset(fasta_file: str, wanted: Set[str]) -> Dict[str, str]:
    """Sequences (by ID) of the records of fasta_file whose ID is in wanted."""
    seqs = {}
    if not os.path.isfile(fasta_file):
        return seqs
    with open(fasta_file) as handle:
        for rec in SeqIO.parse(handle, 'fasta'):
            if rec.id in wanted:
                seqs[rec.id] = str(rec.seq)
                if len(seqs) == len(wanted):
                    break
    return seqs


def protein_sequences(prep_dir: str, members: List[Member]) -> Dict[Member, str]:
    proteome_dir = os.path.join(prep_dir, 'Genome_Processing', 'Proteomes')
    by_sample: Dict[str, Set[str]] = {}
    for sample, lt in members:
        by_sample.setdefault(sample, set()).add(lt)
    seqs: Dict[Member, str] = {}
    for sample, lts in by_sample.items():
        found = read_fasta_subset(os.path.join(proteome_dir, f'{sample}.faa'), lts)
        seqs.update(((sample, lt), s) for lt, s in found.items())
    return seqs


def domain_chunk_sequences(prep_dir: str, members: List[Member]) -> Dict[Member, str]:
    fasta_dir = os.path.join(prep_dir, 'Domain_and_Interdomain_FASTAs')
    by_sample: Dict[str, Set[str]] = {}
    for _, chunk_id in members:
        # Chunk IDs start with the name of the sample whose .ccds.faa file holds them
        by_sample.setdefault(chunk_id.split('|')[0], set()).add(chunk_id)
    seqs: Dict[Member, str] = {}
    chunk_to_member = {m[1]: m for m in members}
    for sample, chunk_ids in by_sample.items():
        found = read_fasta_subset(os.path.join(fasta_dir, f'{sample}.ccds.faa'), chunk_ids)
        seqs.update((chunk_to_member[c], s) for c, s in found.items())
    return seqs


def nucleotide_sequences(prep_dir: str, members: List[Member]) -> Dict[Member, str]:
    """
    Coding sequences from the BED coordinates (1-based, inclusive) of each locus tag in
    its genome. MGE genomes extracted with -emg keep the coordinates of their parent
    genome, so their coding sequences are taken from the parent genome sequence.
    """
    gp_dir = os.path.join(prep_dir, 'Genome_Processing')
    metadata = load_mge_sample_metadata(os.path.join(prep_dir, MGE_METADATA_FILE))

    def genome_sample(sample: str) -> str:
        info = metadata.get(sample)
        if info and info[0] and info[2]:
            return info[2]
        parsed = parse_extracted_mge_id(sample) if not info else None
        if parsed and os.path.isfile(os.path.join(gp_dir, 'Genomes', f'{parsed[0]}.fna')):
            return parsed[0]
        return sample

    by_sample: Dict[str, Set[str]] = {}
    for sample, lt in members:
        by_sample.setdefault(sample, set()).add(lt)

    seqs: Dict[Member, str] = {}
    contig_cache: Dict[str, Dict[str, str]] = {}
    for sample, lts in by_sample.items():
        bed_file = os.path.join(gp_dir, 'BEDs', f'{sample}.bed')
        if not os.path.isfile(bed_file):
            continue
        coords = {}
        with open(bed_file) as obf:
            for line in obf:
                ls = line.rstrip('\n').split('\t')
                if len(ls) >= 4 and ls[3] in lts:
                    strand = ls[5] if len(ls) > 5 else '+'
                    coords[ls[3]] = (ls[0], int(ls[1]), int(ls[2]), strand)
        gsample = genome_sample(sample)
        if gsample not in contig_cache:
            genome_file = os.path.join(gp_dir, 'Genomes', f'{gsample}.fna')
            contig_cache[gsample] = {}
            if os.path.isfile(genome_file):
                with open(genome_file) as ogf:
                    contig_cache[gsample] = {rec.id: str(rec.seq) for rec in SeqIO.parse(ogf, 'fasta')}
        contigs = contig_cache[gsample]
        for lt, (contig, start, end, strand) in coords.items():
            if contig not in contigs:
                continue
            nt = contigs[contig][start - 1:end]
            if strand == '-':
                nt = str(Seq(nt).reverse_complement())
            seqs[(sample, lt)] = nt
    return seqs


def extract_og_sequences():
    """
    Void function which runs primary workflow for program.
    """
    version = utils.get_version()

    if len(sys.argv) > 1 and ('-v' in set(sys.argv) or '--version' in set(sys.argv)):
        sys.stdout.write(version + '\n')
        sys.exit(0)

    myargs = create_parser()

    results_dir = os.path.abspath(myargs.results_dir)
    final_dir = os.path.join(results_dir, 'Final_Results')
    if not os.path.isdir(final_dir):
        error_exit(f"Final_Results directory not found in bofasa run results directory: {results_dir}")
    og = myargs.og.strip()

    og_type = 'protein'
    members = find_og_members(os.path.join(final_dir, PROTEIN_OG_FILE), og)
    if members is None:
        og_type = 'domain'
        members = find_og_members(os.path.join(final_dir, DOMAIN_OG_FILE), og)
    if members is None:
        error_exit(f"ortholog group {og} not found in {PROTEIN_OG_FILE} or {DOMAIN_OG_FILE} of {final_dir}")
    if og_type == 'domain' and myargs.nucleotide:
        error_exit("-n/--nucleotide is only supported for protein ortholog groups.")

    if myargs.exclude_mge_genomes:
        is_mge_sample = mge_sample_checker(results_dir)
        before = len(members)
        if og_type == 'protein':
            members = [m for m in members if not is_mge_sample(m[0])]
        else:
            members = [m for m in members if not is_mge_sample(m[1].split('|')[0])]
        if before != len(members):
            sys.stderr.write(f"Excluded {before - len(members)} member(s) from MGE genomes\n")
    if not members:
        error_exit(f"ortholog group {og} has no members to extract.")

    prep_dir = resolve_prep_dir(results_dir, myargs.prep_dir)
    if og_type == 'protein':
        seqs = nucleotide_sequences(prep_dir, members) if myargs.nucleotide else protein_sequences(prep_dir, members)
    else:
        seqs = domain_chunk_sequences(prep_dir, members)

    missing = [m for m in members if m not in seqs]
    if len(missing) == len(members):
        error_exit(f"none of the {len(members)} sequence(s) of {og} were found in the bofasa prep directory: {prep_dir}")

    out_handle = open(myargs.output_file, 'w') if myargs.output_file else sys.stdout
    try:
        for m in members:
            if m not in seqs:
                continue
            name = f"{m[0]}|{m[1]}" if og_type == 'protein' else m[1]
            out_handle.write(f">{name}\n{seqs[m]}\n")
    finally:
        if out_handle is not sys.stdout:
            out_handle.close()

    kind = 'nucleotide coding' if myargs.nucleotide else ('protein' if og_type == 'protein' else 'domain chunk')
    msg = f"Extracted {len(seqs)} {kind} sequence(s) of {og_type} ortholog group {og}"
    if missing:
        msg += f"; {len(missing)} sequence(s) not found: " + ', '.join(f"{s}|{x}" for s, x in missing[:5])
        msg += ' ...' if len(missing) > 5 else ''
    sys.stderr.write(msg + '\n')


if __name__ == '__main__':
    extract_og_sequences()
