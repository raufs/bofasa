#!/usr/bin/env python3

### Program: query_og_pfam_domains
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
import gzip
import os
import re
import statistics
import sys
from collections import Counter, defaultdict
from typing import Dict, Iterable, List, Optional, Set, Tuple

from rich_argparse import RawTextRichHelpFormatter

from bofasa import utils
from bofasa.mge import mge_sample_checker

# Annotations in the bofasa prep domain coordinate files that are not Pfam domains
NON_DOMAIN_ANNOTATIONS = {"inter-domain_region", "full_protein"}
NO_DOMAINS_LABEL = "[no Pfam domains]"
NOT_FOUND_LABEL = "[not in domain coordinates]"
ARCH_SEP = " - "
PFAM_ACC_PATTERN = re.compile(r"^PF\d{5}(\.\d+)?$", re.IGNORECASE)

DOMAIN_COORD_INFO_FILE = "Sample_Domain_and_InterDomain_Information.txt"
DOMAIN_COORDS_DIR = "Domain_and_Interdomain_Coordinates"

# (sample, protein) -> ordered list of Pfam domain names
ProteinKey = Tuple[str, str]


def create_parser():
    """Parse arguments"""
    parser = argparse.ArgumentParser(
        description="""
Program: query_og_pfam_domains
Authors: Rauf Salamzade, Eitan Yaffe, Aamuktha Kottapalli, Lindsay R. Kalan, David Relman
Affiliation: University of Wisconsin - Madison, McMaster University, Stanford University

query_og_pfam_domains: find the protein ortholog groups from a bofasa run
in which at least one member carries a Pfam domain of interest. For each
such ortholog group, reports the percentage of members (and samples) with
the domain, and an overview of the domain architectures of its members.

Domain architectures are the ordered Pfam domains of a protein as delineated
by bofasa prep (inter-domain regions are omitted and consecutive repeats of
a domain are collapsed, e.g. "GA(x20)"). Domains can be given by name (e.g.
"Bac_DnaA"; matched case-insensitively) or accession (e.g. "PF00308"; needs
the Pfam-A HMM file to translate accessions to names).

Note: bofasa prep keeps a set of mostly non-overlapping Pfam domains per protein
(higher scoring hits win). A domain hit that largely overlaps a higher scoring
domain is therefore not recorded and not counted here. If bofasa prep was run
with -sds (--skip-domain-splitting), no Pfam domains are available.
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
        '-p',
        '--prep-dir',
        help='Results directory from bofasa prep. By default, determined from the\n'
             'Parameter_Inputs.txt file of the bofasa run results directory.',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-d',
        '--domains',
        nargs='+',
        help='Pfam domain name(s) and/or accession(s) of interest.',
        required=False,
        default=[],
    )
    parser.add_argument(
        '-df',
        '--domains-file',
        help='File listing Pfam domain names/accessions of interest, one per line\n'
             '(lines starting with "#" are ignored).',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-o',
        '--output-file',
        help='Output file for the ortholog group report - default is standard output.',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-po',
        '--protein-output-file',
        help='Optional output file listing each member protein of the reported ortholog\n'
             'groups with its domain architecture and copies of the domain(s) of interest.',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-mp',
        '--min-percent',
        type=float,
        help='Only report ortholog groups where at least this percentage (0-100) of\n'
             'members carry the domain [default: 0, i.e. any member].',
        required=False,
        default=0.0,
    )
    parser.add_argument(
        '-ma',
        '--max-architectures',
        type=int,
        help='Maximum number of architectures to list per ortholog group (most common\n'
             'first) [default: 0, i.e. all].',
        required=False,
        default=0,
    )
    parser.add_argument(
        '-ph',
        '--pfam-hmm',
        help='Pfam-A HMM file used to translate Pfam accessions to names. By default,\n'
             'the Pfam database set up by bofasa setup (via BOFASA_DB_PATH) is used.\n'
             'Only needed when accessions are provided.',
        required=False,
        default=None,
    )
    parser.add_argument(
        '-emg',
        '--exclude-mge-genomes',
        action='store_true',
        help='Exclude MGE genomes extracted by bofasa prep -emg (e.g. "<sample>_phage_N")\n'
             'when counting members and samples.',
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
        if os.path.isfile(os.path.join(cand, DOMAIN_COORD_INFO_FILE)) or os.path.isdir(os.path.join(cand, DOMAIN_COORDS_DIR)):
            return os.path.abspath(cand)
    error_exit(f"could not locate the bofasa prep directory recorded for the run ({recorded}) - please provide it with -p.")


def iter_domain_coord_lines(prep_dir: str) -> Iterable[List[str]]:
    """Yield the fields of each (non-header) line of the bofasa prep domain coordinate files."""
    info_file = os.path.join(prep_dir, DOMAIN_COORD_INFO_FILE)
    coords_dir = os.path.join(prep_dir, DOMAIN_COORDS_DIR)
    if os.path.isfile(info_file):
        files = [info_file]
    elif os.path.isdir(coords_dir):
        files = [os.path.join(coords_dir, f) for f in sorted(os.listdir(coords_dir)) if f.endswith('.domain_coords.txt')]
    else:
        files = []
    if not files:
        error_exit(f"no domain coordinate information found in bofasa prep directory: {prep_dir}")
    for f in files:
        with open(f) as of:
            for i, line in enumerate(of):
                if i == 0 and line.startswith('Sample\t'):
                    continue
                ls = line.rstrip('\n').split('\t')
                if len(ls) >= 6:
                    yield ls


def load_protein_domains(prep_dir: str) -> Dict[ProteinKey, List[str]]:
    """
    Load the ordered (by start coordinate) Pfam domains of each protein from bofasa prep.
    Proteins without Pfam domains map to an empty list.
    """
    chunks: Dict[ProteinKey, List[Tuple[int, str]]] = defaultdict(list)
    for sample, protein, annotation, _, start, _ in (ls[:6] for ls in iter_domain_coord_lines(prep_dir)):
        key = (sample, protein)
        if annotation in NON_DOMAIN_ANNOTATIONS:
            chunks.setdefault(key, [])
            continue
        chunks[key].append((int(start), annotation))
    return {key: [name for _, name in sorted(doms)] for key, doms in chunks.items()}


def format_architecture(domains: List[str]) -> str:
    """Ordered domains -> architecture string, collapsing consecutive repeats."""
    if not domains:
        return NO_DOMAINS_LABEL
    parts = []
    prev, count = None, 0
    for dom in domains + [None]:
        if dom == prev:
            count += 1
            continue
        if prev is not None:
            parts.append(prev if count == 1 else f"{prev}(x{count})")
        prev, count = dom, 1
    return ARCH_SEP.join(parts)


def pfam_hmm_path_from_db() -> Optional[str]:
    """Pfam HMM file of the bofasa database (BOFASA_DB_PATH), if set up."""
    db_dir = os.getenv("BOFASA_DB_PATH", "").strip()
    db_locations = os.path.join(db_dir, 'database_location_paths.txt')
    if not db_dir or not os.path.isfile(db_locations):
        return None
    with open(db_locations) as odb:
        for line in odb:
            ls = line.strip().split('\t')
            if len(ls) >= 3 and ls[0] == 'pfam':
                return ls[2]
    return None


def load_pfam_accession_names(pfam_hmm: str) -> Dict[str, str]:
    """Map Pfam accessions (without version, upper case) to names using an HMM file's headers."""
    acc_to_name = {}
    opener = gzip.open if pfam_hmm.endswith('.gz') else open
    name = None
    with opener(pfam_hmm, 'rt') as ohf:
        for line in ohf:
            if line.startswith('NAME '):
                name = line.split(None, 1)[1].strip()
            elif line.startswith('ACC ') and name is not None:
                acc = line.split(None, 1)[1].strip().split('.')[0].upper()
                acc_to_name[acc] = name
            elif line.startswith('//'):
                name = None
    return acc_to_name


def resolve_query_domains(
    queries: List[str], known_domains: Set[str], pfam_hmm: Optional[str]
) -> List[Tuple[str, str]]:
    """
    Resolve each query (Pfam name or accession) to the domain name used in the bofasa
    results. Returns a list of (query, domain name) pairs, in query order.
    """
    lower_to_name = {d.lower(): d for d in known_domains}
    acc_to_name = None
    resolved = []
    seen = set()
    for query in queries:
        name = None
        if PFAM_ACC_PATTERN.match(query):
            if acc_to_name is None:
                pfam_hmm = pfam_hmm or pfam_hmm_path_from_db()
                if not pfam_hmm or not os.path.isfile(pfam_hmm):
                    error_exit("Pfam accessions were provided but the Pfam-A HMM file could not be found - "
                               "provide it with -ph or use Pfam domain names instead.")
                sys.stderr.write(f"Reading Pfam accessions from: {pfam_hmm}\n")
                acc_to_name = load_pfam_accession_names(pfam_hmm)
            name = acc_to_name.get(query.split('.')[0].upper())
            if name is None:
                sys.stderr.write(f"Warning: Pfam accession {query} not found in {pfam_hmm} - skipping it.\n")
                continue
        else:
            name = lower_to_name.get(query.lower(), query)
        if name.lower() not in lower_to_name:
            sys.stderr.write(f"Warning: Pfam domain {query} was not found in any protein of the bofasa prep results.\n")
        else:
            name = lower_to_name[name.lower()]
        if name in seen:
            continue
        seen.add(name)
        resolved.append((query, name))
    return resolved


def load_protein_ortholog_groups(
    results_dir: str, exclude_mge_genomes: bool
) -> List[Tuple[str, List[ProteinKey]]]:
    """Read Final_Results/Protein_Ortholog_Groups.tsv into [(og, [(sample, protein), ...]), ...]."""
    og_file = os.path.join(results_dir, 'Final_Results', 'Protein_Ortholog_Groups.tsv')
    if not os.path.isfile(og_file):
        error_exit(f"protein ortholog group file not found: {og_file}")
    is_mge_sample = mge_sample_checker(results_dir)
    ogs = []
    with open(og_file) as oof:
        samples = oof.readline().rstrip('\n').split('\t')[1:]
        keep = [not (exclude_mge_genomes and is_mge_sample(s)) for s in samples]
        if exclude_mge_genomes and not all(keep):
            sys.stderr.write(f"Excluding {keep.count(False)} MGE sample(s) from analysis\n")
        for line in oof:
            ls = line.rstrip('\n').split('\t')
            members = []
            for sample, cell, use in zip(samples, ls[1:], keep):
                if not use:
                    continue
                members.extend((sample, p.strip()) for p in cell.split(',') if p.strip())
            if members:
                ogs.append((ls[0], members))
    return ogs


def summarize_og(
    og: str,
    members: List[ProteinKey],
    domain: str,
    protein_domains: Dict[ProteinKey, List[str]],
    max_architectures: int,
) -> Optional[dict]:
    """Summarize one ortholog group for one domain of interest (None if no member has it)."""
    copies = [protein_domains.get(m, []).count(domain) for m in members]
    with_domain = [c for c in copies if c > 0]
    if not with_domain:
        return None

    samples = set(s for s, _ in members)
    samples_with_domain = set(m[0] for m, c in zip(members, copies) if c > 0)
    arch_counts = Counter(
        format_architecture(protein_domains[m]) if m in protein_domains else NOT_FOUND_LABEL
        for m in members
    )
    ranked = sorted(arch_counts.items(), key=lambda x: (-x[1], x[0]))
    n = len(members)
    listed = ranked if max_architectures <= 0 else ranked[:max_architectures]
    arch_overview = '; '.join(f"{a} (n={c}, {100.0 * c / n:.1f}%)" for a, c in listed)
    if len(listed) < len(ranked):
        arch_overview += f"; ... (+{len(ranked) - len(listed)} more)"

    return {
        'Ortholog_Group': og,
        'Total_Members': n,
        'Members_with_Domain': len(with_domain),
        'Percent_Members_with_Domain': 100.0 * len(with_domain) / n,
        'Total_Samples': len(samples),
        'Samples_with_Domain': len(samples_with_domain),
        'Median_Domain_Copies': statistics.median(with_domain),
        'Distinct_Architectures': len(ranked),
        'Most_Common_Architecture': ranked[0][0],
        'Most_Common_Architecture_Percent': 100.0 * ranked[0][1] / n,
        'Architectures': arch_overview,
    }


REPORT_COLUMNS = [
    'Query', 'Pfam_Domain', 'Ortholog_Group', 'Total_Members', 'Members_with_Domain',
    'Percent_Members_with_Domain', 'Total_Samples', 'Samples_with_Domain', 'Median_Domain_Copies',
    'Distinct_Architectures', 'Most_Common_Architecture', 'Most_Common_Architecture_Percent',
    'Architectures',
]


def format_value(v) -> str:
    if isinstance(v, float):
        return f"{v:.2f}".rstrip('0').rstrip('.') if not v.is_integer() else str(int(v))
    return str(v)


def query_og_pfam_domains():
    """
    Void function which runs primary workflow for program.
    """
    version = utils.get_version()

    if len(sys.argv) > 1 and ('-v' in set(sys.argv) or '--version' in set(sys.argv)):
        sys.stdout.write(version + '\n')
        sys.exit(0)

    myargs = create_parser()

    results_dir = os.path.abspath(myargs.results_dir)
    if not os.path.isdir(results_dir):
        error_exit(f"bofasa run results directory not found: {results_dir}")
    if not 0.0 <= myargs.min_percent <= 100.0:
        error_exit("-mp/--min-percent must be between 0 and 100.")

    queries = [q.strip() for q in myargs.domains if q.strip()]
    if myargs.domains_file:
        if not os.path.isfile(myargs.domains_file):
            error_exit(f"domains file not found: {myargs.domains_file}")
        with open(myargs.domains_file) as odf:
            for line in odf:
                line = line.strip()
                if line and not line.startswith('#'):
                    queries.append(line.split()[0])
    if not queries:
        error_exit("no Pfam domains of interest provided - use -d and/or -df.")

    prep_dir = resolve_prep_dir(results_dir, myargs.prep_dir)
    sys.stderr.write(f"Reading domain architectures from bofasa prep directory: {prep_dir}\n")
    protein_domains = load_protein_domains(prep_dir)
    known_domains = set(d for doms in protein_domains.values() for d in doms)
    if not known_domains:
        sys.stderr.write("Warning: no Pfam domains found in the bofasa prep results - "
                         "was bofasa prep run with -sds/--skip-domain-splitting?\n")

    resolved = resolve_query_domains(queries, known_domains, myargs.pfam_hmm)
    if not resolved:
        error_exit("none of the Pfam domains of interest could be resolved.")

    ogs = load_protein_ortholog_groups(results_dir, myargs.exclude_mge_genomes)
    og_member_set = set(m for _, members in ogs for m in members)

    out_handle = open(myargs.output_file, 'w') if myargs.output_file else sys.stdout
    prot_handle = open(myargs.protein_output_file, 'w') if myargs.protein_output_file else None
    try:
        out_handle.write('\t'.join(REPORT_COLUMNS) + '\n')
        if prot_handle:
            prot_handle.write('\t'.join(['Query', 'Pfam_Domain', 'Ortholog_Group', 'Sample', 'Protein',
                                         'Domain_Copies', 'Architecture']) + '\n')

        for query, domain in resolved:
            rows = []
            for og, members in ogs:
                summary = summarize_og(og, members, domain, protein_domains, myargs.max_architectures)
                if summary is None or summary['Percent_Members_with_Domain'] < myargs.min_percent:
                    continue
                rows.append((summary, members))
            rows.sort(key=lambda r: (-r[0]['Percent_Members_with_Domain'], -r[0]['Total_Members'], r[0]['Ortholog_Group']))

            for summary, members in rows:
                summary = dict(summary, Query=query, Pfam_Domain=domain)
                out_handle.write('\t'.join(format_value(summary[c]) for c in REPORT_COLUMNS) + '\n')
                if prot_handle:
                    for m in sorted(members):
                        doms = protein_domains.get(m)
                        arch = format_architecture(doms) if doms is not None else NOT_FOUND_LABEL
                        prot_handle.write('\t'.join([query, domain, summary['Ortholog_Group'], m[0], m[1],
                                                     str(doms.count(domain) if doms else 0), arch]) + '\n')

            # Summary to stderr: also note proteins with the domain outside the reported OGs
            prots_with_domain = [k for k, doms in protein_domains.items() if domain in doms]
            if myargs.exclude_mge_genomes:
                checker = mge_sample_checker(results_dir)
                prots_with_domain = [k for k in prots_with_domain if not checker(k[0])]
            not_in_ogs = sum(1 for k in prots_with_domain if k not in og_member_set)
            msg = (f"{domain}: {len(prots_with_domain)} protein(s) carry the domain; "
                   f"{len(rows)} ortholog group(s) reported")
            if not_in_ogs:
                msg += f"; {not_in_ogs} protein(s) with the domain are not in any protein ortholog group"
            sys.stderr.write(msg + '\n')
    finally:
        if out_handle is not sys.stdout:
            out_handle.close()
        if prot_handle:
            prot_handle.close()


if __name__ == '__main__':
    query_og_pfam_domains()
