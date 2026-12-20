"""
Alignment functions for bofasa.

This module contains functions for creating multiple sequence alignments
using FAMSA (default) or MUSCLE super5.
"""

import os
import subprocess
import sys
import traceback
from concurrent.futures import ThreadPoolExecutor
from collections import defaultdict
from typing import Any, Dict, List, Set, Tuple
from Bio import SeqIO
from .utils import assess_job_intensity, setup_ready_directory, _iter_progress, multi_process, thread_imap
from . import config


def build_alignment_cmd(prot_file: str, prot_algn_file: str, threads: int,
                        aligner: str = config.DEFAULT_ALIGNER) -> List[str]:
    """
    Build the command line for the requested multiple sequence aligner.

    Parameters:
    -----------
    prot_file : str
        Input (unaligned) protein FASTA file
    prot_algn_file : str
        Output alignment FASTA file
    threads : int
        Number of threads for the aligner
    aligner : str, default=config.DEFAULT_ALIGNER
        Either "famsa" or "muscle" (MUSCLE super5)
    """
    if aligner == "famsa":
        return ["famsa", "-t", str(threads), prot_file, prot_algn_file]
    if aligner == "muscle":
        return ["muscle", "-super5", prot_file, "-threads", str(threads),
                "-output", prot_algn_file]
    raise ValueError(
        f"Unsupported aligner '{aligner}'; choose from {config.ALIGNMENT_METHODS}"
    )


def run_alignment(inputs) -> None:
    """
    Create a protein alignment using FAMSA (default) or MUSCLE super5.

    Parameters:
    -----------
    inputs : list
        List of inputs for the alignment job
        prot_file: str,
        prot_algn_file: str,
        threads: int,
        aligner: str (optional, defaults to config.DEFAULT_ALIGNER)
    """
    prot_file, prot_algn_file, threads = inputs[:3]
    aligner = inputs[3] if len(inputs) > 3 else config.DEFAULT_ALIGNER
    try:
        # Check if input file exists and has sequences
        try:
            with open(prot_file, 'r') as handle:
                sequences = list(SeqIO.parse(handle, 'fasta'))
                if len(sequences) < 2:
                    return True
        except Exception as e:
            sys.stderr.write(f"Error reading input file {prot_file}: {str(e)}\n")
            return False

        cmd = build_alignment_cmd(prot_file, prot_algn_file, threads, aligner)

        try:
            subprocess.run(cmd, check=True,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        except (subprocess.CalledProcessError, FileNotFoundError):
            sys.stderr.write(f"{aligner} command failed for {prot_file}\n")
            return False

        # Verify alignment file was created and is not empty
        if not os.path.exists(prot_algn_file):
            sys.stderr.write(f"Alignment file was not created: {prot_algn_file}\n")
            return False

        if os.path.getsize(prot_algn_file) == 0:
            sys.stderr.write(f"Alignment file is empty: {prot_algn_file}\n")
            return False

        # Verify alignment content
        try:
            with open(prot_algn_file, 'r') as handle:
                alignment_records = list(SeqIO.parse(handle, 'fasta'))
                if len(alignment_records) == 0:
                    msg = f"Alignment file contains no sequences: {prot_algn_file}\n"
                    raise RuntimeError(msg)
                if len(alignment_records) != len(sequences):
                    msg = (
                        f"Alignment file sequence count mismatch for {prot_algn_file}: "
                        f"expected {len(sequences)}, got {len(alignment_records)}\n"
                    )
                    raise RuntimeError(msg)
        except Exception as e:
            msg = f"Error reading alignment file {prot_algn_file}: {str(e)}\n"
            raise RuntimeError(msg)
        return True

    except Exception as e:
        sys.stderr.write(f"Error aligning {prot_file}: {str(e)}\n")
        return False


def create_domain_alignments(
    dog_seqs_dir: str,
    dog_algn_dir: str,
    log_object: Any,
    threads: int = config.DEFAULT_THREADS,  
    aligner: str = config.DEFAULT_ALIGNER,
) -> None:
    """
    Create domain alignments using parallel processing.

    This function aligns domain-specific protein sequences for coarse domain
    ortholog groups. Each alignment job uses 1 thread, and the work
    is parallelized across N processes where N is the number of threads.

    Parameters:
    -----------
    dog_seqs_dir : str
        Directory containing DOG protein sequence files
    dog_algn_dir : str
        Directory where aligned DOG protein files will be saved
    log_object : logging.Logger
        Logger object for recording progress and errors
    threads : int, default=4
        Number of processes to use for parallel processing (each uses 1 thread)
    aligner : str, default=config.DEFAULT_ALIGNER
        Multiple sequence aligner to use ("famsa" or "muscle")
    """
    try:
        # Get list of DOG sequence files
        dog_files: List[str] = [f for f in sorted(os.listdir(dog_seqs_dir)) if f.endswith('.fa')]

        if not dog_files:
            log_object.warning(f"No DOG sequence files found in {dog_seqs_dir}")
            return

        # Prepare tasks for parallel processing
        heavy_jobs = []
        light_jobs = []
        skipped_files = 0
        for dog_file in dog_files:
            seq_file: str = os.path.join(dog_seqs_dir, dog_file)
            prefix: str = '.fa'.join(dog_file.split('.fa')[:-1])
            algn_file: str = os.path.join(dog_algn_dir, f"{prefix}.msa.faa")

            try:
                heavy_job = assess_job_intensity(seq_file)
                if heavy_job:
                    heavy_jobs.append([seq_file, algn_file, threads, aligner])
                else:
                    light_jobs.append([seq_file, algn_file, 1, aligner])
            except Exception as e:
                skipped_files += 1
                log_object.error(
                    f"Error assessing job intensity for {seq_file}: {str(e)}"
                )
                continue

        _perform_parallelization(
            heavy_jobs,
            light_jobs,
            log_object,
            skipped_files,
            threads,
            "domain",
        )

    except Exception as e:
        log_object.error(
            f"Issues with creating domain protein alignments using {aligner}"
        )
        log_object.error(str(e))
        log_object.error(traceback.format_exc())
        sys.exit(1)


def create_protein_alignments(
    bofasa_prep_dir: str,
    resulting_ogs_file: str,
    prot_dir: str,
    prot_algn_dir: str,
    log_object: Any,
    threads: int = config.DEFAULT_THREADS,
    aligner: str = config.DEFAULT_ALIGNER,
) -> None:
    """
    Create protein alignments using FAMSA (default) or MUSCLE super5
    for full protein ortholog groups.

    Parameters:
    -----------
    bofasa_prep_dir : str
        Input directory for bofasa generated by bofasa_prep
    resulting_ogs_file : str
        Resulting orthogroups file
    prot_dir : str
        Directory containing protein sequences
    prot_algn_dir : str
        Directory to write protein alignments
    log_object : Any
        Logger object
    threads : int, default=config.DEFAULT_THREADS
        Number of threads to use for alignment
    aligner : str, default=config.DEFAULT_ALIGNER
        Multiple sequence aligner to use ("famsa" or "muscle")
    """
    try:
        prot_to_og: Dict[str, Dict[str, str]] = defaultdict(dict)
        samples: List[str] = []
        with open(resulting_ogs_file) as orof:
            for i, line in enumerate(orof):
                line = line.strip("\n")
                ls: List[str] = line.split("\t")
                if i == 0:
                    samples = ls[1:]
                    continue
                og: str = ls[0]
                for j, lts in enumerate(ls[1:]):
                    s: str = samples[j]
                    for lt in lts.split(", "):
                        if lt != "":
                            prot_to_og[s][lt] = og

        proteome_dir: str = bofasa_prep_dir + "Genome_Processing/Proteomes/"
        proteins_extracted = 0
        try:
            for f in sorted(os.listdir(proteome_dir)):
                if not f.endswith(".faa"):
                    continue
                s: str = ".faa".join(f.split(".faa")[:-1])
                try:
                    with open(os.path.join(proteome_dir, f)) as opf:
                        for rec in SeqIO.parse(opf, "fasta"):
                            lt: str = rec.id
                            if lt in prot_to_og[s]:
                                og: str = prot_to_og[s][lt]
                                outf: str = os.path.join(prot_dir, og + ".faa")
                                with open(outf, "a+") as outfh:
                                    outfh.write(">" + s + "|" + lt + "\n" + str(rec.seq) + "\n")
                                proteins_extracted += 1
                except Exception as e:
                    log_object.error(
                        f"Error processing proteome file {f}: {str(e)}"
                    )
                    continue
        except Exception as e:
            log_object.error(
                f"Error accessing proteome directory {proteome_dir}: {str(e)}"
            )
            raise
        
        log_object.info(f"Extracted {proteins_extracted} proteins for alignment")

        # Create output directory
        setup_ready_directory([prot_algn_dir], overwrite_mode="overwrite")

        # Process each protein file with job intensity assessment
        from .utils import assess_job_intensity

        heavy_jobs = []
        light_jobs = []
        skipped_files = 0        
        try:
            for pf in sorted(os.listdir(prot_dir)):
                if not pf.endswith('.faa'):
                    continue
                    
                prefix: str = '.faa'.join(pf.split('.faa')[:-1])
                prot_file: str = os.path.join(prot_dir, pf)
                prot_algn_file: str = os.path.join(prot_algn_dir, prefix + '.msa.faa')

                try:
                    # Assess job intensity
                    heavy_job: bool = assess_job_intensity(prot_file)

                    if heavy_job:
                        heavy_jobs.append([prot_file, prot_algn_file, threads, aligner])
                    else:
                        light_jobs.append([prot_file, prot_algn_file, 1, aligner])
                except Exception as e:
                    log_object.error(
                        f"Error assessing job intensity for {pf}: {str(e)}"
                    )
                    skipped_files += 1
                    continue
                
        except Exception as e:
            log_object.error(
                f"Error processing protein directory {prot_dir}: {str(e)}"
            )
            raise
        
        _perform_parallelization(
            heavy_jobs,
            light_jobs,
            log_object,
            skipped_files,
            threads,
            "protein",
        )
    except Exception as e:
        log_object.error("Error creating protein alignments")
        log_object.error(str(e))
        log_object.error(traceback.format_exc())
        sys.exit(1)
        

def _perform_parallelization(
    heavy_jobs: List[List[str]],
    light_jobs: List[List[str]],
    log_object: Any,
    skipped_files: int,
    threads: int,
    type: str = "protein",
) -> None:
    """
    Perform parallelization of protein alignments.
    """

    log_object.info(
        f"Prepared {len(heavy_jobs)} heavy jobs and {len(light_jobs)} light jobs for alignment"
    )
    if skipped_files > 0:
        log_object.info(
            f"Skipped {skipped_files} files (already aligned or errors)"
        )
    
    if not heavy_jobs:
        log_object.info(f"No heavy {type} alignment jobs")
        
    # process heavy jobs
    if heavy_jobs:
        try:
            with ThreadPoolExecutor(max_workers=1) as executor:
                results: List[bool] = list(
                    _iter_progress(
                        executor.map(run_alignment, heavy_jobs),
                        total=len(heavy_jobs),
                        description=f"Creating heavy {type} alignments",
                    )
                )
        except Exception as e:
            log_object.error(
                f"Error during threaded protein alignment: {str(e)}"
            )
            log_object.error(traceback.format_exc())
            raise

        # Count successful alignments
        successful_alignments = sum(results)
        failed_alignments = len(heavy_jobs) - successful_alignments

        log_object.info(
            f"Heavy {type} alignments completed: {successful_alignments} successful, {failed_alignments} failed"
        )

    # Process light jobs
    try:
        with ThreadPoolExecutor(max_workers=threads) as executor:
            results: List[bool] = list(
                _iter_progress(
                    executor.map(run_alignment, light_jobs),
                    total=len(light_jobs),
                    description=f"Creating light {type} alignments",
                )
            )
    except Exception as e:
        log_object.error(
            f"Error during threaded light protein alignment: {str(e)}"
        )
        log_object.error(traceback.format_exc())
        raise

    # Count successful alignments
    successful_alignments = sum(results)
    failed_alignments = len(light_jobs) - successful_alignments

    log_object.info(
        f"Light {type} alignments completed: {successful_alignments} successful, "
        f"{failed_alignments} failed"
    )


def create_near_scc_resolved_domain_protein_alignments(
    bofasa_prep_dir: str,
    resulting_dogs_file: str,
    dogs_seqs_dir: str,
    dogs_algn_dir: str,
    dogs_trim_dir: str,
    merged_core_genome_file: str,
    log_object: Any,
    threads: int = config.DEFAULT_THREADS,
    near_scc_prop: float = config.DEFAULT_NEAR_SCC_PROP,
    trimal_options: str = config.DEFAULT_TRIMAL_OPTIONS,
    allow_mge: bool = False,
    aligner: str = config.DEFAULT_ALIGNER,
) -> None:
    """
    Create protein alignments for near single-copy-core resolved domain ortholog groups using FAMSA (default) or MUSCLE super5.

    Parameters:
    -----------
    bofasa_prep_dir : str
        Directory containing bofasa prep results
    resulting_dogs_file : str
        File containing resulting domain ortholog groups
    dogs_seqs_dir : str
        Directory for coarse domain ortholog group sequences
    dogs_algn_dir : str
        Directory for alignments
    dogs_trim_dir : str
        Directory for trimmed alignments
    merged_core_genome_file : str
        Output merged core genome file
    log_object : Any
        Logger object
    threads : int, default=config.DEFAULT_THREADS
        Number of threads to use
    near_scc_prop : float, default=config.DEFAULT_NEAR_SCC_PROP
        Proportion for near single-copy-core
    trimal_options : str, default=config.DEFAULT_TRIMAL_OPTIONS
        TrimAl options
    allow_mge : bool, default=False
        Whether to allow mobile genetic elements
    aligner : str, default=config.DEFAULT_ALIGNER
        Multiple sequence aligner to use ("famsa" or "muscle")
    """
    try:
        # Create output directories
        setup_ready_directory([dogs_seqs_dir, dogs_algn_dir, dogs_trim_dir], overwrite_mode="overwrite")

        # Load MGE protein sets
        isfinder_file: str = os.path.join(bofasa_prep_dir, 'Sample_IS_Element_Proteins.txt')

        mge_set: Set[str] = set()

        if os.path.isfile(isfinder_file):
            with open(isfinder_file) as oif:
                for line in oif:
                    line = line.strip()
                    ls = line.split('\t')
                    mge_set.add(ls[1])

        # Proteins on plasmids or phages (geNomad or user-provided coordinates)
        from .mge import load_mge_protein_annotations
        mge_type_proteins, _ = load_mge_protein_annotations(bofasa_prep_dir)
        for type_proteins in mge_type_proteins.values():
            mge_set.update(type_proteins)

        # MGE genomes extracted with bofasa prep -emg (plasmids/phages as separate samples)
        # are not part of the core genome: their columns are ignored when determining
        # (near) single-copy-core DOGs and they get no row in the core genome alignment
        from .mge import MGE_METADATA_FILE, mge_samples_from_metadata
        mge_samples: Set[str] = mge_samples_from_metadata(
            os.path.join(bofasa_prep_dir, MGE_METADATA_FILE)
        )

        # Parse domain ortholog groups and filter by MGE content and single-copy status
        prot_to_og: Dict[str, str] = {}
        samples: List[str] = []
        genome_columns: List[int] = []

        with open(resulting_dogs_file) as orof:
            for i, line in enumerate(orof):
                ls = line.rstrip('\n').split('\t')
                if i == 0:
                    all_samples = ls[1:]
                    genome_columns = [j for j, sample in enumerate(all_samples, start=1)
                                      if sample not in mge_samples]
                    samples = [ls[j] for j in genome_columns]
                    excluded = len(all_samples) - len(samples)
                    if excluded:
                        log_object.info(
                            f"Core genome: ignoring {excluded} extracted MGE (plasmid/phage) "
                            f"sample(s); single-copy-core status is based on {len(samples)} genomes"
                        )
                    if not samples:
                        raise RuntimeError("No (non-MGE) genomes found for core genome construction.")
                    continue

                og: str = ls[0]
                cells: List[str] = [ls[j] if j < len(ls) else '' for j in genome_columns]

                # Check if OG contains MGE proteins (IS elements, and plasmid/phage proteins
                # annotated within genomes when MGEs were not extracted as separate samples)
                og_has_mge_prot: bool = False
                for lts in cells:
                    for lt in lts.split(','):
                        lt = lt.strip()
                        if lt and lt.split('|')[1] in mge_set:
                            og_has_mge_prot = True

                if not allow_mge and og_has_mge_prot:
                    continue

                # Genomes with exactly one copy of the DOG
                sc_chunks: List[str] = []
                for lts in cells:
                    members = [lt.strip() for lt in lts.split(',') if lt.strip()]
                    if len(members) == 1:
                        sc_chunks.append(members[0])

                # Only include OGs that meet the near single-copy-core threshold
                if float(len(sc_chunks) / len(samples)) >= near_scc_prop:
                    for lt in sc_chunks:
                        prot_to_og[lt] = og

        # Extract protein sequences for selected OGs (written sorted by header, so the
        # aligner input does not depend on the order of proteins in the input files)
        og_seqs: Dict[str, List[Tuple[str, str]]] = defaultdict(list)
        proteome_dir: str = os.path.join(bofasa_prep_dir, 'Domain_and_Interdomain_FASTAs')
        for f in sorted(os.listdir(proteome_dir)):
            if not f.endswith('.faa'):
                continue
            with open(os.path.join(proteome_dir, f)) as opf:
                for rec in SeqIO.parse(opf, 'fasta'):
                    if rec.id in prot_to_og:
                        og_seqs[prot_to_og[rec.id]].append((rec.id, str(rec.seq)))
        for og, seqs in og_seqs.items():
            with open(os.path.join(dogs_seqs_dir, og + '.faa'), 'w') as outfh:
                for lt, seq in sorted(seqs):
                    outfh.write(f'>{lt}\n{seq}\n')

        # Create alignment and trimming commands
        msa_trim_cmds: List[List[str]] = []
        heavy_jobs = []
        light_jobs = []
        for pf in sorted(os.listdir(dogs_seqs_dir)):
            prefix: str = '.faa'.join(pf.split('.faa')[:-1])
            prot_file: str = os.path.join(dogs_seqs_dir, pf)
            prot_algn_file: str = os.path.join(dogs_algn_dir, prefix + '.msa.faa')
            prot_algn_trim_file: str = os.path.join(dogs_trim_dir, prefix + '.trimmed.msa.faa')

            # Assess job intensity to determine threading strategy
            heavy_job: bool = assess_job_intensity(prot_file)

            if heavy_job:
                # For heavy jobs, run the aligner separately with all threads
                heavy_jobs.append([prot_file, prot_algn_file, threads, aligner])
            else:
                # For light jobs, run the aligner in parallel
                light_jobs.append([prot_file, prot_algn_file, 1, aligner])

            # Trim every alignment
            trimal_cmd: List[str] = ['trimal', '-in', prot_algn_file, '-out', prot_algn_trim_file] + trimal_options.split() + [log_object]
            msa_trim_cmds.append(trimal_cmd)
        
        _perform_parallelization(
            heavy_jobs,
            light_jobs,
            log_object,
            0,
            threads,
            "domain",
        )

        # Run alignment and trimming commands in parallel
        if msa_trim_cmds:
            msg: str = f"Running {len(msa_trim_cmds)} alignment and trimming jobs"
            log_object.info(msg)

            try:
                for _ in _iter_progress(
                    thread_imap(multi_process, msa_trim_cmds, threads),
                    total=len(msa_trim_cmds),
                    description="Running alignments and trimming",
                ):
                    pass
            except Exception as e:
                log_object.error("Error in alignment and trimming multiprocessing")
                log_object.error(str(e))
                log_object.error(traceback.format_exc())

        # Create merged core genome alignment
        sample_seqs: Dict[str, str] = defaultdict(lambda: "")

        for f in sorted(os.listdir(dogs_trim_dir)):
            samples_accounted: Set[str] = set()
            seqlen: int = 0

            with open(os.path.join(dogs_trim_dir, f)) as ortf:
                for rec in SeqIO.parse(ortf, 'fasta'):
                    seq: str = str(rec.seq)
                    seqlen = len(seq)
                    if seqlen == 0:
                        continue
                    s: str = rec.id.split('|')[0]
                    samples_accounted.add(s)
                    sample_seqs[s] += seq

            # Add gaps for samples not present in this alignment
            for s in samples:
                if s not in samples_accounted:
                    sample_seqs[s] += ('-' * seqlen)

        # Write merged core genome alignment (genomes in the order of the DOG table)
        with open(merged_core_genome_file, 'w') as aln_handle:
            for s in samples:
                if s in sample_seqs:
                    aln_handle.write(f'>{s}\n{sample_seqs[s]}\n')

        log_object.info("Near single-copy-core resolved domain protein alignments completed successfully")

    except Exception as e:
        log_object.error("Issues with creating near single-copy-core resolved domain protein alignments")
        log_object.error(str(e))
        log_object.error(traceback.format_exc())
        raise
