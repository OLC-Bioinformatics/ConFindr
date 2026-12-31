#!/usr/bin/env python
from confindr_src.wrappers import bbtools, mash
from Bio import SeqIO
from pysam.utils import SamtoolsError
from bisect import bisect_left, bisect_right
from itertools import chain
import zlib
from statistics import mean, median, stdev
import multiprocessing
import urllib.request
import numpy as np
import subprocess
import logging
import shutil
import stat
import tarfile
import pysam
import glob
import gzip
import math
import csv
import os
import tempfile

try:
    from importlib.metadata import PackageNotFoundError
    from importlib.metadata import version as distribution_version
except ImportError:
    from pkg_resources import DistributionNotFound as PackageNotFoundError
    from pkg_resources import get_distribution

    def distribution_version(package_name):
        return get_distribution(package_name).version


def download_mash_sketch(output_folder):
    logging.info('Downloading mash refseq sketch...')
    urllib.request.urlretrieve('https://github.com/OLC-Bioinformatics/ConFindr/raw/master/refseq_sketch/refseq.msh',
                               os.path.join(output_folder, 'refseq.msh'))


def download_cgmlst_derived_data(output_folder):
    logging.info('Downloading cgMLST-derived data for Escherichia, Salmonella, and Listeria...')
    urllib.request.urlretrieve('https://ndownloader.figshare.com/files/14771267',
                               os.path.join(output_folder, 'confindr_db.tar.gz'))
    confindr_tar = os.path.join(output_folder, 'confindr_db.tar.gz')
    tar = tarfile.open(confindr_tar)
    tar.extractall(path=output_folder)
    tar.close()
    os.remove(confindr_tar)
    index(output_folder=output_folder,
          genera=['Escherichia', 'Listeria', 'Salmonella'],
          cgderived=True)


def index(output_folder, genera, cgderived=False):
    """

    :param output_folder:
    :param genera:
    :param cgderived:
    :return:
    """
    for predominant_genus in genera:
        if cgderived:
            sample_database = os.path.join(output_folder, '{pg}_db_cgderived.fasta'.format(pg=predominant_genus))
        else:
            sample_database = os.path.join(output_folder, '{pg}_db.fasta'.format(pg=predominant_genus))

        if not os.path.isfile(sample_database):

            if os.path.isfile(os.path.join(output_folder, 'gene_allele.txt')) and \
                    os.path.isfile(os.path.join(output_folder, 'rMLST_combined.fasta')):
                logging.info('Setting up rMLST genus-specific database for genus {pg}...'
                             .format(pg=predominant_genus))
                allele_list = find_genus_specific_allele_list(os.path.join(output_folder, 'gene_allele.txt'),
                                                              predominant_genus)
                # Create the allele-specific database
                setup_allelespecific_database(fasta_file=sample_database,
                                              database_folder=output_folder,
                                              allele_list=allele_list)
        # Perform the necessary samtools and KMA indexing
        index_databases(sample_database=sample_database)


def run_cmd(cmd):
    """
    Runs a command using subprocess, and returns both the stdout and stderr from that command
    If exit code from command is non-zero, raises subprocess.CalledProcessError
    :param cmd: command to run as a string, as it would be called on the command line
    :return: out, err: Strings that are the stdout and stderr from the command called.
    """
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    command_name = cmd.split(maxsplit=1)[0] if cmd.strip() else 'command'
    heartbeat_interval = 60
    elapsed = 0
    while True:
        try:
            out, err = p.communicate(timeout=heartbeat_interval)
            break
        except subprocess.TimeoutExpired:
            elapsed += heartbeat_interval
            logging.info('External command {} is still running after {} seconds.'
                         .format(command_name, elapsed))
    out = out.decode('utf-8')
    err = err.decode('utf-8')
    if p.returncode != 0:
        raise subprocess.CalledProcessError(p.returncode, cmd=cmd)
    return out, err


def write_to_logfile(logfile, out, err, cmd):
    """
    Writes stdout, stderr, and a command to a logfile
    :param logfile: Path to file to write output to.
    :param out: Stdout of program called, as a string
    :param err: Stderr of program called, as a string
    :param cmd: command that was used
    """
    with open(logfile, 'a+') as outfile:
        outfile.write('Command used: {}\n\n'.format(cmd))
        outfile.write('STDOUT: {}\n\n'.format(out))
        outfile.write('STDERR: {}\n\n'.format(err))


def dependency_check(dependency):
    """
    Uses shutil to check if a dependency is installed (won't check version of anything - just presence)
    :param dependency: The dependency as it would be called on the command line (i.e. for blastn, would be blastn)
    :return: True if dependency is present, False if it is not found.
    """
    if shutil.which(dependency) is not None:
        return True
    else:
        return False


def _mate_path(name, from_id, to_id):
    """Return the path of the mate file, replacing the read identifier in the file name only.

    Replacing it in the whole path breaks paired-read detection when a directory name contains the
    identifier (for example a folder called run_104 with -fid _1), and the mates are then treated
    as unpaired reads.
    """
    directory, base = os.path.split(name)
    return os.path.join(directory, base.replace(from_id, to_id))


def find_paired_reads(fastq_directory, forward_id='_R1', reverse_id='_R2'):
    """
    Looks at a directory to try to find paired fastq files. Should be able to find anything fastq.
    :param fastq_directory: Complete path to directory containing fastq files.
    :param forward_id: Identifier for forward reads. Default R1.
    :param reverse_id: Identifier for reverse reads. Default R2.
    :return: List containing pairs of fastq files, in format [[forward_1, reverse_1], [forward_2, reverse_2]], etc.
    """
    pair_list = list()

    fastq_files = glob.glob(os.path.join(fastq_directory, '*.f*q*'))
    for name in sorted(fastq_files):
        mate = _mate_path(name, forward_id, reverse_id)
        if forward_id in os.path.basename(name) and os.path.isfile(mate):
            pair_list.append([name, mate])
    return pair_list


def find_unpaired_reads(fastq_directory, forward_id='_R1', reverse_id='_R2', find_fasta=False):
    """
    Looks at a directory to find unpaired fastq files.
    :param fastq_directory: Complete path to directory containing fastq files.
    :param forward_id: Identifier for forward reads. Default _R1.
    :param reverse_id: Identifier for forward reads. Default _R2.
    :param find_fasta: If False, will look for fastq files. Otherwise, looks for Fasta files.
    :return: List of files that appear to be unpaired reads.
    """
    read_list = list()
    if find_fasta is False:
        fastq_files = glob.glob(os.path.join(fastq_directory, '*.f*q*'))
    else:
        # Very misnamed!
        fastq_files = glob.glob(os.path.join(fastq_directory, '*.f*a*'))
    for name in sorted(fastq_files):
        # Iterate through files, adding them to our list of unpaired reads if:
        # 1) They don't have the forward identifier or the reverse identifier in their name.
        # 2) They have forward but the reverse isn't there.
        # 3) They have reverse but the forward isn't there.
        base = os.path.basename(name)
        if forward_id not in base and reverse_id not in base:
            read_list.append([name])
        elif forward_id in base and not os.path.isfile(_mate_path(name, forward_id, reverse_id)):
            read_list.append([name])
        elif reverse_id in base and not os.path.isfile(_mate_path(name, reverse_id, forward_id)):
            read_list.append([name])
    return read_list


def find_genus_specific_allele_list(profiles_file, target_genus):
    """
    A new way of making our specific databases: Make our profiles file have lists of every gene/allele present for
    each genus instead of just excluding a few genes for each. This way, should have much smaller databases
    while managing to make ConFindr a decent bit faster (maybe)
    :param profiles_file: Path to profiles file.
    :param target_genus: Genus you want to make a custom database for (STR)
    :return: List of gene/allele combinations that should be part of species-specific database.
    """
    alleles = list()
    with open(profiles_file) as f:
        lines = f.readlines()
    for line in lines:
        line = line.rstrip()
        genus = line.split(':')[0]
        if genus == target_genus:
            alleles = line.split(':')[1].split(',')[:-1]
    return alleles


def setup_allelespecific_database(fasta_file, database_folder, allele_list):
    """
    Since some genera have some rMLST genes missing, or two copies of some genes, genus-specific databases are needed.
    This will take only the alleles known to be part of each genus and write them to a genus-specific file.
    :param database_folder: Path to folder where rMLST_combined is stored.
    :param fasta_file: Path to fasta file to write allele-specific database to.
    :param allele_list: allele list generated by find_genus_specific_allele_list
    """
    rmlst_index = SeqIO.index(os.path.join(database_folder, 'rMLST_combined.fasta'), 'fasta')
    seqs = list()
    for s in allele_list:
        try:
            seqs.append(rmlst_index[s])
        except KeyError:
            logging.warning('Tried to add {} to allele-specific database, but could not find it.'.format(s))
    try:
        SeqIO.write(seqs, fasta_file, 'fasta')
    except FileNotFoundError:
        pass


def find_cross_contamination(databases, reads, sample_name, tmpdir='tmp', log='log.txt', threads=1,
                             min_matching_hashes=40):
    """
    Uses mash to find out whether or not a sample has more than one genus present, indicating cross-contamination.
    :param databases: A databases folder, which must contain refseq.msh, a mash sketch that has one representative
    per genus from refseq.
    :param reads: Relative path(s) to either unpaired (type STR) or paired (type LIST) FASTQ reads
    :param sample_name:
    :param tmpdir: Temporary directory to store mash result files in.
    :param log: Logfile to write to.
    :param threads: Number of threads to run mash with.
    :param min_matching_hashes: Minimum number of matching hashes in a MASH screen in order for a genus to be
    considered present in a sample. Default is 40
    :return: cross_contam: a bool that is True if more than one genus is found, and False otherwise.
    :return: genera_present: A string. If only one genus is found, string is NA. If more than one genus is found,
    the string is a list of genera present, separated by colons (i.e. for Escherichia and Salmonella found, string would
    be 'Escherichia:Salmonella'
    """
    genera_present = list()
    # Only run the MASH analyses if the screen.tab output file does not already exist
    screen_file = os.path.join(tmpdir, '{sn}_screen.tab'.format(sn=sample_name))
    if not os.path.isfile(screen_file):
        if type(reads) is str:
            out, err, cmd = mash.screen('{database}/refseq.msh'.format(database=databases), reads,
                                        threads=threads,
                                        w='',
                                        i='0.85',
                                        output_file=screen_file,
                                        returncmd=True)
        else:
            out, err, cmd = mash.screen('{database}/refseq.msh'.format(database=databases), reads[0],
                                        reads[1],
                                        threads=threads,
                                        w='',
                                        i='0.85',
                                        output_file=screen_file,
                                        returncmd=True)
        write_to_logfile(log, out, err, cmd)
    screen_output = mash.read_mash_screen(os.path.join(tmpdir, '{sn}_screen.tab'.format(sn=sample_name)))
    for item in screen_output:
        mash_genus = item.query_id.split('/')[-3]
        if 'Shigella' in mash_genus:
            mash_genus = 'Escherichia'
        matching_hashes = int(item.shared_hashes.split('/')[0])
        # Only add the genus to the genera_present list of the number of matching hashes exceeds the cutoff
        if matching_hashes >= min_matching_hashes:
            if mash_genus not in genera_present:
                genera_present.append(mash_genus)
    if len(genera_present) == 1:
        genera_present = genera_present[0]
    elif len(genera_present) == 0:
        genera_present = 'ND'
    else:
        tmpstr = ''
        for mash_genus in genera_present:
            tmpstr += mash_genus + ':'
        genera_present = tmpstr[:-1]
    return genera_present


def number_of_bases_above_threshold(high_quality_base_count, base_count_cutoff=2, base_fraction_cutoff=None):
    """
    Finds if a site has at least two bases of high quality, enough that it can be considered
    fairly safe to say that base is actually there.
    :param high_quality_base_count: Dictionary of count of HQ bases at a position where key is base and values is the
    count of that base.
    :param base_count_cutoff: Number of bases needed to support multiple allele presence.
    :param base_fraction_cutoff: Fraction of bases needed to support multiple allele presence.
    :return: True if site has at least base_count_cutoff/base_fraction_cutoff bases, False otherwise
    (changeable by user)
    """

    # make a dict by dictionary comprehension where values are True or False for each base depending on whether the
    # count meets the threshold.
    # Method differs depending on whether absolute or fraction cutoff is specified
    if base_fraction_cutoff:
        total_hq_base_count = sum(high_quality_base_count.values())
        bases_above_threshold = {base: float(count) / total_hq_base_count >= base_fraction_cutoff and count
                                 >= base_count_cutoff for (base, count) in high_quality_base_count.items()}
    else:
        bases_above_threshold = {base: count >= base_count_cutoff for (base, count) in high_quality_base_count.items()}

    # True is equal to 1 so sum of the number of Trues in the bases_above_threshold dict is the number of bases
    # passing threshold
    return sum(bases_above_threshold.values())


def parse_bam(bamfile_name, contig_name, pysam_fasta):
    """
    Use pysam to load the sorted BAM-formatted file, and subsequently the gene-specific read pileup
    :param bamfile_name: Name and path of the sorted BAM file
    :param contig_name: Name of the current gene
    :param pysam_fasta: pysam.FastaFile object created from the reference gene sequence
    :return: bamfile: pysam.AlignmentFile object of the BAM-formatted file
    :return pileup: A pysam pileup object created from the BAM file
    """
    # Load the sorted BAM-formatted file using pysam
    bamfile = pysam.AlignmentFile(bamfile_name, 'rb')
    # These parameters seem to be fairly undocumented with pysam, but I think that they should make the output
    # that I'm getting to match up with what I'm seeing in Tablet.
    pileup = bamfile.pileup(contig_name,
                            stepper='samtools',
                            ignore_orphans=False,
                            fastafile=pysam_fasta,
                            min_base_quality=0)
    return bamfile, pileup


def characterise_read(column, reference_sequence, fastq_records, quality_cutoff,
fasta=False, nanopore=False, keep_thresh=None):
    """
    Parses a column to characterize all the bases present. Determines the number of bases that fit certain criteria
    :param column: A pileupColumn generated by pysam
    :param reference_sequence: String of the FASTA reference gene sequence
    :param fastq_records: Dictionary of SeqIO records parsed from filtered FASTQ reads
    :param quality_cutoff: Desired min phred quality for a base in order to be counted towards a multi-allelic column
    If specified, both the base_cutoff and base_fraction_cutoff will have to be met
    :param fasta: Boolean of whether the samples are in FASTQ or FASTA format
    :param nanopore: Boolean of whether Nanopore reads were provided. Default is False.
    :return: filtered_read_dict: Dictionary with of base types: read direction: count
    :return: qualities: List of all phred scores in the pileup
    """
    # Initialise a dictionary to store the base details
    filtered_read_dict = {
        'congruent_SNV': dict(),
        'congruent_ref': dict(),
        'forward_SNV_reverse_SNV1': dict(),
        'reverse_SNV_forward_SNV1': dict(),
        'forward_SNV_reverse_ref': dict(),
        'reverse_SNV_forward_ref': dict(),
        'forward_SNV_reverse_UM_QF': dict(),
        'forward_ref_reverse_UM_QF': dict(),
        'forward_quality_filtered': dict(),
        'reverse_SNV_forward_UM_QF': dict(),
        'reverse_ref_forward_UM_QF': dict(),
        'reverse_quality_filtered': dict()
    }
    # Initialise a dictionary to store the details parsed from the pileup
    unfiltered_read_details = dict()
    # Initialise a list to store all the phred scores for the bases passing filter in the column
    qualities = list()
    # Iterate through every read present in the column of the pileup
    for read in column.pileups:
        # Not entirely sure why this is sometimes None, but it causes bad stuff
        if read.query_position is not None:
            if keep_thresh is not None:
                if (zlib.crc32(read.alignment.qname.encode('ascii', 'ignore')) & 0xffffffff) >= keep_thresh:
                    continue
            #  Initialise the read name in the dictionary as required
            if read.alignment.qname not in unfiltered_read_details:
                unfiltered_read_details[read.alignment.qname] = dict()
            # Extract the sequence of the base in the read
            query_base = read.alignment.query_sequence[read.query_position]
            # Extract the sequence of the base in the reference gene
            ref_base = reference_sequence[column.pos]
            # Create a boolean of whether the query base matches the reference base (is it a SNV?)
            match = query_base == ref_base
            # Read names in the pileup have the direction removed - add it back for future parsing. Not an issue for
            # FASTA files
            if not fasta and not nanopore:
                if read.alignment.is_read1:
                    if read.alignment.qname.split(' ')[0].endswith('/1'):
                        read_name = read.alignment.qname.split(' ')[0]
                    else:
                        read_name = read.alignment.qname.split(' ')[0] + '/1'
                else:
                    if read.alignment.qname.split(' ')[0].endswith('/2'):
                        read_name = read.alignment.qname.split(' ')[0]
                    else:
                        read_name = read.alignment.qname.split(' ')[0] + '/2'
            else:
                read_name = read.alignment.qname
            # FASTQ qualities are in sequencing order. On a reverse-strand
            # alignment, BAM query_position is counted from the opposite end of
            # the read, so use the quality of the aligned base. Do not read
            # query_qualities from this pileup: parse_bam supplies the reference
            # FASTA, and that pileup can replace stored qualities with BAQ values.
            quals = fastq_records[read_name].letter_annotations["phred_quality"]
            if read.alignment.is_reverse:
                quality = quals[len(quals) - 1 - read.query_position]
            else:
                quality = quals[read.query_position]
            # Initialise a dictionary to store the ran
            range_dict = dict()
            # Determine whether there are SNVs clustered together - they will be discarded from the analysis
            # Iterate through a range of the five positions preceding, and five subsequent
            # positions
            for iterator, contig_pos in enumerate(
                    chain(range(column.pos - 5, column.pos), range(column.pos + 1, column.pos + 6))):
                # Ensure that the contig position being examined isn't beyond the length of the gene
                if 0 <= contig_pos < len(reference_sequence) - 1:
                    # Calculate the read position corresponding to the current column position
                    read_pos = list(chain(range(read.query_position - 5, read.query_position),
                                          range(read.query_position + 1, read.query_position + 6)))[iterator]
                    # Ensure that read position being examined isn't beyond the length of the read
                    if 0 <= read_pos < read.alignment.query_alignment_end - 1:
                        # Populate the dictionary with the calculated positions
                        range_dict[contig_pos] = read_pos
            # Initialise a boolean of whether the current base passes filters, and should be added to the dictionary
            add_base = True
            # Iterate through the range_dict to extract the sequence of the bases in the range for both the read and
            # the reference sequence
            for contig_pos, read_pos in range_dict.items():
                try:
                    # Extract the sequence of the base
                    reference_base = reference_sequence[contig_pos]
                    base = read.alignment.query_sequence[read_pos]
                    # If any of the downstream or upstream bases do not match, set the boolean to False
                    if not match and reference_base != base:
                        add_base = False
                except KeyError:
                    pass
            # Populate the dictionary only if there are no other SNVs within five downstream and five upstream bases
            if add_base:
                unfiltered_read_details[read.alignment.qname][read.alignment.is_read1] = {
                    'mate unmapped': read.alignment.mate_is_unmapped,
                    'paired': read.alignment.is_paired,
                    'forward': read.alignment.is_read1,
                    'reverse': read.alignment.is_read2,
                    'match': match,
                    'qbase': query_base,
                    'rbase': ref_base,
                    'qual': quality,
                    'pos': column.pos,
                    'gene': column.reference_name
                }
                # Add the quality of the base
                if quality >= quality_cutoff:
                    qualities.append(quality)
    # Parse the unfiltered reads to characterise the bases
    for read_base, dir_dict in unfiltered_read_details.items():
        # Check to see if paired reads are present at this position
        if len(dir_dict) > 1:
            # SNV in both forward and reverse reads
            if not dir_dict[True]['match'] and not dir_dict[False]['match']:
                # Same SNV sequence - don't quality filter as the reads agreeing acts as a quality check
                if dir_dict[True]['qbase'] == dir_dict[False]['qbase']:
                    # Forward and reverse SNV - add two matches (for forward and reverse reads)
                    if dir_dict[True]['qbase'] not in filtered_read_dict['congruent_SNV']:
                        filtered_read_dict['congruent_SNV'][dir_dict[True]['qbase']] = 2
                    else:
                        filtered_read_dict['congruent_SNV'][dir_dict[True]['qbase']] += 2
                # Different SNV sequences
                else:
                    # Both SNV sequences pass quality
                    if dir_dict[True]['qual'] >= quality_cutoff and dir_dict[False]['qual'] >= quality_cutoff:
                        # Forward SNV1
                        if dir_dict[True]['qbase'] not in filtered_read_dict['forward_SNV_reverse_SNV1']:
                            filtered_read_dict['forward_SNV_reverse_SNV1'][dir_dict[True]['qbase']] = 1
                        else:
                            filtered_read_dict['forward_SNV_reverse_SNV1'][dir_dict[True]['qbase']] += 1
                        # Reverse SNV2
                        if dir_dict[False]['qbase'] not in filtered_read_dict['reverse_SNV_forward_SNV1']:
                            filtered_read_dict['reverse_SNV_forward_SNV1'][dir_dict[False]['qbase']] = 1
                        else:
                            filtered_read_dict['reverse_SNV_forward_SNV1'][dir_dict[False]['qbase']] += 1
                    # Only the forward reads pass quality
                    elif dir_dict[True]['qual'] >= quality_cutoff:
                        # Forward SNV reverse QF
                        if dir_dict[True]['qbase'] not in filtered_read_dict['forward_SNV_reverse_UM_QF']:
                            filtered_read_dict['forward_SNV_reverse_UM_QF'][dir_dict[True]['qbase']] = 1
                        else:
                            filtered_read_dict['forward_SNV_reverse_UM_QF'][dir_dict[True]['qbase']] += 1
                        # Reverse QF
                        if dir_dict[False]['qbase'] not in filtered_read_dict['reverse_quality_filtered']:
                            filtered_read_dict['reverse_quality_filtered'][dir_dict[False]['qbase']] = 1
                        else:
                            filtered_read_dict['reverse_quality_filtered'][dir_dict[False]['qbase']] += 1
                    # Only the reverse reads pass quality
                    elif dir_dict[False]['qual'] >= quality_cutoff:
                        # Reverse SNV forward QF
                        if dir_dict[False]['qbase'] not in filtered_read_dict['reverse_SNV_forward_UM_QF']:
                            filtered_read_dict['reverse_SNV_forward_UM_QF'][dir_dict[False]['qbase']] = 1
                        else:
                            filtered_read_dict['reverse_SNV_forward_UM_QF'][dir_dict[False]['qbase']] += 1
                        # Forward QF
                        if dir_dict[True]['qbase'] not in filtered_read_dict['forward_quality_filtered']:
                            filtered_read_dict['forward_quality_filtered'][dir_dict[True]['qbase']] = 1
                        else:
                            filtered_read_dict['forward_quality_filtered'][dir_dict[True]['qbase']] += 1
                    # Neither forward nor reverse reads pass quality
                    else:
                        # Forward QF
                        if dir_dict[True]['qbase'] not in filtered_read_dict['forward_quality_filtered']:
                            filtered_read_dict['forward_quality_filtered'][dir_dict[True]['qbase']] = 1
                        else:
                            filtered_read_dict['forward_quality_filtered'][dir_dict[True]['qbase']] += 1
                        # Reverse QF
                        if dir_dict[False]['qbase'] not in filtered_read_dict['reverse_quality_filtered']:
                            filtered_read_dict['reverse_quality_filtered'][dir_dict[False]['qbase']] = 1
                        else:
                            filtered_read_dict['reverse_quality_filtered'][dir_dict[False]['qbase']] += 1
            # SNV in forward read only
            elif not dir_dict[True]['match'] and dir_dict[False]['match']:
                # Since only the forward read supports the SNV, quality filter
                if dir_dict[True]['qual'] >= quality_cutoff:
                    if dir_dict[True]['qbase'] not in filtered_read_dict['forward_SNV_reverse_ref']:
                        filtered_read_dict['forward_SNV_reverse_ref'][dir_dict[True]['qbase']] = 1
                    else:
                        filtered_read_dict['forward_SNV_reverse_ref'][dir_dict[True]['qbase']] += 1
                    # Since the reverse base matches the reference, don't quality filter
                    if dir_dict[False]['qbase'] not in filtered_read_dict['forward_SNV_reverse_ref']:
                        filtered_read_dict['forward_SNV_reverse_ref'][dir_dict[False]['qbase']] = 1
                    else:
                        filtered_read_dict['forward_SNV_reverse_ref'][dir_dict[False]['qbase']] += 1
                # Reverse ref forward QF
                else:
                    if dir_dict[False]['qbase'] not in filtered_read_dict['reverse_ref_forward_UM_QF']:
                        filtered_read_dict['reverse_ref_forward_UM_QF'][dir_dict[False]['qbase']] = 1
                    else:
                        filtered_read_dict['reverse_ref_forward_UM_QF'][dir_dict[False]['qbase']] += 1
            # SNV in reverse read only
            elif dir_dict[True]['match'] and not dir_dict[False]['match']:
                # Quality filter
                if dir_dict[False]['qual'] >= quality_cutoff:
                    if dir_dict[False]['qbase'] not in filtered_read_dict['reverse_SNV_forward_ref']:
                        filtered_read_dict['reverse_SNV_forward_ref'][dir_dict[False]['qbase']] = 1
                    else:
                        filtered_read_dict['reverse_SNV_forward_ref'][dir_dict[False]['qbase']] += 1
                    # Since the forward base matches the reference, don't quality filter
                    if dir_dict[True]['qbase'] not in filtered_read_dict['reverse_SNV_forward_ref']:
                        filtered_read_dict['reverse_SNV_forward_ref'][dir_dict[True]['qbase']] = 1
                    else:
                        filtered_read_dict['reverse_SNV_forward_ref'][dir_dict[True]['qbase']] += 1
                # Forward ref reverse QF
                else:
                    if dir_dict[True]['qbase'] not in filtered_read_dict['forward_ref_reverse_UM_QF']:
                        filtered_read_dict['forward_ref_reverse_UM_QF'][dir_dict[True]['qbase']] = 1
                    else:
                        filtered_read_dict['forward_ref_reverse_UM_QF'][dir_dict[True]['qbase']] += 1
            # Both reads match the reference sequence - don't quality filter, and add two matches (for forward and
            # reverse reads)
            else:
                if dir_dict[True]['qbase'] not in filtered_read_dict['congruent_ref']:
                    filtered_read_dict['congruent_ref'][dir_dict[True]['qbase']] = 2
                else:
                    filtered_read_dict['congruent_ref'][dir_dict[True]['qbase']] += 2
        # Either the reads are unpaired, or only a single read aligns to this position on the gene (no overlap)
        else:
            for direction in dir_dict:
                # SNV supported by a single read
                if not dir_dict[direction]['match']:
                    if dir_dict[direction]['qual'] >= quality_cutoff:
                        # Forward
                        if direction:
                            if dir_dict[direction]['qbase'] not in filtered_read_dict['forward_SNV_reverse_UM_QF']:
                                filtered_read_dict['forward_SNV_reverse_UM_QF'][dir_dict[direction]['qbase']] = 1
                            else:
                                filtered_read_dict['forward_SNV_reverse_UM_QF'][dir_dict[direction]['qbase']] += 1
                        # Reverse
                        else:
                            if dir_dict[direction]['qbase'] not in filtered_read_dict['reverse_SNV_forward_UM_QF']:
                                filtered_read_dict['reverse_SNV_forward_UM_QF'][dir_dict[direction]['qbase']] = 1
                            else:
                                filtered_read_dict['reverse_SNV_forward_UM_QF'][dir_dict[direction]['qbase']] += 1
                    else:
                        # Forward QF
                        if dir_dict[direction]['qbase'] not in filtered_read_dict['forward_quality_filtered']:
                            filtered_read_dict['forward_quality_filtered'][dir_dict[direction]['qbase']] = 1
                        else:
                            filtered_read_dict['forward_quality_filtered'][dir_dict[direction]['qbase']] += 1

                # Match to the reference sequence supported by a single read
                else:
                    if dir_dict[direction]['qual'] >= quality_cutoff:
                        # Forward
                        if direction:
                            if dir_dict[direction]['qbase'] not in filtered_read_dict['forward_ref_reverse_UM_QF']:
                                filtered_read_dict['forward_ref_reverse_UM_QF'][dir_dict[direction]['qbase']] = 1
                            else:
                                filtered_read_dict['forward_ref_reverse_UM_QF'][dir_dict[direction]['qbase']] += 1
                        # Reverse
                        else:
                            if dir_dict[direction]['qbase'] not in filtered_read_dict['reverse_ref_forward_UM_QF']:
                                filtered_read_dict['reverse_ref_forward_UM_QF'][dir_dict[direction]['qbase']] = 1
                            else:
                                filtered_read_dict['reverse_ref_forward_UM_QF'][dir_dict[direction]['qbase']] += 1
                    else:
                        # Reverse QF
                        if dir_dict[direction]['qbase'] not in filtered_read_dict['reverse_quality_filtered']:
                            filtered_read_dict['reverse_quality_filtered'][dir_dict[direction]['qbase']] = 1
                        else:
                            filtered_read_dict['reverse_quality_filtered'][dir_dict[direction]['qbase']] += 1
    return filtered_read_dict, qualities



def _binomial_sf(k, n, p):
    """P(X >= k) for X ~ Binomial(n, p)."""
    if k <= 0:
        return 1.0
    if n <= 0 or p <= 0:
        return 0.0
    if p >= 1:
        return 1.0
    if k > n:
        return 0.0
    # Recurrence avoids large binomial coefficients.
    term = (1.0 - p) ** n
    cdf = 0.0
    for i in range(0, k):
        cdf += term
        term *= (n - i) / (i + 1) * p / (1.0 - p)
    return max(0.0, min(1.0, 1.0 - cdf))


def _bounded_base_cutoff(mean_error_prob, depth, ref_len, base_cutoff, error_cutoff=1.0, cap=20):
    """Smallest cutoff, not below the supplied cutoff and not above cap.

    A position is treated as a false cSNV when one alternate base reaches the
    cutoff by sequencing error. Each error is split equally across the three
    alternate bases. The cutoff is raised while the expected number of such
    positions in the gene is above error_cutoff / 100, matching the comment
    that multiplies the expected count by 100 and compares it with a percent
    threshold. The loop is bounded, including when depth times the error
    probability is at least 1.
    """
    if ref_len <= 0 or depth <= 0 or mean_error_prob <= 0:
        return base_cutoff, 0.0
    n = max(1, int(round(depth)))
    p_alt = min(1.0, mean_error_prob / 3.0)
    limit = error_cutoff / 100.0
    k = int(base_cutoff)
    expected = ref_len * 3.0 * _binomial_sf(k, n, p_alt)
    while expected > limit and k < cap:
        k += 1
        expected = ref_len * 3.0 * _binomial_sf(k, n, p_alt)
    return k, expected * 100.0


def determine_cutoff(qualities, reference_sequence, base_cutoff, error_cutoff=1.0):
    """
    Determine the base cutoff value to use for SNV determination
    :param qualities: List of phred scores for every base in the pileup
    :param reference_sequence: String of the FASTA reference gene sequence
    :param error_cutoff: Float of the error cutoff value to use. Default is 1.0%
    :return: base_cutoff: Int of calculated gene-specific cutoff value to use
    :return: The expected number of false positions, multiplied by 100
    """
    if not qualities or not reference_sequence:
        return base_cutoff, 0.0
    mean_error_prob = mean([10 ** (-(q / 10.0)) for q in qualities])
    depth = len(qualities) / len(reference_sequence)
    return _bounded_base_cutoff(mean_error_prob, depth, len(reference_sequence), base_cutoff, error_cutoff)


def _bases_passing_filters(filtered_read_dict, base_cutoff, base_fraction_cutoff):
    """Distinct bases that pass the stock count and fraction filters.

    Uses the same unfiltered categories and the same per-base totals as
    find_multibase_positions. The reference base is not excluded.
    """
    base_count = dict()
    total = 0
    observed = set()
    for category, base_dict in filtered_read_dict.items():
        if 'filtered' in category:
            continue
        for base, count in base_dict.items():
            observed.add(base)
            base_count[base] = base_count.get(base, 0) + count
            total += count
    passing = set()
    if total == 0:
        return passing
    for base in observed:
        if base not in ('A', 'C', 'G', 'T'):
            continue
        if base_count[base] < base_cutoff:
            continue
        if base_fraction_cutoff and float(base_count[base] / total) < base_fraction_cutoff:
            continue
        passing.add(base)
    return passing


def find_multibase_positions(ref_base, filtered_read_dict, base_cutoff, base_fraction_cutoff):
    """

    :param ref_base: String of the sequence of the reference gene at the current position
    :param filtered_read_dict: Dictionary with of base types: read direction: count
    :param base_cutoff: Integer of the number of identical mismatches in a column required for a SNV call
    :param base_fraction_cutoff: Float fraction of bases necessary to support a SNV call
    :return: snv_dict: Dictionary of characterised bases of the current column e.g. total, number matching reference
    sequence, number of SNVs in both forward and reverse reads, etc.
    :return: passing_snv_dict: Dictionary summarising counts of categories of bases e.g. congruent, forward, reverse,
    paired
    :return: total_coverage: Integer of the total number of bases passing filter in the pileup
    """
    # Initialise a dictionary to store the counts of the characterised bases
    snv_dict = {
        'total': 0,
        'total_congruent': 0,
        'total_congruent_SNV': 0,
        'total_forward': 0,
        'total_forward_SNV': 0,
        'total_reverse': 0,
        'total_reverse_SNV': 0,
        'total_SNV': 0
    }
    # Initialise the total depth of the column to zero
    total_coverage = 0
    # Initialise a dictionary to store the count for each individual nucleotide at this position e.g. A:24, G:2
    base_count = dict()
    # Iterate through the categories e.g. congruent_ref in the dictionary
    for category, base_dict in filtered_read_dict.items():
        # Iterate through the sequence of each query base, and the corresponding count
        for base, count in base_dict.items():
            # Do not process the base if it has been flagged as 'filtered'
            if 'filtered' not in category:
                # Populate the base counting dictionary with the base sequence and increment the count
                if base not in base_count:
                    base_count[base] = count
                else:
                    base_count[base] += count
                # Update the total coverage
                total_coverage += count
                snv_dict['total'] += count
            # Forward and reverse reads agree on base
            if 'congruent' in category:
                # Congruent reference sequence
                snv_dict['total_congruent'] += count
                snv_dict['total_forward'] += int(count / 2)
                snv_dict['total_reverse'] += int(count / 2)
                # Congruent SNVs
                if 'SNV' in category and base != ref_base:
                    snv_dict['total_congruent_SNV'] += count
                    snv_dict['total_forward_SNV'] += int(count / 2)
                    snv_dict['total_reverse_SNV'] += int(count / 2)
                    snv_dict['total_SNV'] += count
            # SNV in forward read
            elif category.startswith('forward_SNV'):
                snv_dict['total_forward'] += count
                if base != ref_base:
                    snv_dict['total_forward_SNV'] += count
                    snv_dict['total_SNV'] += count
            # Forward read matches reference
            elif category.startswith('forward_ref'):
                snv_dict['total_forward'] += count
            # SNV in reverse read
            elif category.startswith('reverse_SNV'):
                snv_dict['total_reverse'] += count
                if base != ref_base:
                    snv_dict['total_reverse_SNV'] += count
                    snv_dict['total_SNV'] += count
            # Reverse read match reference
            elif category.startswith('reverse_ref'):
                snv_dict['total_reverse'] += count
    # Initialise a dictionary to store the summary of characterised base types
    passing_snv_dict = {
        'congruent': {'A': 0, 'C': 0, 'G': 0, 'T': 0},
        'forward': {'A': 0, 'C': 0, 'G': 0, 'T': 0},
        'reverse': {'A': 0, 'C': 0, 'G': 0, 'T': 0},
        'paired': {'A': 0, 'C': 0, 'G': 0, 'T': 0}
    }
    # Boolean of whether there are bases passing filter, and the passing_snv_dict should be used
    return_dict = False
    # Iterate through the categories in the dictionary
    for category, base_dict in filtered_read_dict.items():
        # Iterate through each query base and its corresponding count
        for base, count in base_dict.items():
            # Congruent SNVs
            if 'congruent' in category and base != ref_base:
                # If the base_cutoff_fraction has been provided, use it in making SNV calls
                if base_fraction_cutoff:
                    # Ensure that the number of SNVs in the pileup is greater than the base_cutoff and the
                    # fraction of SNVs in the pileup is greater than the base_cutoff_fraction
                    if float(base_count[base] / snv_dict['total']) >= base_fraction_cutoff and base_count[base] \
                            >= base_cutoff:
                        # Update the summary dictionary with the base sequence and count
                        if base not in passing_snv_dict['congruent']:
                            passing_snv_dict['congruent'][base] = count
                        else:
                            passing_snv_dict['congruent'][base] += count
                        return_dict = True
                # If base_cutoff_fraction is not supplied, only the number of SNVs in the pileup must be greater than
                # the base_cutoff value in order for a SNV call
                else:
                    if base_count[base] >= base_cutoff:
                        if base not in passing_snv_dict['congruent']:
                            passing_snv_dict['congruent'][base] = count
                        else:
                            passing_snv_dict['congruent'][base] += count
                        return_dict = True
            # SNVs in the forward read
            if category.startswith('forward_SNV') and base != ref_base:
                if base_fraction_cutoff:
                    if float(base_count[base] / snv_dict['total']) >= base_fraction_cutoff and base_count[base] \
                            >= base_cutoff:
                        if base not in passing_snv_dict['forward']:
                            passing_snv_dict['forward'][base] = count
                        else:
                            passing_snv_dict['forward'][base] += count
                        return_dict = True
                else:
                    if base_count[base] >= base_cutoff:
                        if base not in passing_snv_dict['forward']:
                            passing_snv_dict['forward'][base] = count
                        else:
                            passing_snv_dict['forward'][base] += count
                        return_dict = True
            # SNVs in the reverse read
            if category.startswith('reverse_SNV') and base != ref_base:
                if base_fraction_cutoff:
                    if float(base_count[base] / snv_dict['total']) >= base_fraction_cutoff and base_count[base] \
                            >= base_cutoff:
                        if base not in passing_snv_dict['reverse']:
                            passing_snv_dict['reverse'][base] = count
                        else:
                            passing_snv_dict['reverse'][base] += count
                        return_dict = True
                else:
                    if base_count[base] >= base_cutoff:
                        if base not in passing_snv_dict['reverse']:
                            passing_snv_dict['reverse'][base] = count
                        else:
                            passing_snv_dict['reverse'][base] += count
                        return_dict = True
            # All unfiltered bases
            if base != ref_base and 'filtered' not in category:
                if base_fraction_cutoff:
                    if float(base_count[base] / snv_dict['total']) >= base_fraction_cutoff and base_count[base] \
                            >= base_cutoff:
                        if base not in passing_snv_dict['paired']:
                            passing_snv_dict['paired'][base] = count
                        else:
                            passing_snv_dict['paired'][base] += count
                        return_dict = True
                else:
                    if base_count[base] >= base_cutoff:
                        if base not in passing_snv_dict['paired']:
                            passing_snv_dict['paired'][base] = count
                        else:
                            passing_snv_dict['paired'][base] += count
                        return_dict = True
    if return_dict:
        # Count a column only when at least two distinct bases each pass the
        # same count and fraction filters, whether or not one of them is the reference.
        if len(_bases_passing_filters(filtered_read_dict, base_cutoff, base_fraction_cutoff)) < 2:
            return_dict = False
    if return_dict:
        return snv_dict, passing_snv_dict, total_coverage
    else:
        return snv_dict, dict(), total_coverage


def position_details(actual_position, passing_snv_dict, contig_name, ref_base, total_coverage, base_cutoff, error_perc):
    """
    Create a string summarising the ConFindr results for current gene
    :param actual_position: Integer of the adjusted position of the current base
    :param passing_snv_dict: Dictionary summarising counts of categories of bases
    :param contig_name: Name of current gene
    :param ref_base: Sequence of the current reference base
    :param total_coverage: Integer of the total depth at this position
    :param base_cutoff: Integer of the SNV depth cutoff value
    :param error_perc: Float of the calculated error value
    :return: to_write: String containing formatted outputs to be entered into the final report
    """
    # List of the base categories present in passing_snv_dict
    read_types = ['congruent', 'paired', 'forward', 'reverse']
    # Update the to_write string with basic information
    to_write = '{contig_name},{pos},{ref_base},'.format(contig_name=contig_name,
                                                        pos=actual_position,
                                                        ref_base=ref_base)
    # Initialise the coverage value to zero
    snv_coverage = 0
    # Iterate through all the read types
    for read_type in read_types:
        # Boolean of whether a semi-colon needs to be added to the string to separate all the base sequences
        semi_colon = False
        for base, coverage in passing_snv_dict[read_type].items():
            # Ensure that the base isn't empty
            if base:
                if semi_colon:
                    to_write += ';'
                to_write += '{base}:{depth}'.format(base=base,
                                                    depth=coverage)
                semi_colon = True
                # Increment the coverage only if the read type isn't 'paired'
                if read_type != 'paired':
                    snv_coverage += coverage
        to_write += ','
    # Format the error_perc to be more readable
    error_perc = '{:0.2f}'.format(error_perc) if error_perc else 'ND'
    to_write += '{snv_cov},{total_cov},{base_cutoff},{error_perc}\n'\
        .format(snv_cov=snv_coverage,
                total_cov=total_coverage,
                base_cutoff=base_cutoff,
                error_perc=error_perc)
    return to_write


def read_contig(contig_name, bamfile_name, reference_fasta, allele_records,
                fastq_records, quality_cutoff=20, base_cutoff=None,
                base_fraction_cutoff=None, fasta=False, error_cutoff=1.0,
                nanopore=False, max_depth=0):
    """
    Examines a contig to find if there are positions where more than one base is present.
    :param contig_name: Name of contig as a string.
    :param bamfile_name: Full path to bamfile. Must be sorted/indexed
    :param reference_fasta: Full path to fasta file that was used to generate the bamfile.
    :param allele_records:
    :param fastq_records: Dictionary of SeqIO records parsed from filtered FASTQ reads
    :param quality_cutoff: Bases must have at least this phred score to be considered (INT)
    :param base_cutoff: At least this many bases must support a minor variant (INT)
    :param base_fraction_cutoff: At least this percentage of bases must support minor variant (FLOAT)
    :param fasta: Boolean on whether the samples are in FASTA format. Default is False
    :param error_cutoff: Float of the error cutoff value to use. Default is 1.0%
    :param nanopore: Boolean of whether Nanopore reads were provided. Default is False.
    :return: Dictionary of positions where more than one base is present. Keys are contig name, values are positions
    """
    pysam_fasta = pysam.FastaFile(reference_fasta)
    multibase_position_dict = dict()
    to_write = str()
    # If analysing FASTA files, a single base difference is all that is expected
    if fasta:
        base_cutoff = 1
    reference_sequence = str(allele_records[contig_name].seq).upper()
    keep_thresh = None
    if max_depth and max_depth > 0 and len(reference_sequence) > 0:
        with pysam.AlignmentFile(bamfile_name, 'rb') as _bf:
            _cov = _bf.count_coverage(contig_name, start=0, stop=len(reference_sequence),
                                      quality_threshold=0, read_callback='all')
            _mean_depth = sum(int(np.asarray(a, dtype=np.uint32).sum()) for a in _cov) / len(reference_sequence)
        if _mean_depth > max_depth:
            keep_thresh = int((max_depth / _mean_depth) * 4294967296.0)
    # Parse the BAM file with pysam to create AlignmentFile, and AlignmentFile.pileup objects
    bamfile, pileup = parse_bam(bamfile_name=bamfile_name,
                                contig_name=contig_name,
                                pysam_fasta=pysam_fasta)
    filtered_read_dict = dict()
    quality_list = list()
    for i, column in enumerate(pileup):
        filtered_reads, qualities = characterise_read(column=column,
                                                      reference_sequence=reference_sequence,
                                                      fastq_records=fastq_records,
                                                      quality_cutoff=quality_cutoff,
                                                      fasta=fasta,
                                                      nanopore=nanopore,
                                                      keep_thresh=keep_thresh)
        filtered_read_dict[i] = filtered_reads
        quality_list += qualities
    # Initialise the calculated error percentage to zero
    error_perc = None
    # If the base_cutoff is not manually specified on the command-line, adjust it based
    # upon overall sequence quality
    if base_cutoff != 3:
        base_cutoff, error_perc = determine_cutoff(qualities=quality_list,
                                                   reference_sequence=reference_sequence,
                                                   base_cutoff = base_cutoff,
                                                   error_cutoff=error_cutoff)
    bamfile.close()
    # It seems that the pileup (generator?) is used up above, so it must be recreated
    bamfile, pileup = parse_bam(bamfile_name=bamfile_name,
                                contig_name=contig_name,
                                pysam_fasta=pysam_fasta)
    for i, column in enumerate(pileup):
        # Extract the sequence of the reference gene at the current position
        ref_base = reference_sequence[column.pos]
        if ref_base not in ('A', 'C', 'G', 'T'):
            continue
        # Summarise the pileup
        snv_dict, passing_snv_dict, total_coverage = \
            find_multibase_positions(ref_base=ref_base,
                                     filtered_read_dict=filtered_read_dict[i],
                                     base_cutoff=base_cutoff,
                                     base_fraction_cutoff=base_fraction_cutoff)
        # If there are any SNVs called for the gene, update the multibase_position_dict, and to_write string
        if passing_snv_dict:
            # Pysam starts counting at 0, whereas we actually want to start counting at 1.
            actual_position = column.pos + 1
            # Initialise the gene name in the dictionary as required
            if column.reference_name not in multibase_position_dict:
                multibase_position_dict[column.reference_name] = dict()
            # Update the dictionary with the actual position:
            multibase_position_dict[column.reference_name].update({actual_position: passing_snv_dict})
            to_write += position_details(actual_position=actual_position,
                                         passing_snv_dict=passing_snv_dict,
                                         contig_name=contig_name,
                                         ref_base=ref_base,
                                         total_coverage=total_coverage,
                                         base_cutoff=base_cutoff,
                                         error_perc=error_perc)
    bamfile.close()
    return multibase_position_dict, to_write



_BASE_TO_IDX = {'A': 0, 'C': 1, 'G': 2, 'T': 3}
_WORKER_STATE = {}


def _determine_cutoff_from_stats(qual_sum, qual_count, ref_len, base_cutoff, error_cutoff=1.0, error_prob_sum=None):
    if qual_count <= 0 or ref_len <= 0:
        return base_cutoff, 0.0
    if error_prob_sum is None:
        mean_error_prob = 10 ** (-((qual_sum / qual_count) / 10.0))
    else:
        mean_error_prob = error_prob_sum / qual_count
    depth = qual_count / ref_len
    return _bounded_base_cutoff(mean_error_prob, depth, ref_len, base_cutoff, error_cutoff)


def _classify_column_reads(unfiltered_col, quality_cutoff):
    """Exact reproduction of characterise_read's paired-read classification for one column."""
    filtered_read_dict = {
        'congruent_SNV': dict(),
        'congruent_ref': dict(),
        'forward_SNV_reverse_SNV1': dict(),
        'reverse_SNV_forward_SNV1': dict(),
        'forward_SNV_reverse_ref': dict(),
        'reverse_SNV_forward_ref': dict(),
        'forward_SNV_reverse_UM_QF': dict(),
        'forward_ref_reverse_UM_QF': dict(),
        'forward_quality_filtered': dict(),
        'reverse_SNV_forward_UM_QF': dict(),
        'reverse_ref_forward_UM_QF': dict(),
        'reverse_quality_filtered': dict()
    }
    for dir_dict in unfiltered_col.values():
        if len(dir_dict) > 1:
            f_match, f_qbase, f_qual = dir_dict[True]
            r_match, r_qbase, r_qual = dir_dict[False]
            if not f_match and not r_match:
                if f_qbase == r_qbase:
                    d = filtered_read_dict['congruent_SNV']
                    d[f_qbase] = d.get(f_qbase, 0) + 2
                else:
                    f_ok = f_qual >= quality_cutoff
                    r_ok = r_qual >= quality_cutoff
                    if f_ok and r_ok:
                        d1 = filtered_read_dict['forward_SNV_reverse_SNV1']
                        d1[f_qbase] = d1.get(f_qbase, 0) + 1
                        d2 = filtered_read_dict['reverse_SNV_forward_SNV1']
                        d2[r_qbase] = d2.get(r_qbase, 0) + 1
                    elif f_ok:
                        d1 = filtered_read_dict['forward_SNV_reverse_UM_QF']
                        d1[f_qbase] = d1.get(f_qbase, 0) + 1
                        d2 = filtered_read_dict['reverse_quality_filtered']
                        d2[r_qbase] = d2.get(r_qbase, 0) + 1
                    elif r_ok:
                        d1 = filtered_read_dict['reverse_SNV_forward_UM_QF']
                        d1[r_qbase] = d1.get(r_qbase, 0) + 1
                        d2 = filtered_read_dict['forward_quality_filtered']
                        d2[f_qbase] = d2.get(f_qbase, 0) + 1
                    else:
                        d1 = filtered_read_dict['forward_quality_filtered']
                        d1[f_qbase] = d1.get(f_qbase, 0) + 1
                        d2 = filtered_read_dict['reverse_quality_filtered']
                        d2[r_qbase] = d2.get(r_qbase, 0) + 1
            elif not f_match and r_match:
                if f_qual >= quality_cutoff:
                    d = filtered_read_dict['forward_SNV_reverse_ref']
                    d[f_qbase] = d.get(f_qbase, 0) + 1
                    d[r_qbase] = d.get(r_qbase, 0) + 1
                else:
                    d = filtered_read_dict['reverse_ref_forward_UM_QF']
                    d[r_qbase] = d.get(r_qbase, 0) + 1
            elif f_match and not r_match:
                if r_qual >= quality_cutoff:
                    d = filtered_read_dict['reverse_SNV_forward_ref']
                    d[r_qbase] = d.get(r_qbase, 0) + 1
                    d[f_qbase] = d.get(f_qbase, 0) + 1
                else:
                    d = filtered_read_dict['forward_ref_reverse_UM_QF']
                    d[f_qbase] = d.get(f_qbase, 0) + 1
            else:
                d = filtered_read_dict['congruent_ref']
                d[f_qbase] = d.get(f_qbase, 0) + 2
        else:
            for direction, (match, qbase, qual) in dir_dict.items():
                if not match:
                    if qual >= quality_cutoff:
                        key = 'forward_SNV_reverse_UM_QF' if direction else 'reverse_SNV_forward_UM_QF'
                    else:
                        key = 'forward_quality_filtered'
                else:
                    if qual >= quality_cutoff:
                        key = 'forward_ref_reverse_UM_QF' if direction else 'reverse_ref_forward_UM_QF'
                    else:
                        key = 'reverse_quality_filtered'
                d = filtered_read_dict[key]
                d[qbase] = d.get(qbase, 0) + 1
    return filtered_read_dict



def _base_quality(qquals, qpos):
    """Return the Phred score of the aligned base.

    BAM query_qualities are stored in query_sequence order, including on
    reverse-strand alignments.
    """
    if qquals is None:
        return 40
    return qquals[qpos]


def _has_nearby_snv(reference_sequence, query_sequence, contig_pos, query_pos,
                     query_alignment_end):
    ref_limit = len(reference_sequence) - 1
    query_limit = query_alignment_end - 1
    for offset in (-5, -4, -3, -2, -1, 1, 2, 3, 4, 5):
        nearby_contig_pos = contig_pos + offset
        nearby_query_pos = query_pos + offset
        if (0 <= nearby_contig_pos < ref_limit
                and 0 <= nearby_query_pos < query_limit
                and reference_sequence[nearby_contig_pos]
                != query_sequence[nearby_query_pos]):
            return True
    return False


def _reference_cache_paths(sample_tmp_dir, sample_name, consensus_ref):
    suffix = '_consensus' if consensus_ref else ''
    return (
        os.path.join(sample_tmp_dir, '{sn}{suffix}_alleles.fasta'.format(
            sn=sample_name,
            suffix=suffix,
        )),
        os.path.join(sample_tmp_dir, '{sn}{suffix}_contamination.bam'.format(
            sn=sample_name,
            suffix=suffix,
        )),
        os.path.join(sample_tmp_dir, '{sn}{suffix}_contamination_sorted.bam'.format(
            sn=sample_name,
            suffix=suffix,
        )),
    )


def read_contig_fast(contig_name, bamfile_name, reference_fasta, allele_records,
                     quality_cutoff=20, base_cutoff=None,
                     base_fraction_cutoff=None, fasta=False, error_cutoff=1.0,
                     nanopore=False, max_depth=0):
    """
    Fast C-level pileup replacement for read_contig.
    Uses pysam.AlignmentFile.count_coverage(quality_threshold=0) to screen candidate
    positions in C, then runs exact ConFindR read/pair characterisation (including
    +-5 bp clustered-SNV filter and paired-read overlap logic) only at candidate sites.
    Base qualities are read directly from BAM query_qualities (oriented to query_sequence).
    """
    multibase_position_dict = dict()
    to_write = str()
    if fasta:
        base_cutoff = 1
    reference_sequence = str(allele_records[contig_name].seq).upper()
    ref_len = len(reference_sequence)
    if ref_len == 0:
        return multibase_position_dict, to_write

    bamfile = pysam.AlignmentFile(bamfile_name, 'rb')
    try:
        cov_arrays = bamfile.count_coverage(contig_name, start=0, stop=ref_len,
                                            quality_threshold=0, read_callback='all')
        cov = np.asarray(cov_arrays, dtype=np.uint32)  # shape (4, ref_len): A, C, G, T

        total_bases = int(cov.sum())
        mean_depth = total_bases / ref_len
        subsample = bool(max_depth and max_depth > 0 and mean_depth > max_depth)
        keep_thresh = int((max_depth / mean_depth) * 4294967296.0) if subsample else 4294967296

        error_perc = None
        if base_cutoff != 3:
            qual_sum = 0
            qual_count = 0
            error_prob_sum = 0.0
            for r in bamfile.fetch(contig_name):
                if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate:
                    continue
                if subsample:
                    if (zlib.crc32(r.query_name.encode('ascii', 'ignore')) & 0xffffffff) >= keep_thresh:
                        continue
                qseq = r.query_sequence
                qq = r.query_qualities
                if qseq is None:
                    continue
                for qpos, rpos in r.get_aligned_pairs(matches_only=True):
                    if qpos is None or rpos is None or not 0 <= rpos < ref_len:
                        continue
                    if (qseq[qpos] != reference_sequence[rpos]
                            and _has_nearby_snv(
                                reference_sequence=reference_sequence,
                                query_sequence=qseq,
                                contig_pos=rpos,
                                query_pos=qpos,
                                query_alignment_end=r.query_alignment_end,
                            )):
                        continue
                    qual = _base_quality(qq, qpos)
                    if qual >= quality_cutoff:
                        qual_count += 1
                        qual_sum += qual
                        error_prob_sum += 10 ** (-(qual / 10.0))
            base_cutoff, error_perc = _determine_cutoff_from_stats(
                qual_sum=qual_sum,
                qual_count=qual_count,
                ref_len=ref_len,
                base_cutoff=base_cutoff,
                error_cutoff=error_cutoff,
                error_prob_sum=error_prob_sum,
            )

        # Vectorised candidate screening: any A/C/G/T ref position where a non-ref base has raw count >= base_cutoff
        ref_idx = np.fromiter((_BASE_TO_IDX.get(c, -1) for c in reference_sequence), dtype=np.int8, count=ref_len)
        valid_ref = ref_idx >= 0
        nonref_cov = cov.copy()
        valid_pos = np.nonzero(valid_ref)[0]
        nonref_cov[ref_idx[valid_pos], valid_pos] = 0
        cand_positions = np.nonzero(valid_ref & (nonref_cov.max(axis=0) >= base_cutoff))[0]
        if cand_positions.size == 0:
            return multibase_position_dict, to_write

        cand_list = cand_positions.tolist()
        cand_min = cand_list[0]
        cand_max = cand_list[-1]
        unfiltered = {p: {} for p in cand_list}

        for r in bamfile.fetch(contig_name, cand_min, cand_max + 1):
            if r.is_unmapped or r.is_secondary or r.is_qcfail or r.is_duplicate:
                continue
            r_start = r.reference_start
            r_end = r.reference_end
            if r_end is None:
                continue
            lo = bisect_left(cand_list, r_start)
            hi = bisect_left(cand_list, r_end)
            if lo >= hi:
                continue
            if subsample:
                if (zlib.crc32(r.query_name.encode('ascii', 'ignore')) & 0xffffffff) >= keep_thresh:
                    continue

            qseq = r.query_sequence
            if qseq is None:
                continue
            qquals = r.query_qualities
            qname = r.query_name
            is_r1 = r.is_read1
            cig = r.cigartuples

            if cig and len(cig) == 1 and cig[0][0] == 0:
                # Fast path: ungapped match/mismatch alignment
                for idx in range(lo, hi):
                    pos = cand_list[idx]
                    qpos = pos - r_start
                    qbase = qseq[qpos]
                    rbase = reference_sequence[pos]
                    match = (qbase == rbase)
                    if (not match and _has_nearby_snv(
                            reference_sequence=reference_sequence,
                            query_sequence=qseq,
                            contig_pos=pos,
                            query_pos=qpos,
                            query_alignment_end=r.query_alignment_end,
                    )):
                        continue
                    qual = _base_quality(qquals, qpos)
                    col_dict = unfiltered[pos]
                    rd = col_dict.get(qname)
                    if rd is None:
                        col_dict[qname] = {is_r1: (match, qbase, qual)}
                    else:
                        rd[is_r1] = (match, qbase, qual)
            else:
                # General path: alignments with indels or soft/hard clips
                pos_to_qpos = {}
                for qpos_p, rpos_p in r.get_aligned_pairs(matches_only=True):
                    if r_start <= rpos_p < r_end:
                        pos_to_qpos[rpos_p] = qpos_p
                for idx in range(lo, hi):
                    pos = cand_list[idx]
                    qpos = pos_to_qpos.get(pos)
                    if qpos is None:
                        continue
                    qbase = qseq[qpos]
                    rbase = reference_sequence[pos]
                    match = (qbase == rbase)
                    if (not match and _has_nearby_snv(
                            reference_sequence=reference_sequence,
                            query_sequence=qseq,
                            contig_pos=pos,
                            query_pos=qpos,
                            query_alignment_end=r.query_alignment_end,
                    )):
                        continue
                    qual = _base_quality(qquals, qpos)
                    col_dict = unfiltered[pos]
                    rd = col_dict.get(qname)
                    if rd is None:
                        col_dict[qname] = {is_r1: (match, qbase, qual)}
                    else:
                        rd[is_r1] = (match, qbase, qual)
    finally:
        bamfile.close()

    for pos in cand_list:
        col_unfiltered = unfiltered[pos]
        if not col_unfiltered:
            continue
        ref_base = reference_sequence[pos]
        filtered_read_dict = _classify_column_reads(col_unfiltered, quality_cutoff)
        snv_dict, passing_snv_dict, total_coverage = find_multibase_positions(
            ref_base=ref_base,
            filtered_read_dict=filtered_read_dict,
            base_cutoff=base_cutoff,
            base_fraction_cutoff=base_fraction_cutoff,
        )
        if passing_snv_dict:
            actual_position = pos + 1
            if contig_name not in multibase_position_dict:
                multibase_position_dict[contig_name] = dict()
            multibase_position_dict[contig_name].update({actual_position: passing_snv_dict})
            to_write += position_details(
                actual_position=actual_position,
                passing_snv_dict=passing_snv_dict,
                contig_name=contig_name,
                ref_base=ref_base,
                total_coverage=total_coverage,
                base_cutoff=base_cutoff,
                error_perc=error_perc,
            )

    return multibase_position_dict, to_write


def _init_gene_worker(state):
    global _WORKER_STATE
    _WORKER_STATE = state


def _run_gene_worker(contig_name):
    s = _WORKER_STATE
    if s['fast_pileup']:
        return read_contig_fast(
            contig_name=contig_name,
            bamfile_name=s['bamfile_name'],
            reference_fasta=s['reference_fasta'],
            allele_records=s['allele_records'],
            quality_cutoff=s['quality_cutoff'],
            base_cutoff=s['base_cutoff'],
            base_fraction_cutoff=s['base_fraction_cutoff'],
            fasta=s['fasta'],
            error_cutoff=s['error_cutoff'],
            nanopore=s['nanopore'],
            max_depth=s['max_depth'],
        )
    return read_contig(
        contig_name=contig_name,
        bamfile_name=s['bamfile_name'],
        reference_fasta=s['reference_fasta'],
        allele_records=s['allele_records'],
        fastq_records=s['fastq_records'],
        quality_cutoff=s['quality_cutoff'],
        base_cutoff=s['base_cutoff'],
        base_fraction_cutoff=s['base_fraction_cutoff'],
        fasta=s['fasta'],
        error_cutoff=s['error_cutoff'],
        nanopore=s['nanopore'],
        max_depth=s['max_depth'],
    )


def find_rmlst_type(kma_report, rmlst_report):
    """
    Uses a report generated by KMA to determine what allele is present for each rMLST gene.
    :param kma_report: The .res report generated by KMA.
    :param rmlst_report: rMLST report file to write information to.
    :return: a sorted list of loci present, in format 'gene_allele'
    """
    genes_to_use = dict()
    score_dict = dict()
    gene_alleles = list()
    with open(kma_report) as tsvfile:
        reader = csv.DictReader(tsvfile, delimiter='\t')
        for row in reader:
            gene_allele = row['#Template']
            score = int(row['Score'])
            gene = gene_allele.split('_')[0]
            allele = gene_allele.split('_')[1]
            if gene not in score_dict:
                score_dict[gene] = score
                genes_to_use[gene] = allele
            else:
                if score > score_dict[gene]:
                    score_dict[gene] = score
                    genes_to_use[gene] = allele
    for gene in genes_to_use:
        gene_alleles.append(gene + '_' + genes_to_use[gene].replace(' ', ''))
    gene_alleles = sorted(gene_alleles)
    with open(rmlst_report, 'w') as f:
        f.write('Gene,Allele\n')
        for gene_allele in gene_alleles:
            gene = gene_allele.split('_')[0]
            allele = gene_allele.split('_')[1]
            f.write('{},{}\n'.format(gene, allele))
    return gene_alleles


def base_dict_to_string(base_dict):
    """
    Converts a dictionary to a string. {'C': 12, 'A':4} gets converted to C:12;A:4
    :param base_dict: Dictionary of bases and counts created by find_if_multibase
    :return: String representing that dictionary.
    """
    outstr = ''
    # First, sort base_dict so that major allele always comes first - makes output report nicer to look at.
    base_list = sorted(base_dict.items(), key=lambda kv: kv[1], reverse=True)
    for base in base_list:
        outstr += '{}:{};'.format(base[0], base[1])
    return outstr[:-1]


def find_total_sequence_length(fasta_file):
    """
    Totals up number of bases in a fasta file.
    :param fasta_file: Path to an uncompressed, fasta-formatted file.
    :return: Number of total bases in file, as an int.
    """
    total_length = 0
    for sequence in SeqIO.parse(fasta_file, 'fasta'):
        total_length += len(sequence.seq)
    return total_length


def estimate_percent_contamination(contamination_report_file):
    """
    Estimates the percent contamination of a sample (and standard deviation) from the per-cSNV read proportions.
    The estimate is the median of 100 * SNVCoverage / TotalCoverage across the cSNV sites in the sample's
    *_contamination.csv, with the sample standard deviation. These values are informational only and are not
    used to decide ContamStatus.
    :param contamination_report_file: File created by read_contig,
    :return: Median percent contamination and standard deviation as strings formatted to two decimals, or
    ('ND', 'ND') if the file is missing, unreadable, or has no usable rows.
    """
    # Initialise a list to store the percentage of SNVs out of the total bases
    contam_levels = list()
    try:
        with open(contamination_report_file) as csvfile:
            reader = csv.DictReader(csvfile)
            for row in reader:
                base_counts = int(row['SNVCoverage'])
                total_coverage = int(row['TotalCoverage'])
                if total_coverage > 0:
                    contam_levels.append(100.0 * base_counts / total_coverage)
    except (OSError, ValueError, TypeError, KeyError, csv.Error, UnicodeDecodeError):
        return 'ND', 'ND'
    if not contam_levels:
        return 'ND', 'ND'
    median_level = median(contam_levels)
    if len(contam_levels) >= 2:
        sd_level = stdev(contam_levels)
    else:
        sd_level = 0.0
    return '%.2f' % median_level, '%.2f' % sd_level


def load_fastq_records(gz, paired, forward):
    """
    Use SeqIO to load FASTQ records from file
    :param gz: Name and path of FASTQ file
    :param paired: Boolean of whether the reads are paired
    :param forward: Boolean of whether the current reads are in the forward direction
    :return: records: Dictionary of SeqIO parsed FASTQ records with consistent ID naming
    """
    # Initialise a dictionary to store the FASTQ records
    records = dict()
    # Iterate through the reads
    for record in SeqIO.parse(gz, 'fastq'):
        # Only update the naming scheme for paired reads
        if paired:
            if forward:
                # Don't worry if the record.id already has a /1
                if not record.id.endswith('/1'):
                    record.id = record.id + '/1'
            # Process reverse reads in a similar fashion to forward reads
            else:
                if not record.id.endswith('/2'):
                    record.id = record.id + '/2'
        else:
            pass
        records.update(SeqIO.to_dict([record]))
    return records


def index_databases(sample_database):
    """
    Index the database file with pysam and kma
    :param sample_database:
    """
    if not os.path.isfile(sample_database + '.fai'):  # Don't bother re-indexing, this only needs to happen once.
        try:
            pysam.faidx(sample_database)
        except pysam.utils.SamtoolsError:
            pass
    kma_database = sample_database.replace('.fasta', '') + '_kma'

    if not os.path.isfile(kma_database + '.name'):  # The .name is one of the files KMA creates when making a database.
        logging.info('Since this is the first time you are using this database, it needs to be indexed by KMA. '
                     'This might take a while')
        cmd = 'kma index -i {} -o {}'.format(sample_database, kma_database)  # NOTE: Need KMA >=1.2.0 for this to work.
        out = str()
        try:
            out, err = run_cmd(cmd)
        except subprocess.CalledProcessError as e:
            err = e
        log = sample_database + '_log.txt'
        write_to_logfile(log, out, err, cmd)


# noinspection PyUnresolvedReferences
def find_contamination(pair, output_folder, databases_folder, base_cutoff, forward_id='_R1', threads=1,
                       keep_files=False,
                       quality_cutoff=20, base_fraction_cutoff=0.05, cgmlst_db=None, xmx=None,
                       tmpdir=None, data_type='Illumina', use_rmlst=False, min_matching_hashes=40,
                       fasta=False, error_cutoff=1.0, debug=False,
                       fast_pileup=False, consensus_ref=False, max_depth=0, gene_workers=None):
    """
    This needs some documentation fairly badly, so here we go.
    :param pair: This has become a misnomer. If the input reads are actually paired, needs to be a list
    with the full filepath to forward reads at index 0 and full path to reverse reads at index 1.
    If reads are unpaired, should be a list of length 1 with the only entry being the full filepath to read set.
    :param output_folder: Folder where outputs (confindr log and report, and other stuff) will be stored.
    This will be created if it does not exist. (I think - should write a test that double checks this).
    :param databases_folder: Full path to folder where ConFindr's databases live. These files can be
    downloaded from figshare in .tar.gz format (https://ndownloader.figshare.com/files/11864267), and
    will be automatically downloaded if the script is run from the command line.
    :param forward_id: Identifier that marks reads as being in the forward direction for paired reads.
    Defaults to _R1
    :param threads: Number of threads to run analyses with. All parts of this pipeline scale pretty well,
    so more is better.
    :param keep_files: Boolean that says whether or not to keep temporary files.
    :param quality_cutoff: Integer of the phred score required to have a base count towards a multiallelic site.
    :param base_cutoff: Integer of number of bases needed to have a base be part of a multiallelic site.
    :param base_fraction_cutoff: Float of fraction of bases needed to have a base be part of a multiallelic site.
    If specified will be used in parallel with base_cutoff
    :param cgmlst_db: if None, we're using rMLST, if True, using some sort of custom cgMLST database. This requires some
    custom parameters.
    :param xmx: if None, BBTools will use auto memory detection. If string, BBTools will use what's specified as their
    memory request.
    :param tmpdir: if None, any genus-specifc databases that need to be created will be written to ConFindr DB location.
    :param data_type: Either Illumina or Nanopore, depending on what type your reads are. (STR)
    :param use_rmlst: If False, use cgderived data instead of rMLST where possible. If True, always use rMLST. (BOOL)
    :param min_matching_hashes: Minimum number of matching hashes in a MASH screen in order for a genus to be
    considered present in a sample. Default is 40
    :param fasta: Boolean on whether the samples are in FASTA format. Default is False
    :param error_cutoff: Float of the error cutoff value to use. Default is 1.0%
    :param debug: Run the find_contamination with multi-processing to allow easier debugging
    """
    if os.path.isfile(os.path.join(databases_folder, 'download_date.txt')):
        with open(os.path.join(databases_folder, 'download_date.txt')) as f:
            database_download_date = f.readline().rstrip()
    else:
        database_download_date = 'ND'
    log = os.path.join(output_folder, 'confindr_log.txt')
    if len(pair) == 2:
        sample_name = os.path.split(pair[0])[-1].split(forward_id)[0]
        paired = True
        logging.debug('Sample is paired. Sample name is {}'.format(sample_name))
    else:
        sample_name = os.path.split(pair[0])[-1].split('.')[0]
        paired = False
        logging.debug('Sample is unpaired. Sample name is {}'.format(sample_name))
    sample_tmp_dir = os.path.join(output_folder, sample_name)
    if not os.path.isdir(sample_tmp_dir):
        os.makedirs(sample_tmp_dir)

    logging.info('Checking for cross-species contamination...')
    if paired:
        genus = find_cross_contamination(databases_folder,
                                         reads=pair,
                                         sample_name=sample_name,
                                         tmpdir=sample_tmp_dir,
                                         log=log,
                                         threads=threads,
                                         min_matching_hashes=min_matching_hashes)
    else:
        genus = find_cross_contamination(databases_folder,
                                         reads=pair[0],
                                         sample_name=sample_name,
                                         tmpdir=sample_tmp_dir,
                                         log=log,
                                         threads=threads,
                                         min_matching_hashes=min_matching_hashes)
    # if len(genus.split(':')) > 1:
    #     write_output(output_report=os.path.join(output_folder, 'confindr_report.csv'),
    #                     sample_name=sample_name,
    #                     multi_positions=0,
    #                     genus=genus,
    #                     total_gene_length=0,
    #                     database_download_date=database_download_date)
    #     logging.info('Found cross-contamination! Skipping rest of analysis...\n')
    #     if keep_files is False:
    #         shutil.rmtree(sample_tmp_dir)
    #     return
    # Setup genus-specific databases, if necessary.
    if cgmlst_db is not None:
        # Sanity check that the DB specified is actually a file, otherwise, quit with appropriate error message.
        if not os.path.isfile(cgmlst_db):
            logging.error('ERROR: Specified cgMLST file ({}) does not exist. Please check the path and try again.'
                          .format(cgmlst_db))
            quit(code=1)
        sample_database = cgmlst_db
    else:
        db_folder = databases_folder
        if genus != 'ND':
            # Logic here is as follows: users can either have both rMLST databases, which cover all of bacteria,
            # cgmlst-derived databases, which cover only Escherichia, Salmonella, and Listeria (may add more at some
            # point), or they can have both. They can also set priority to either always use rMLST, or to use my
            # core-genome derived stuff and fall back on rMLST if they're trying to look at a genus I haven't created
            # a scheme for.
            #
            if len(genus.split(':')) > 1:
                predominant_genus = genus.split(':')[0]
            else:
                predominant_genus = genus
            # In the event rmlst databases have priority, always use them.
            if use_rmlst is True:
                sample_database = os.path.join(db_folder, '{}_db.fasta'.format(predominant_genus))
                if not os.path.isfile(sample_database):

                    if os.path.isfile(os.path.join(db_folder, 'gene_allele.txt')) and \
                            os.path.isfile(os.path.join(db_folder, 'rMLST_combined.fasta')):
                        logging.info('Setting up rMLST genus-specific database for genus {}...'
                                     .format(predominant_genus))
                        allele_list = find_genus_specific_allele_list(os.path.join(db_folder, 'gene_allele.txt'),
                                                                      predominant_genus)
                        if tmpdir:
                            logging.info('Using temporary directory for database creation: {}'.format(tmpdir))
                            if not os.path.isdir(tmpdir):
                                os.makedirs(tmpdir)
                            sample_database = os.path.join(tmpdir, '{}_db.fasta'.format(predominant_genus))
                            # Create the allele-specific database
                            setup_allelespecific_database(fasta_file=sample_database,
                                                          database_folder=db_folder,
                                                          allele_list=allele_list)
                        else:
                            setup_allelespecific_database(fasta_file=sample_database,
                                                        database_folder=db_folder,
                                                        allele_list=allele_list)
            else:
                # Check if a cgderived database is available. If not, try to use rMLST database.
                sample_database = os.path.join(db_folder, '{}_db_cgderived.fasta'.format(predominant_genus))
                if not os.path.isfile(sample_database):
                    sample_database = os.path.join(db_folder, '{}_db.fasta'.format(predominant_genus))
                    # Create genus specific database if it doesn't already exist and we have the necessary rMLST files.
                    if os.path.isfile(os.path.join(db_folder, 'rMLST_combined.fasta')) and \
                            os.path.isfile(os.path.join(db_folder, 'gene_allele.txt')) and not \
                            os.path.isfile(sample_database):
                        logging.info('Setting up core genome genus-specific database for genus {}...'
                                     .format(predominant_genus))
                        allele_list = find_genus_specific_allele_list(os.path.join(db_folder, 'gene_allele.txt'),
                                                                      predominant_genus)
                        if tmpdir:
                            logging.info('Using temporary directory for database creation: {}'.format(tmpdir))
                            if not os.path.isdir(tmpdir):
                                os.makedirs(tmpdir)
                            sample_database = os.path.join(tmpdir, '{}_db.fasta'.format(predominant_genus))
                            # Create the allele-specific database
                            setup_allelespecific_database(fasta_file=sample_database,
                                                          database_folder=db_folder,
                                                          allele_list=allele_list)
                        else:
                            setup_allelespecific_database(fasta_file=sample_database,
                                                        database_folder=db_folder,
                                                        allele_list=allele_list)

        else:
            sample_database = os.path.join(db_folder, 'rMLST_combined.fasta')

    # If a user has gotten to this point and they don't have any database available to do analysis because
    # they don't have rMLST downloaded and we don't have a cg-derived database available, boot them with a helpful
    # message.
    if not os.path.isfile(sample_database):
        write_output(output_report=os.path.join(output_folder, 'confindr_report.csv'),
                     sample_name=sample_name,
                     multi_positions=0,
                     genus=genus,
                     total_gene_length=0,
                     database_download_date=database_download_date)
        logging.info('Did not find databases for genus {genus}. You can download the rMLST database to get access to '
                     'all genera (see https://olc-bioinformatics.github.io/ConFindr/install/). Alternatively, if you '
                     'have a high-quality core-genome derived database for your genome of interest, we would be happy '
                     'to add it - open an issue at https://github.com/OLC-Bioinformatics/ConFindr/issues with the '
                     'title "Add genus-specific database: {genus}"\n'.format(genus=genus))
        if keep_files is False:
            shutil.rmtree(sample_tmp_dir)
        return

    # Extract rMLST reads and quality trim.
    logging.info('Extracting conserved core genes...')
    out, err, cmd = '', '', ''
    forward_bait = str()
    forward_trimmed = str()
    reverse_bait = str()
    reverse_trimmed = str()
    unpaired_bait = str()
    unpaired_trimmed = str()
    if paired:
        forward_bait = os.path.join(sample_tmp_dir, '{sn}_baited_R1.fastq.gz'.format(sn=sample_name))
        reverse_bait = forward_bait.replace('_R1', '_R2')
        if not os.path.isfile(forward_bait):
            if xmx is None:
                out, err, cmd = bbtools.bbduk_bait(reference=sample_database,
                                                   forward_in=pair[0],
                                                   reverse_in=pair[1],
                                                   forward_out=forward_bait,
                                                   reverse_out=reverse_bait,
                                                   threads=threads,
                                                   returncmd=True)
            else:
                out, err, cmd = bbtools.bbduk_bait(reference=sample_database,
                                                   forward_in=pair[0],
                                                   reverse_in=pair[1],
                                                   forward_out=forward_bait,
                                                   reverse_out=reverse_bait,
                                                   threads=threads,
                                                   Xmx=xmx,
                                                   returncmd=True)
    else:
        # Still name the file '_baited_trimmed' even if the file won't be trimmed
        if data_type == 'Nanopore' or fasta:
            unpaired_bait = os.path.join(sample_tmp_dir, '{sn}_baited_trimmed.fastq.gz'.format(sn=sample_name))
        else:
            unpaired_bait = os.path.join(sample_tmp_dir, '{sn}_baited.fastq.gz'.format(sn=sample_name))
        if not os.path.isfile(unpaired_bait):
            if xmx is None:
                out, err, cmd = bbtools.bbduk_bait(reference=sample_database,
                                                   forward_in=pair[0],
                                                   forward_out=unpaired_bait,
                                                   returncmd=True, threads=threads)
            else:
                out, err, cmd = bbtools.bbduk_bait(reference=sample_database,
                                                   forward_in=pair[0],
                                                   forward_out=unpaired_bait,
                                                   Xmx=xmx,
                                                   returncmd=True, threads=threads)
    if out:
        write_to_logfile(log, out, err, cmd)
    logging.info('Quality trimming...')
    out, err, cmd = '', '', ''
    if data_type == 'Illumina':
        if paired:
            forward_trimmed = os.path.join(sample_tmp_dir, '{sn}_baited_trimmed_R1.fastq.gz'.format(sn=sample_name))
            reverse_trimmed = forward_trimmed.replace('_R1', '_R2')
            if not os.path.isfile(forward_trimmed):
                if xmx is None:
                    out, err, cmd = bbtools.bbduk_trim(forward_in=forward_bait,
                                                       reverse_in=reverse_bait,
                                                       forward_out=forward_trimmed,
                                                       reverse_out=reverse_trimmed,
                                                       threads=str(threads), returncmd=True)
                else:
                    out, err, cmd = bbtools.bbduk_trim(forward_in=forward_bait,
                                                       reverse_in=reverse_bait,
                                                       forward_out=forward_trimmed,
                                                       reverse_out=reverse_trimmed,
                                                       Xmx=xmx,
                                                       threads=str(threads),
                                                       returncmd=True)

            if fast_pileup:
                fastq_records = None
            else:
                with gzip.open(forward_trimmed, 'rt') as gz:
                    fastq_records = load_fastq_records(gz=gz,
                                                       paired=True,
                                                       forward=True)
                with gzip.open(reverse_trimmed, 'rt') as gz:
                    # fastq_records.update(SeqIO.to_dict(SeqIO.parse(gz, 'fastq')))
                    fastq_records.update(load_fastq_records(gz=gz,
                                                            paired=True,
                                                            forward=False))

        else:
            unpaired_trimmed = os.path.join(sample_tmp_dir, '{sn}_baited_trimmed.fastq.gz'.format(sn=sample_name))

            if not fasta:
                if not os.path.isfile(unpaired_trimmed):
                    if xmx is None:
                        out, err, cmd = bbtools.bbduk_trim(forward_in=unpaired_bait,
                                                           forward_out=unpaired_trimmed,
                                                           returncmd=True,
                                                           threads=threads)
                    else:
                        out, err, cmd = bbtools.bbduk_trim(forward_in=unpaired_bait,
                                                           forward_out=unpaired_trimmed,
                                                           returncmd=True,
                                                           threads=threads,
                                                           Xmx=xmx)
                with gzip.open(unpaired_trimmed, 'rt') as gz:
                    # fastq_records = SeqIO.to_dict(SeqIO.parse(gz, 'fastq'))
                    fastq_records = load_fastq_records(gz=gz,
                                                       paired=False,
                                                       forward=True)
            else:
                # '''unpaired_bait'''
                with gzip.open(unpaired_bait, 'rt') as gz:
                    # fastq_records = SeqIO.to_dict(SeqIO.parse(gz, 'fastq'))
                    fastq_records = load_fastq_records(gz=gz,
                                                       paired=False,
                                                       forward=True)
        write_to_logfile(log, out, err, cmd)
    else:
        if paired:
            with gzip.open(forward_bait, 'rt') as gz:
                # fastq_records = SeqIO.to_dict(SeqIO.parse(gz, 'fastq'))
                fastq_records = load_fastq_records(gz=gz,
                                                   paired=True,
                                                   forward=True)
            with gzip.open(reverse_bait, 'rt') as gz:
                # fastq_records.update(SeqIO.to_dict(SeqIO.parse(gz, 'fastq')))
                fastq_records.update(load_fastq_records(gz=gz,
                                                        paired=True,
                                                        forward=False))
        else:
            with gzip.open(unpaired_bait, 'rt') as gz:
                # fastq_records = SeqIO.to_dict(SeqIO.parse(gz, 'fastq'))
                fastq_records = load_fastq_records(gz=gz,
                                                   paired=False,
                                                   forward=True)
    logging.info('Detecting contamination...')
    # Now do mapping in two steps - first, map reads back to database with ambiguous reads matching all - this
    # will be used to get a count of number of reads aligned to each gene/allele so we can create a custom rmlst file
    # with only the most likely allele for each gene.
    kma_report = os.path.join(sample_tmp_dir, '{sn}_kma'.format(sn=sample_name))
    # if not os.path.isfile(sample_database + '.fai'):  # Don't bother re-indexing, this only needs to happen once.
    #     pysam.faidx(sample_database)
    kma_database = sample_database.replace('.fasta', '') + '_kma'
    #
    # if not os.path.isfile(kma_database + '.name'):  # The .name is one of the files KMA creates when making a database
    #     logging.info('Since this is the first time you are using this database, it needs to be indexed by KMA. '
    #                  'This might take a while')
    #     cmd = 'kma index -i {} -o {}'.format(sample_database, kma_database)  # NOTE: Need KMA >=1.2.0 for this to work
    #     out, err = run_cmd(cmd)
    #     write_to_logfile(log, out, err, cmd)
    index_databases(sample_database=sample_database)
    # Run KMA.
    if paired:
        if not os.path.isfile(kma_report + '.res'):
            cmd = 'kma -ipe {forward_in} {reverse_in} -t_db {kma_database} -o {kma_report} ' \
                  '-t {threads}'.format(forward_in=forward_trimmed,
                                        reverse_in=reverse_trimmed,
                                        kma_database=kma_database,
                                        kma_report=kma_report,
                                        threads=threads)
            out, err = run_cmd(cmd)
            write_to_logfile(log, out, err, cmd)
    else:
        if not os.path.isfile(kma_report + '.res'):
            if data_type == 'Illumina':
                # Use the FASTA file (rather than the reads) as the input
                if fasta:
                    cmd = 'kma -i {input_reads} -t_db {kma_database} -mem_mode -ID 100 -ConClave 2 -ex_mode ' \
                          '-o {kma_report} -t {threads}' \
                        .format(input_reads=pair[0],
                                kma_database=kma_database,
                                kma_report=kma_report,
                                threads=threads)
                else:
                    cmd = 'kma -i {input_reads} -t_db {kma_database} -o {kma_report} ' \
                          '-t {threads}'.format(input_reads=unpaired_trimmed,
                                                kma_database=kma_database,
                                                kma_report=kma_report,
                                                threads=threads)
            else:
                # Recommended Nanopore settings from KMA repo: https://bitbucket.org/genomicepidemiology/kma
                cmd = 'kma -i {input_reads} -t_db {kma_database} -o {kma_report} -mem_mode -mp 20 -mrs 0.0 -bcNano ' \
                      '-t {threads}'.format(input_reads=unpaired_bait,
                                            kma_database=kma_database,
                                            kma_report=kma_report,
                                            threads=threads)
            out, err = run_cmd(cmd)
            write_to_logfile(log, out, err, cmd)

    rmlst_report = os.path.join(output_folder, sample_name + '_alleles.csv')
    gene_alleles = find_rmlst_type(kma_report=kma_report + '.res',
                                   rmlst_report=rmlst_report)

    rmlst_fasta, outbam, sorted_bam = _reference_cache_paths(
        sample_tmp_dir=sample_tmp_dir,
        sample_name=sample_name,
        consensus_ref=consensus_ref,
    )
    if not os.path.isfile(rmlst_fasta):
        if consensus_ref and os.path.isfile(kma_report + '.fsa'):
            kma_consensus = {}
            for rec in SeqIO.parse(kma_report + '.fsa', 'fasta'):
                if rec.id in gene_alleles:
                    kma_consensus[rec.id] = str(rec.seq).replace('-', '').upper()
            written_ids = set()
            with open(rmlst_fasta, 'w') as f:
                for contig_id in gene_alleles:
                    if contig_id in kma_consensus and len(kma_consensus[contig_id]) > 0:
                        f.write('>{}\n{}\n'.format(contig_id, kma_consensus[contig_id]))
                        written_ids.add(contig_id)
                missing = set(gene_alleles) - written_ids
                if missing:
                    for contig in SeqIO.parse(sample_database, 'fasta'):
                        if contig.id in missing:
                            SeqIO.write(contig, f, 'fasta')
        else:
            with open(rmlst_fasta, 'w') as f:
                for contig in SeqIO.parse(sample_database, 'fasta'):
                    if contig.id in gene_alleles:
                        SeqIO.write(contig, f, 'fasta')
    rmlst_gene_length = find_total_sequence_length(rmlst_fasta)
    logging.debug('Total gene length is {}'.format(rmlst_gene_length))
    pysam_pass = True
    # Second step of mapping - Do a mapping of our baited reads against a fasta file that has only one allele per
    # rMLST gene.
    try:
        if not os.path.isfile(rmlst_fasta + '.fai'):
            pysam.faidx(rmlst_fasta)
        outsam = outbam.replace('.bam', '.sam')
        if not os.path.isfile(sorted_bam):
            if paired:
                cmd = 'bbmap.sh ref={ref} in={forward_in} in2={reverse_in} out={outbam} threads={threads} mdtag ' \
                      'nodisk'.format(ref=rmlst_fasta,
                                      forward_in=forward_trimmed,
                                      reverse_in=reverse_trimmed,
                                      outbam=outbam,
                                      threads=threads)
                if cgmlst_db is not None:
                    # Lots of core genes seem to have relatives within a genome that are at ~70% identity. This means
                    # that reads that shouldn't map do, and cause false positives. Adding in this sub-filter means that
                    # reads can only have one mismatch, so they have to be from the right gene for this to work.
                    cmd += ' subfilter=1'
                if xmx:
                    cmd += ' -Xmx{}'.format(xmx)
                out, err = run_cmd(cmd)
                write_to_logfile(log, out, err, cmd)
            else:
                #
                if data_type == 'Illumina' and not fasta:
                    cmd = 'bbmap.sh ref={ref} in={forward_in} out={outbam} threads={threads} mdtag ' \
                          'nodisk'.format(ref=rmlst_fasta,
                                          forward_in=unpaired_trimmed,
                                          outbam=outbam,
                                          threads=threads)
                    if cgmlst_db is not None:
                        # Core genes can have relatives within a genome that are at ~70 percent identity. This means
                        # that reads that shouldn't map do, and cause false positives. Adding in this sub-filter means
                        # reads can only have one mismatch, so they have to be from the right gene for this to work.
                        cmd += ' subfilter=1'
                    if xmx:
                        cmd += ' -Xmx{}'.format(xmx)
                    out, err = run_cmd(cmd)
                    write_to_logfile(log, out, err, cmd)
                else:
                    if fasta:
                        ax = 'asm5'
                        # ax = 'sr'
                    # If Nanopore FASTQ:
                    else:
                        ax = 'map-ont'
                    # '> {outsam}'
                    cmd = 'minimap2 --MD -t {threads} -ax {ax} {ref} {reads}' \
                        .format(ax=ax,
                                ref=rmlst_fasta,
                                reads=unpaired_bait,
                                outsam=outsam,
                                threads=threads)
                    # ' | samtools rmdup - -S -' \
                    cmd += ' | samtools view -@ {threads} -h -bT {abs_ref_link} -' \
                           ' | samtools sort - -@ {threads} -o {sorted_bam}' \
                        .format(threads=threads,
                                abs_ref_link=rmlst_fasta,
                                sorted_bam=sorted_bam)
                    out, err = run_cmd(cmd)
                    write_to_logfile(log, out, err, cmd)

        if not os.path.isfile(sorted_bam):
            # noinspection PyUnresolvedReferences
            pysam.sort('-o', sorted_bam, outbam)
        if not os.path.isfile(sorted_bam + '.bai'):
            pysam.index(sorted_bam)
        # Now find number of multi-positions for each rMLST gene/allele combination
        multi_positions = 0

        # Run the BAM parsing across genes.
        nanopore = True if data_type == 'Nanopore' else False
        allele_records = SeqIO.to_dict(SeqIO.parse(rmlst_fasta, 'fasta'))
        multibase_dict_list = list()
        report_write_list = list()

        use_new_worker = (gene_workers is not None) or fast_pileup or (max_depth and max_depth > 0)
        if use_new_worker:
            n_workers = gene_workers if gene_workers is not None else threads
            worker_state = {
                'fast_pileup': fast_pileup,
                'bamfile_name': sorted_bam,
                'reference_fasta': rmlst_fasta,
                'allele_records': allele_records,
                'fastq_records': fastq_records,
                'quality_cutoff': quality_cutoff,
                'base_cutoff': base_cutoff,
                'base_fraction_cutoff': base_fraction_cutoff,
                'fasta': fasta,
                'error_cutoff': error_cutoff,
                'nanopore': nanopore,
                'max_depth': max_depth or 0,
            }
            if debug == 'debug' or n_workers <= 1 or len(gene_alleles) <= 1:
                _init_gene_worker(worker_state)
                for gene in gene_alleles:
                    multibase_dict, report_write = _run_gene_worker(gene)
                    multibase_dict_list.append(multibase_dict)
                    report_write_list.append(report_write)
            else:
                p = multiprocessing.Pool(processes=n_workers,
                                         initializer=_init_gene_worker,
                                         initargs=(worker_state,))
                try:
                    for multibase_dict, report_write in p.map(_run_gene_worker, gene_alleles, chunksize=1):
                        multibase_dict_list.append(multibase_dict)
                        report_write_list.append(report_write)
                finally:
                    p.close()
                    p.join()
        else:
            p = multiprocessing.Pool(processes=threads)
            nanopore_list = [nanopore] * len(gene_alleles)
            bamfile_list = [sorted_bam] * len(gene_alleles)
            reference_fasta_list = [rmlst_fasta] * len(gene_alleles)
            fasta_list = [fasta] * len(gene_alleles)
            quality_cutoff_list = [quality_cutoff] * len(gene_alleles)
            base_cutoff_list = [base_cutoff] * len(gene_alleles)
            base_fraction_list = [base_fraction_cutoff] * len(gene_alleles)
            records_list = [allele_records] * len(gene_alleles)
            fastq_records_list = [fastq_records] * len(gene_alleles)
            error_cutoff_list = [error_cutoff] * len(gene_alleles)
            if debug == 'debug':
                for i, gene in enumerate(gene_alleles):
                    multibase_dict, report_write = read_contig(
                        contig_name=gene,
                        bamfile_name=bamfile_list[i],
                        reference_fasta=reference_fasta_list[i],
                        allele_records=records_list[i],
                        fastq_records=fastq_records_list[i],
                        quality_cutoff=quality_cutoff_list[i],
                        base_cutoff=base_cutoff_list[i],
                        base_fraction_cutoff=base_fraction_list[i],
                        fasta=fasta_list[i],
                        nanopore=nanopore_list[i],
                        error_cutoff=error_cutoff_list[i])
                    multibase_dict_list.append(multibase_dict)
                    report_write_list.append(report_write)
            else:
                for multibase_dict, report_write in p.starmap(read_contig,
                                                              zip(gene_alleles,
                                                                  bamfile_list,
                                                                  reference_fasta_list,
                                                                  records_list,
                                                                  fastq_records_list,
                                                                  quality_cutoff_list,
                                                                  base_cutoff_list,
                                                                  base_fraction_list,
                                                                  fasta_list,
                                                                  error_cutoff_list,
                                                                  nanopore_list),
                                                              chunksize=1):
                    multibase_dict_list.append(multibase_dict)
                    report_write_list.append(report_write)
                p.close()
                p.join()
    except SamtoolsError:
        pysam_pass = False
        multi_positions = 0
        multibase_dict_list = list()
        report_write_list = list()
    # Write out report info.
    report_file = os.path.join(output_folder, sample_name + '_contamination.csv')
    with open(report_file, 'w') as r:
        r.write('Gene,Position,RefBase,CongruentSNVs,TotalSNVs,ForwardSNVs,ReverseSNVs,SNVCoverage,TotalCoverage,'
                'BaseCutoff,ErrorPercent\n')
        for item in report_write_list:
            for contamination_info in item:
                r.write(contamination_info)
    # Total up the number of multibase positions.
    for multibase_position_dict in multibase_dict_list:
        multi_positions += sum([len(snp_positions) for snp_positions in multibase_position_dict.values()])
    if cgmlst_db is None:
        snp_cutoff = max(1, math.ceil(rmlst_gene_length / 10000))
    elif fasta:
        snp_cutoff = 1
    else:
        snp_cutoff = 10

    logging.info('Done! Number of contaminating SNVs found: {}\n'.format(multi_positions))
    # Informational only: median and SD of the per-cSNV contamination percentages. Not used for ContamStatus.
    median_contam_percent, contam_percent_sd = estimate_percent_contamination(report_file)
    write_output(output_report=os.path.join(output_folder, 'confindr_report.csv'),
                 sample_name=sample_name,
                 multi_positions=multi_positions,
                 genus=genus,
                 total_gene_length=rmlst_gene_length,
                 snp_cutoff=snp_cutoff,
                 database_download_date=database_download_date,
                 pysam_pass=pysam_pass,
                 median_contam_percent=median_contam_percent,
                 contam_percent_sd=contam_percent_sd)
    if keep_files is False:
        shutil.rmtree(sample_tmp_dir)


def write_output(output_report, sample_name, multi_positions, genus, total_gene_length,
                 database_download_date, snp_cutoff=3, pysam_pass=True,
                 median_contam_percent='ND', contam_percent_sd='ND'):
    """
    Function that writes the output generated by ConFindr to a report file. Appends to a file that already exists,
    or creates the file if it doesn't already exist.
    :param output_report: Path to CSV output report file. Should have headers SampleName,Genus,NumContamSNVs, and
    ContamStatus, in that order.
    :param sample_name: string - name of sample
    :param multi_positions: integer - number of positions that were found to have more than one base present.
    :param genus: string - The genus of your sample
    :param total_gene_length: integer - number of bases examined to make a contamination call.
    :param database_download_date:
    :param snp_cutoff: Number of cSNVs to use to call a sample contaminated. Default 3. (INT)
    :param pysam_pass: Boolean of whether pysam encountered an error
    :param median_contam_percent: Informational median of the per-cSNV contamination percentages, or 'ND'.
    :param contam_percent_sd: Informational standard deviation of the per-cSNV contamination percentages, or 'ND'.
    """
    header = [
        'Sample', 'Genus', 'NumContamSNVs', 'ContamStatus',
        'MedianContamPercent', 'ContamPercentSD', 'BasesExamined',
        'DatabaseDownloadDate',
    ]
    legacy_header = [
        'Sample', 'Genus', 'NumContamSNVs', 'ContamStatus',
        'BasesExamined', 'DatabaseDownloadDate',
    ]

    # If the report file hasn't been created, make it, with appropriate header.
    if not os.path.isfile(output_report):
        with open(output_report, 'w', newline='', encoding='utf-8') as f:
            csv.writer(f).writerow(header)
    else:
        with open(output_report, newline='', encoding='utf-8-sig') as f:
            rows = list(csv.reader(f))
        if not rows or rows[0] not in (header, legacy_header):
            raise ValueError(
                'Unsupported report header in {}. Expected the current or '
                'legacy ConFindr report format.'.format(output_report)
            )
        expected_data_columns = (
            (len(legacy_header), len(header))
            if rows[0] == legacy_header else (len(header),)
        )
        for line_number, row in enumerate(rows[1:], start=2):
            if len(row) not in expected_data_columns:
                raise ValueError(
                    'Invalid report row {} in {}: expected {} columns, '
                    'found {}.'.format(
                        line_number,
                        output_report,
                        ' or '.join(map(str, expected_data_columns)),
                        len(row),
                    )
                )

        if rows[0] == legacy_header:
            temp_path = None
            try:
                with tempfile.NamedTemporaryFile(
                    mode='w',
                    newline='',
                    encoding='utf-8',
                    dir=os.path.dirname(os.path.abspath(output_report)),
                    delete=False,
                ) as temp_file:
                    temp_path = temp_file.name
                    writer = csv.writer(temp_file)
                    writer.writerow(header)
                    for row in rows[1:]:
                        if len(row) == len(legacy_header):
                            row = row[:4] + ['ND', 'ND'] + row[4:]
                        writer.writerow(row)
                os.chmod(
                    temp_path,
                    stat.S_IMODE(os.stat(output_report).st_mode),
                )
                os.replace(temp_path, output_report)
            finally:
                if temp_path and os.path.exists(temp_path):
                    os.unlink(temp_path)
    if pysam_pass:
        if multi_positions >= snp_cutoff or len(genus.split(':')) > 1:
            contaminated = True
        else:
            contaminated = False
    else:
        contaminated = 'Pysam SamtoolsError'
        multi_positions = 'ND'
    with open(output_report, 'a+', newline='', encoding='utf-8') as f:
        writer = csv.writer(f)
        writer.writerow([
            sample_name,
            genus,
            multi_positions,
            contaminated,
            median_contam_percent,
            contam_percent_sd,
            total_gene_length,
            database_download_date,
        ])


def check_for_databases_and_download(database_location):
    # Check for the files necessary - should have rMLST_combined.fasta, gene_allele.txt, profiles.txt, and refseq.msh
    necessary_files = ['Escherichia_db_cgderived.fasta', 'Listeria_db_cgderived.fasta',
                       'Salmonella_db_cgderived.fasta', 'refseq.msh']
    optional_files = ['rMLST_combined.fasta', 'gene_allele.txt', 'profiles.txt']
    all_files_present = True
    for necessary_file in necessary_files:
        if not os.path.isfile(os.path.join(database_location, necessary_file)):
            logging.warning('Could not find {}'.format(necessary_file))
            all_files_present = False

    if not all_files_present:
        logging.warning('Databases not present - downloading basic databases now...')
        if not os.path.isdir(database_location):
            os.makedirs(database_location)
        download_mash_sketch(database_location)
        download_cgmlst_derived_data(database_location)

    optional_files_present = True
    for optional_file in optional_files:
        if not os.path.isfile(os.path.join(database_location, optional_file)):
            optional_files_present = False
    if not optional_files_present:
        logging.warning('Did not find rMLST databases, if you want to use ConFindr on genera other than Listeria, '
                        'Salmonella, and Escherichia, you\'ll need to download them. Instructions are available at '
                        'https://olc-bioinformatics.github.io/ConFindr/install/#downloading-confindr-databases\n')


def check_valid_base_fraction(base_fraction):
    """
    Checks that base fraction specified is either None, and therefore won't be used, or is between 0 and 1.
    :param base_fraction: Base fraction, which should be either None or a float.
    :return: True if base fraction is valid, False if not.
    """
    if base_fraction is None:
        return True
    if 0 <= base_fraction <= 1:
        return True
    else:
        return False


def check_acceptable_xmx(xmx_string):
    """
    BBTools can have their memory set manually. This will check that the memory setting is actually valid
    :param xmx_string: The users requested XMX, as a string.
    :return: True if the Xmx string will be accepted by BBTools, otherwise false.
    """
    acceptable_xmx = True
    acceptable_suffixes = ['K', 'M', 'G']
    if xmx_string[-1].upper() not in acceptable_suffixes:
        acceptable_xmx = False
        logging.error('ERROR: Memory must be specified as K (kilobytes), M (megabytes), or G (gigabytes). '
                      'Your specified suffix was {}.'.format(xmx_string[-1]))
    if '.' in xmx_string:
        acceptable_xmx = False
        logging.error('ERROR: Xmx strings must be integers, floating point numbers are not accepted.')
    if not str.isdigit(xmx_string[:-1]):
        acceptable_xmx = False
        logging.error('ERROR: The amount of memory requested was not an integer.')
    return acceptable_xmx


def get_version():
    try:
        return 'ConFindr {}'.format(distribution_version('confindr'))
    except PackageNotFoundError:
        return 'ConFindr (Unknown version)'
