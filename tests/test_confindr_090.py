import csv
import logging
import math
import os
import subprocess
import sys
import textwrap
import pysam
import pytest
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from confindr_src import methods as M

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RC = str.maketrans('ACGTN', 'TGCAN')


def test_run_cmd_logs_heartbeat_while_process_runs(monkeypatch, caplog):
    class SlowProcess:
        returncode = 0

        def __init__(self):
            self.calls = 0

        def communicate(self, timeout=None):
            assert timeout == 60
            self.calls += 1
            if self.calls == 1:
                raise subprocess.TimeoutExpired('slow-tool', timeout)
            return b'output\n', b''

    process = SlowProcess()
    monkeypatch.setattr(M.subprocess, 'Popen', lambda *args, **kwargs: process)
    caplog.set_level(logging.INFO)

    assert M.run_cmd('slow-tool --flag') == ('output\n', '')
    assert process.calls == 2
    assert 'External command slow-tool is still running after 60 seconds.' in caplog.text


def old_reference_dependent_calls(sites):
    """Test-only reconstruction of which recorded columns 0.8.2 counted."""
    result = set()
    for name, (ref, cats) in sites.items():
        counts = {}
        for cat, bases in cats.items():
            if 'filtered' not in cat:
                for base, n in bases.items():
                    counts[base] = counts.get(base, 0) + n
        total = sum(counts.values())
        if any(base != ref and n >= 3 and n / total >= 0.05
               for base, n in counts.items()):
            result.add(name)
    return result


def column(ref, counts):
    cats = {'congruent_ref': {}, 'forward_SNV_reverse_UM_QF': {}}
    for base, n in counts.items():
        cats['congruent_ref' if base == ref else 'forward_SNV_reverse_UM_QF'][base] = n
    return ref, cats


def test_only_fixed_differences_are_removed():
    sites = {
        'fixed': column('T', {'A': 45}),
        'fixed_with_noise': column('T', {'A': 28, 'T': 2}),
        'mixed': column('C', {'C': 19, 'T': 4}),
        'alternative_majority': column('C', {'C': 4, 'T': 19}),
        'two_alternatives': column('C', {'A': 10, 'G': 10}),
        'low_fraction': column('C', {'C': 98, 'T': 3}),
    }
    # 3/101 is below 5%; use an exact boundary too.
    sites['boundary'] = column('C', {'C': 57, 'T': 3})
    current = {name for name, (ref, cats) in sites.items()
               if M.find_multibase_positions(ref, cats, 3, 0.05)[1]}
    old = old_reference_dependent_calls(sites)
    assert old == {'fixed', 'fixed_with_noise', 'mixed', 'alternative_majority',
                   'two_alternatives', 'boundary'}
    assert current == {'mixed', 'alternative_majority', 'two_alternatives', 'boundary'}
    assert old - current == {'fixed', 'fixed_with_noise'}


@pytest.mark.parametrize('ref', list('ACGT'))
def test_reference_category_is_counted(ref):
    alt = next(b for b in 'ACGT' if b != ref)
    cats = {
        'congruent_ref': {ref: 2},
        'forward_ref_reverse_UM_QF': {ref: 1},
        'reverse_SNV_forward_UM_QF': {alt: 3},
        'reverse_quality_filtered': {ref: 100},
    }
    _, passed, total = M.find_multibase_positions(ref, cats, 3, 0.05)
    assert passed
    assert total == 6


def make_inputs(tmp_path, clustered_mismatches=False):
    # Acyclic-looking deterministic sequence; vary positions to avoid repeats.
    pattern = 'ACGGTTGACATGCTAGCATTCGGAATCGATCGTAGCTAGGCTAACGTTGCA'
    reference = (pattern * 2)[:90]
    fixed_pos, mixed_pos = 30, 60
    fixed_alt = next(b for b in 'ACGT' if b != reference[fixed_pos])
    mixed_alt = next(b for b in 'ACGT' if b != reference[mixed_pos])
    fasta = str(tmp_path / 'ref.fasta')
    with open(fasta, 'w') as f:
        f.write('>gene_1\n' + reference + '\n')
    pysam.faidx(fasta)
    bam = str(tmp_path / 'reads.bam')
    records = {}
    header = {'HD': {'VN': '1.0', 'SO': 'coordinate'},
              'SQ': [{'SN': 'gene_1', 'LN': len(reference)}]}
    with pysam.AlignmentFile(bam, 'wb', header=header) as out:
        for i in range(20):
            seq = list(reference)
            seq[fixed_pos] = fixed_alt
            if clustered_mismatches:
                seq[fixed_pos + 2] = next(
                    b for b in 'ACGT' if b != reference[fixed_pos + 2]
                )
            if i < 4:
                seq[mixed_pos] = mixed_alt
            oriented = ''.join(seq)
            reverse = i >= 10
            quals = [38] * len(oriented)
            if clustered_mismatches:
                quals[fixed_pos] = 20
                quals[fixed_pos + 2] = 20
            a = pysam.AlignedSegment()
            a.query_name = 'read%d' % i
            a.query_sequence = oriented
            a.flag = 16 if reverse else 0
            a.reference_id = 0
            a.reference_start = 0
            a.mapping_quality = 60
            a.cigar = [(0, len(oriented))]
            a.query_qualities = quals
            out.write(a)
            fastq_seq = oriented.translate(RC)[::-1] if reverse else oriented
            fastq_q = quals[::-1] if reverse else list(quals)
            records[a.query_name] = None
            rec = SeqRecord(Seq(fastq_seq), id=a.query_name)
            rec.letter_annotations['phred_quality'] = fastq_q
            # The reader looks up /2 for reads that are not marked as read 1.
            records[a.query_name + '/2'] = rec
    pysam.index(bam)
    alleles = {'gene_1': SeqRecord(Seq(reference), id='gene_1')}
    return fasta, bam, alleles, records, fixed_pos + 1, mixed_pos + 1


def positions(text):
    return {int(line.split(',')[1]) for line in (text or '').splitlines() if line}


@pytest.mark.parametrize('path', ['python', 'fast'])
def test_both_pileups_always_require_two_alleles(tmp_path, path):
    fasta, bam, alleles, records, fixed, mixed = make_inputs(tmp_path)
    if path == 'python':
        _, out = M.read_contig('gene_1', bam, fasta, alleles, records,
                               quality_cutoff=20, base_cutoff=3, base_fraction_cutoff=0.05)
    else:
        _, out = M.read_contig_fast('gene_1', bam, fasta, alleles,
                                    quality_cutoff=20, base_cutoff=3, base_fraction_cutoff=0.05)
    assert fixed not in positions(out)
    assert positions(out) == {mixed}


def test_reverse_strand_uses_quality_of_aligned_base(tmp_path):
    from types import SimpleNamespace
    fasta, bam, alleles, records, _, _ = make_inputs(tmp_path)
    with pysam.AlignmentFile(bam, 'rb') as f:
        reverse = [r for r in f if r.is_reverse][0]
    rec = records[reverse.query_name + '/2']
    q = [11] * len(rec)
    q[len(rec) - 1 - 12] = 37
    rec.letter_annotations['phred_quality'] = q
    pr = SimpleNamespace(alignment=reverse, query_position=12)
    col = SimpleNamespace(pileups=[pr], pos=12, reference_name='gene_1')
    _, qualities = M.characterise_read(col, str(alleles['gene_1'].seq), records, 20)
    assert qualities == [37]
    assert M._base_quality(None, 0) == 40
    assert M._base_quality([5, 10, 30], 2) == 30


def test_consensus_reference_uses_separate_mapping_cache(tmp_path):
    default_paths = M._reference_cache_paths(
        str(tmp_path),
        'sample',
        consensus_ref=False,
    )
    consensus_paths = M._reference_cache_paths(
        str(tmp_path),
        'sample',
        consensus_ref=True,
    )

    assert default_paths == (
        str(tmp_path / 'sample_alleles.fasta'),
        str(tmp_path / 'sample_contamination.bam'),
        str(tmp_path / 'sample_contamination_sorted.bam'),
    )
    assert consensus_paths == (
        str(tmp_path / 'sample_consensus_alleles.fasta'),
        str(tmp_path / 'sample_consensus_contamination.bam'),
        str(tmp_path / 'sample_consensus_contamination_sorted.bam'),
    )
    assert set(default_paths).isdisjoint(consensus_paths)


def test_low_quality_reverse_mismatch_is_filtered(tmp_path):
    fasta, bam, alleles, records, fixed, mixed = make_inputs(tmp_path)
    # Make all reverse reads carry low quality at their sequencing-order position
    # corresponding to the mixed site, and make forward mixed reads low quality too.
    with pysam.AlignmentFile(bam, 'rb') as f:
        for r in f:
            rec = records[r.query_name + '/2']
            q = list(rec.letter_annotations['phred_quality'])
            p = mixed - 1
            if r.is_reverse:
                p = len(q) - 1 - p
            q[p] = 5
            rec.letter_annotations['phred_quality'] = q
    _, out = M.read_contig('gene_1', bam, fasta, alleles, records,
                           quality_cutoff=20, base_cutoff=3, base_fraction_cutoff=0.05)
    assert positions(out) == set()


def test_adaptive_cutoff_is_bounded_and_uses_mean_error():
    k, _ = M.determine_cutoff([40] * 4000, 'A' * 400, 3, 1.0)
    assert k == 3
    k, _ = M.determine_cutoff([20] * 40000, 'A' * 400, 2, 1.0)
    assert 4 <= k <= 20
    k, _ = M._bounded_base_cutoff(0.5, 1000, 1000, 3, 1.0)
    assert k == 20
    k, _ = M.determine_cutoff([40] * 4000, 'A' * 400, 25, 1.0)
    assert k == 25
    mixed = [20] * 2000 + [40] * 2000
    p = sum(10 ** (-q / 10.0) for q in mixed) / len(mixed)
    assert M.determine_cutoff(mixed, 'A' * 100, 2, 1.0) == M._bounded_base_cutoff(p, 40, 100, 2, 1.0)


def test_fast_pileup_cutoff_excludes_clustered_mismatches(monkeypatch, tmp_path):
    fasta, bam, alleles, records, _, _ = make_inputs(
        tmp_path,
        clustered_mismatches=True,
    )
    cutoff_inputs = []
    original = M._bounded_base_cutoff

    def record_cutoff_inputs(mean_error_prob, depth, ref_len, base_cutoff,
                             error_cutoff=1.0, cap=20):
        cutoff_inputs.append((mean_error_prob, depth, ref_len))
        return original(
            mean_error_prob,
            depth,
            ref_len,
            base_cutoff,
            error_cutoff=error_cutoff,
            cap=cap,
        )

    monkeypatch.setattr(M, '_bounded_base_cutoff', record_cutoff_inputs)
    M.read_contig(
        'gene_1',
        bam,
        fasta,
        alleles,
        records,
        quality_cutoff=20,
        base_cutoff=2,
        base_fraction_cutoff=0.05,
    )
    M.read_contig_fast(
        'gene_1',
        bam,
        fasta,
        alleles,
        quality_cutoff=20,
        base_cutoff=2,
        base_fraction_cutoff=0.05,
    )

    assert len(cutoff_inputs) == 2
    assert cutoff_inputs[0] == pytest.approx(cutoff_inputs[1])


def test_congruent_reporting_and_count_only_filter():
    cats = {'congruent_SNV': {'A': 2, 'C': 2}, 'forward_SNV_reverse_UM_QF': {'A': 1},
            'congruent_ref': {'G': 20}}
    _, passed, _ = M.find_multibase_positions('G', cats, 3, 0.05)
    assert passed['congruent']['A'] == 2
    below = {'congruent_SNV': {'A': 1}, 'forward_ref_reverse_UM_QF': {'C': 3}}
    _, passed, _ = M.find_multibase_positions('G', below, 3, None)
    assert passed == {}


def sample_cutoff(bases, cgmlst_db=None, fasta=False):
    # Execute the cutoff selection used by the analysis itself.
    with open(M.__file__) as f:
        lines = f.read().splitlines()
    starts = [i for i, line in enumerate(lines)
              if line == '    if cgmlst_db is None:'
              and i + 1 < len(lines) and 'snp_cutoff =' in lines[i + 1]]
    assert len(starts) == 1
    start = starts[0]
    end = next(i for i in range(start + 1, len(lines)) if not lines[i].strip())
    block = textwrap.dedent(chr(10).join(lines[start:end]))
    ns = {'math': math, 'rmlst_gene_length': bases, 'cgmlst_db': cgmlst_db, 'fasta': fasta}
    exec(compile(block, M.__file__, 'exec'), ns)
    return ns['snp_cutoff']


def test_rmlst_sample_cutoffs(tmp_path):
    for bases, expected in [(0, 1), (1, 1), (5000, 1), (10000, 1), (10001, 2),
                            (20000, 2), (20931, 3), (30000, 3), (30001, 4)]:
        assert sample_cutoff(bases) == expected
    assert sample_cutoff(20931, cgmlst_db='cg.fasta', fasta=False) == 10
    assert sample_cutoff(20931, cgmlst_db='cg.fasta', fasta=True) == 1
    for n, expected in [(0, 'False'), (2, 'False'), (3, 'True')]:
        p = str(tmp_path / ('rmlst%d.csv' % n))
        M.write_output(p, 's', n, 'Salmonella', 20931, 'ND', snp_cutoff=sample_cutoff(20931))
        with open(p) as f:
            text = f.read()
        assert text.strip().splitlines()[-1].split(',')[3] == expected
    zero = str(tmp_path / 'zero.csv')
    M.write_output(zero, 's', 0, 'Salmonella', 0, 'ND', snp_cutoff=sample_cutoff(0))
    with open(zero) as f:
        assert f.read().strip().splitlines()[-1].split(',')[3] == 'False'


def test_cgmlst_sample_cutoffs_unchanged(tmp_path):
    for n, expected in [(9, 'False'), (10, 'True')]:
        p = str(tmp_path / ('report%d.csv' % n))
        M.write_output(p, 's', n, 'Salmonella', 1000, 'ND', snp_cutoff=10)
        with open(p) as f:
            text = f.read()
        assert text.strip().splitlines()[-1].split(',')[3] == expected


def run_cli(*args):
    env = os.environ.copy()
    env['PYTHONPATH'] = ROOT + os.pathsep + env.get('PYTHONPATH', '')
    return subprocess.run([sys.executable, '-c', 'from confindr_src.confindr import main; main()', *args],
                          env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def test_cli_has_no_legacy_switches():
    p = run_cli('--help')
    assert p.returncode == 0
    assert '--fast_pileup' in p.stdout
    assert '--multiallelic_only' not in p.stdout
    assert '--legacy_quality' not in p.stdout
    for flag in ['--multiallelic_only', '--legacy_quality']:
        p = run_cli('-i', 'unused_input', '-o', 'unused_output', flag)
        assert p.returncode != 0
        assert 'unrecognized arguments' in p.stderr


def write_contam_csv(path, rows):
    with open(path, 'w') as f:
        f.write('Gene,Position,RefBase,CongruentSNVs,TotalSNVs,ForwardSNVs,ReverseSNVs,SNVCoverage,TotalCoverage,'
                'BaseCutoff,ErrorPercent\n')
        for snv, total in rows:
            f.write('gene,1,A,0,0,0,0,{},{},3,0.1\n'.format(snv, total))


def test_estimate_percent_contamination_median_and_sd(tmp_path):
    import statistics
    p = str(tmp_path / 's_contamination.csv')
    # 10%, 20%, 100%, 30%; the 100% outlier does not move the median.
    write_contam_csv(p, [(10, 100), (20, 100), (50, 50), (30, 100)])
    med, sd = M.estimate_percent_contamination(p)
    assert med == '25.00'
    assert sd == '%.2f' % statistics.stdev([10.0, 20.0, 100.0, 30.0])
    # Rows with zero total coverage are skipped.
    write_contam_csv(p, [(10, 100), (0, 0), (30, 100)])
    assert M.estimate_percent_contamination(p) == ('20.00', '%.2f' % statistics.stdev([10.0, 30.0]))
    # A single usable row has SD 0.00.
    write_contam_csv(p, [(7, 50)])
    assert M.estimate_percent_contamination(p) == ('14.00', '0.00')


def test_estimate_percent_contamination_missing_or_empty(tmp_path):
    assert M.estimate_percent_contamination(str(tmp_path / 'missing_contamination.csv')) == ('ND', 'ND')
    p = str(tmp_path / 'empty_contamination.csv')
    write_contam_csv(p, [])
    assert M.estimate_percent_contamination(p) == ('ND', 'ND')
    write_contam_csv(p, [(0, 0)])
    assert M.estimate_percent_contamination(p) == ('ND', 'ND')
    with open(p, 'w') as f:
        f.write('Gene,Position\nx,1\n')
    assert M.estimate_percent_contamination(p) == ('ND', 'ND')


def test_report_has_informational_median_columns(tmp_path):
    p = str(tmp_path / 'confindr_report.csv')
    M.write_output(p, 's1', 3, 'Salmonella', 20931, 'ND', snp_cutoff=3,
                   median_contam_percent='12.50', contam_percent_sd='3.10')
    M.write_output(p, 's2', 3, 'Salmonella', 20931, 'ND', snp_cutoff=3)
    M.write_output(p, 's3', 4, 'Salmonella', 20931, 'ND', snp_cutoff=3,
                   median_contam_percent='1.00', contam_percent_sd='0.50')
    with open(p) as f:
        rows = list(csv.DictReader(f))
        f.seek(0)
        header = f.readline().strip()
    assert header == ('Sample,Genus,NumContamSNVs,ContamStatus,MedianContamPercent,ContamPercentSD,'
                      'BasesExamined,DatabaseDownloadDate')
    assert (rows[0]['MedianContamPercent'], rows[0]['ContamPercentSD']) == ('12.50', '3.10')
    assert (rows[1]['MedianContamPercent'], rows[1]['ContamPercentSD']) == ('ND', 'ND')
    # Informational only: the same cSNV count gives the same call whatever the percentages.
    assert rows[0]['ContamStatus'] == rows[1]['ContamStatus'] == 'True'
    assert rows[2]['ContamStatus'] == 'True'
    assert rows[0]['BasesExamined'] == '20931'


def test_get_version_uses_metadata_without_pkg_resources(monkeypatch):
    monkeypatch.setattr(M, 'distribution_version', lambda name: '0.9.0')
    assert M.get_version() == 'ConFindr 0.9.0'


def test_get_version_handles_missing_distribution(monkeypatch):
    def missing_distribution(name):
        raise M.PackageNotFoundError(name)

    monkeypatch.setattr(M, 'distribution_version', missing_distribution)
    assert M.get_version() == 'ConFindr (Unknown version)'


def test_write_output_migrates_legacy_report_and_keeps_existing_rows(tmp_path):
    p = tmp_path / 'confindr_report.csv'
    legacy_header = [
        'Sample', 'Genus', 'NumContamSNVs', 'ContamStatus',
        'BasesExamined', 'DatabaseDownloadDate',
    ]
    current_header = [
        'Sample', 'Genus', 'NumContamSNVs', 'ContamStatus',
        'MedianContamPercent', 'ContamPercentSD', 'BasesExamined',
        'DatabaseDownloadDate',
    ]
    with p.open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(legacy_header)
        writer.writerow(['old_sample', 'Salmonella', '4', 'True', '20931', '2026-01-01'])
        writer.writerow([
            'already_new', 'Listeria', '3', 'True', '12.50', '3.10',
            '20000', 'ND',
        ])

    M.write_output(str(p), 'new_sample', 2, 'Escherichia', 20931, 'ND')

    with p.open(newline='') as f:
        rows = list(csv.reader(f))
    assert rows[0] == current_header
    assert rows[1] == [
        'old_sample', 'Salmonella', '4', 'True', 'ND', 'ND', '20931',
        '2026-01-01',
    ]
    assert rows[2] == [
        'already_new', 'Listeria', '3', 'True', '12.50', '3.10', '20000',
        'ND',
    ]
    assert len(rows[3]) == len(current_header)


def test_write_output_rejects_unknown_report_schema_without_modifying_it(tmp_path):
    p = tmp_path / 'confindr_report.csv'
    original = 'Sample,UnexpectedColumn\nold_sample,value\n'
    p.write_text(original, encoding='utf-8')

    with pytest.raises(ValueError, match='Unsupported report header'):
        M.write_output(str(p), 'new_sample', 2, 'Escherichia', 20931, 'ND')

    assert p.read_text(encoding='utf-8') == original
