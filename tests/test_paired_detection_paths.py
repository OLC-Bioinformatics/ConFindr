import os
from confindr_src.methods import find_paired_reads, find_unpaired_reads


def _touch(d, names):
    os.makedirs(d, exist_ok=True)
    for n in names:
        open(os.path.join(d, n), 'w').close()


def test_paired_detection_ignores_identifier_in_directory_name(tmp_path):
    # The directory name contains the forward identifier "_1" (as in confindr_104_...).
    d = str(tmp_path / 'confindr_104_0.9.0' / 'in')
    _touch(d, ['S_1.fastq.gz', 'S_2.fastq.gz'])
    assert find_paired_reads(d, forward_id='_1', reverse_id='_2') == [
        [os.path.join(d, 'S_1.fastq.gz'), os.path.join(d, 'S_2.fastq.gz')]]
    assert find_unpaired_reads(d, forward_id='_1', reverse_id='_2') == []


def test_unpaired_detection_ignores_identifier_in_directory_name(tmp_path):
    d = str(tmp_path / 'sample_1' / 'in')
    _touch(d, ['A_1.fastq', 'B.fastq'])
    unpaired = sorted(x[0] for x in find_unpaired_reads(d, forward_id='_1', reverse_id='_2'))
    assert unpaired == [os.path.join(d, 'A_1.fastq'), os.path.join(d, 'B.fastq')]
    assert find_paired_reads(d, forward_id='_1', reverse_id='_2') == []


def test_paired_detection_default_ids_unchanged(tmp_path):
    d = str(tmp_path / 'plain' / 'in')
    _touch(d, ['x_R1.fastq', 'x_R2.fastq', 'alone.fastq'])
    assert find_paired_reads(d) == [[os.path.join(d, 'x_R1.fastq'), os.path.join(d, 'x_R2.fastq')]]
    assert find_unpaired_reads(d) == [[os.path.join(d, 'alone.fastq')]]
