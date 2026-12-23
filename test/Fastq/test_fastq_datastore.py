from pathlib import Path
from pyjillion.Fastq.bwa import BwaQualityTrimmer
from pyjillion.Fastq.fastq import FastqWriter, FastqRecord, create_fastq_datastore
from test.helpers import generate_random_sequence, generate_random_qualities
from pyjillion.datastore import DataStoreProviderHints

def test_default_datastore(tmpdir):
    fastq_path = Path(tmpdir) / "test.fastq"
    with FastqWriter(fastq_path) as w:
        for i in range(0,100):
            w.write(FastqRecord(f"seq_{i}",  generate_random_sequence(),  generate_random_qualities()))
    
    with create_fastq_datastore(fastq_path) as d:
        assert 100 == len(d)
        assert "seq_1" in d
        assert "foo" not in d
        assert 100 == len(d["seq_1"].sequence)

def test_default_datastore_indexed(tmpdir):
    fastq_path = Path(tmpdir) / "test.fastq"
    with FastqWriter(fastq_path) as w:
        for i in range(0,100):
            w.write(FastqRecord(f"seq_{i}",  generate_random_sequence(),  generate_random_qualities(lower=40)))
    
    with create_fastq_datastore(fastq_path, hints={DataStoreProviderHints.OPTIMIZE_IN_MEMORY}) as d:
        assert 100 == len(d)
        assert "seq_1" in d
        assert "foo" not in d

def test_default_datastore_indexed_qualsAreAllAts(tmpdir):
    fastq_path = Path(tmpdir) / "test.fastq"
    with FastqWriter(fastq_path) as w:
        for i in range(0,100):
            w.write(FastqRecord(f"seq_{i}",  generate_random_sequence(),  generate_random_qualities(lower=31, upper=31)))
    
    with create_fastq_datastore(fastq_path, hints={DataStoreProviderHints.OPTIMIZE_IN_MEMORY}) as d:
        assert 100 == len(d)
        assert "seq_1" in d
        assert "foo" not in d
def test_default_datastore_large(tmpdir):
    fastq_path = Path(tmpdir) / "test.fastq"
    with FastqWriter(fastq_path) as w:
        for i in range(0,100):
            w.write(FastqRecord(f"seq_{i}",  generate_random_sequence(),  generate_random_qualities()))
    
    with create_fastq_datastore(fastq_path, hints={DataStoreProviderHints.ITERATION_ONLY}) as d:
        assert 100 == len(d)
        assert "seq_1" in d
        assert "foo" not in d