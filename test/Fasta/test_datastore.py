import pytest
from pathlib import Path
from tempfile import TemporaryDirectory
from test.helpers import generate_random_sequence
from pyjillion.utils import NewLineType
from pyjillion.datastore import DataStoreProviderHints
from pyjillion.Fasta.fasta import FastaFileParser, FastaWriter, FastaRecord, IndexedFastaDataStore, create_fasta_datastore

def test_in_memory_datastore(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    with create_fasta_datastore(fasta_path) as datastore:

        assert 2 == len(datastore)
        assert "ACGT" == str(datastore["seq1"].sequence)
        assert "TTTT" == str(datastore["seq2"].sequence)

        with pytest.raises(KeyError):
            datastore["NaN"].sequence

        assert {"ACGT", "TTTT"} == {str(r.sequence) for r in datastore}

def test_in_include(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    with create_fasta_datastore(fasta_path, include_ids={"seq2"}) as datastore:

        assert 1 == len(datastore)
        assert "TTTT" == str(datastore["seq2"].sequence)

        with pytest.raises(KeyError):
            datastore["seq1"].sequence

        assert {"TTTT"} == {str(r.sequence) for r in datastore}

def test_in_exclude(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    with create_fasta_datastore(fasta_path, exclude_ids={"seq1"}) as datastore:

        assert 1 == len(datastore)
        assert "TTTT" == str(datastore["seq2"].sequence)

        with pytest.raises(KeyError):
            datastore["seq1"].sequence

        assert {"TTTT"} == {str(r.sequence) for r in datastore}

def test_offset_datastore(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    with create_fasta_datastore(fasta_path, hints = {DataStoreProviderHints.OPTIMIZE_IN_MEMORY}) as datastore:

        assert isinstance(datastore, IndexedFastaDataStore)
        assert 2 == len(datastore)
        assert "ACGT" == str(datastore["seq1"].sequence)
        assert "TTTT" == str(datastore["seq2"].sequence)

        with pytest.raises(KeyError):
            datastore["NaN"].sequence
        assert {"ACGT", "TTTT"} == {str(r.sequence) for r in datastore}

def test_filter_datastore(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"

    with FastaWriter(fasta_path) as w:
        for i in range(0,50):
            w.write(FastaRecord(id=f"id_{i}", sequence=generate_random_sequence(100)))
            w.write(FastaRecord(id=f"dontInclude_{i}", sequence=generate_random_sequence(50)))

    with create_fasta_datastore(fasta_path, filter= lambda f: len(f) > 50) as datastore:

        assert 50 == len(datastore)
        assert 100 == len(datastore["id_1"].sequence)

        with pytest.raises(KeyError):
            datastore["dontInclude_40"].sequence

def test_filter_datastore_indexed(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"

    with FastaWriter(fasta_path) as w:
        for i in range(0,50):
            w.write(FastaRecord(id=f"id_{i}", sequence=generate_random_sequence(100)))
            w.write(FastaRecord(id=f"dontInclude_{i}", sequence=generate_random_sequence(50)))

    with create_fasta_datastore(path=fasta_path, 
                                hints={DataStoreProviderHints.OPTIMIZE_IN_MEMORY},
                                filter= lambda f: len(f) > 50) as datastore:

        assert 50 == len(datastore)
        assert 100 == len(datastore["id_1"].sequence)

        with pytest.raises(KeyError):
            datastore["dontInclude_40"].sequence