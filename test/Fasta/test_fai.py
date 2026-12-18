import pytest
from pathlib import Path
from tempfile import TemporaryDirectory
from test.helpers import generate_random_sequence
from pyjillion.utils import NewLineType, open_file

from pyjillion.Fasta.fasta import FastaIndexVisitorWriter, FastaFileParser, FastaWriter, FastaRecord, FastaVisitor, iterate_fasta_records

def test_fasta_index_writer(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    fasta_fai = Path(tmpdir) / "test.fasta.fai"
    with open_file(fasta_fai, mode="wt") as fai:
        sut = FastaIndexVisitorWriter(fai)
        FastaFileParser(fasta_path).parse(sut)

    with open_file(fasta_fai) as f:
        lines = f.readlines()
        expected = [ 
            "seq1\t4\t18\t4\t5\n",
            "seq2\t4\t29\t4\t5\n"
        ]
        assert lines == expected

def test_fasta_index_writer_diff_newline(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\r\nACGT\r\n>seq2\r\nTTTT\r\n")

    fasta_fai = Path(tmpdir) / "test.fasta.fai"
    with open_file(fasta_fai, mode="wt") as fai:
        sut = FastaIndexVisitorWriter(fai)
        FastaFileParser(fasta_path).parse(sut)

    with open_file(fasta_fai) as f:
        lines = f.readlines()
        expected = [ 
            "seq1\t4\t19\t4\t6\n",
            "seq2\t4\t32\t4\t6\n"
        ]
        assert lines == expected

def test_fasta_writer_multiline(tmpdir):
    record1 = FastaRecord("seq1", generate_random_sequence(length=100))
    record2 = FastaRecord("seq2", generate_random_sequence(length=100))
    

    out_path = tmpdir/"out.fasta"
    with FastaWriter(out_path, bases_per_line=80, create_index=True) as sut:
        sut.write(record1)
        sut.write(record2)

    fasta_fai = Path(tmpdir) / "out.fasta.fai"
    with open_file(fasta_fai) as f:
        lines = f.readlines()
        expected = [ 
            "seq1\t100\t6\t80\t81\n",
            "seq2\t100\t114\t80\t81\n"
        ]
        assert lines == expected
