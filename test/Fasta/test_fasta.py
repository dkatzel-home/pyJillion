import pytest
from pathlib import Path
from tempfile import TemporaryDirectory

from pyjillion.Fasta.fasta import FastaFileParser, FastaRecord, FastaVisitor, iterate_fasta_records

@pytest.fixture()
def tempDir():
    with TemporaryDirectory() as tmpDir:
        yield tmpDir

def test_fasta_file_parser_generator(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    received_records = list(iterate_fasta_records(fasta_path))
    expected_records = [
        FastaRecord("seq1", "ACGT", "description"),
        FastaRecord("seq2", "TTTT", None),
    ]
    assert received_records == expected_records
def test_fasta_list_comprehension(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    received_records = [r for r in iterate_fasta_records(fasta_path)]
    expected_records = [
        FastaRecord("seq1", "ACGT", "description"),
        FastaRecord("seq2", "TTTT", None),
    ]
    assert received_records == expected_records

def test_fasta_dict_comprehension(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    received_records = {r.id:r for r in iterate_fasta_records(fasta_path)}
    expected_records = {
        "seq1": FastaRecord("seq1", "ACGT", "description"),
        "seq2": FastaRecord("seq2", "TTTT", None),
    }
    assert received_records == expected_records

def test_fasta_file_parser_generator_with_include_ids(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    received_records = list(iterate_fasta_records(fasta_path, include_ids={"seq2"}))
    expected_records = [
        FastaRecord("seq2", "TTTT", None),
    ]
    assert received_records == expected_records

def test_fasta_file_parser_generator_with_exclude_ids(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    received_records = list(iterate_fasta_records(fasta_path, exclude_ids={"seq1"}))
    expected_records = [
        FastaRecord("seq2", "TTTT", None),
    ]
    assert received_records == expected_records

def test_fasta_file_parser_generator_with_filter(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTTACGTGTGTACNTACGT\n")
    def filter_func(record: FastaRecord) -> bool:
        return len(record) > 4
    received_records = list(filter(filter_func, iterate_fasta_records(fasta_path)))
    
    expected_records = [
        FastaRecord("seq2", "TTTTACGTGTGTACNTACGT", None),
    ]
    assert received_records == expected_records
def test_count_records(tmpdir):  
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    class CountingVisitor(FastaVisitor):
        def __init__(self):
            self.count = 0

        def visit_def_line(self, callback, id, comment):
            self.count += 1
            return None

        def visit_end(self):
            pass
        def halted(self):
            pass

    visitor = CountingVisitor()
    FastaFileParser(fasta_path).parse(visitor)
    assert visitor.count == 2