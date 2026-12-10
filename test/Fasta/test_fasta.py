import pytest
from pytest import fail
from pathlib import Path
from tempfile import TemporaryDirectory
from test.helpers import generate_random_sequence
from pyjillion.utils import NewLineType

from pyjillion.Fasta.fasta import FastaFileParser, FastaWriter, FastaRecord, FastaVisitor, iterate_fasta_records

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

def test_fasta_writer_compressed(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    fasta_path.write_text(">seq1 description\nACGT\n>seq2\nTTTT\n")

    received_records = list(iterate_fasta_records(fasta_path))
    out_path = tmpdir/"out.fasta.gz"
    with FastaWriter(out_path) as sut:
        sut.writeAll(received_records)

    reparsed_records = list(iterate_fasta_records(fasta_path))
    

    assert received_records == reparsed_records

def test_fasta_writer(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    input_text = ">seq1 description\nACGT\n>seq2\nTTTT\n"
    fasta_path.write_text(input_text)

    received_records = list(iterate_fasta_records(fasta_path))
    out_path = tmpdir/"out.fasta"
    with FastaWriter(out_path) as sut:
        sut.writeAll(received_records)

    reparsed_records = list(iterate_fasta_records(fasta_path))
    

    assert received_records == reparsed_records

    with open(out_path, "r", encoding="utf-8") as f:
        written_text = "".join(f.readlines())
        assert written_text == input_text

def test_fasta_writer_different_new_line(tmpdir):
    fasta_path = Path(tmpdir) / "test.fasta"
    input_text = ">seq1 description\nACGT\n>seq2\nTTTT\n"
    fasta_path.write_text(input_text)

    received_records = list(iterate_fasta_records(fasta_path))
    out_path = tmpdir/"out.fasta"
    with FastaWriter(out_path, new_line=NewLineType.WINDOWS) as sut:
        sut.writeAll(received_records)

    reparsed_records = list(iterate_fasta_records(fasta_path))
    

    assert received_records == reparsed_records
    #need to overrride newline so it doesn't convert \r\n into \n
    with open(out_path, "r", encoding="utf-8", newline="") as f:
        written_text = "".join(f.readlines())

        assert written_text == input_text.replace("\n", "\r\n")

def test_fasta_writer_long_seqs(tmpdir):
    record1 = FastaRecord("seq1", generate_random_sequence())
    record2 = FastaRecord("seq2", generate_random_sequence())
    

    out_path = tmpdir/"out.fasta"
    with FastaWriter(out_path) as sut:
        sut.write(record1)
        sut.write(record2)

    

    with open(out_path, "r", encoding="utf-8") as f:
        for line in f.read().splitlines():
            assert len(line) <= 80

def test_fasta_writer_set_width(tmpdir):
    record1 = FastaRecord("seq1", generate_random_sequence())
    record2 = FastaRecord("seq2", generate_random_sequence())
    

    out_path = tmpdir/"out.fasta"
    with FastaWriter(out_path, bases_per_line=50) as sut:
        sut.write(record1)
        sut.write(record2)

    

    with open(out_path, "r", encoding="utf-8") as f:
        for line in f.read().splitlines():
            assert len(line) <= 50

def test_fasta_writer_invalid_newLineType(tmpdir):
   
    out_path = tmpdir/"out.fasta"
    with pytest.raises(ValueError):
        with FastaWriter(out_path, new_line="\n") as sut:
            sut.write(FastaRecord("seq1", generate_random_sequence()))