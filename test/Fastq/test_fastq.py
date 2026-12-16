import pytest
from tempfile import TemporaryDirectory
from pathlib import Path
from pyjillion.Fastq.fastq import FastqRecord, iterate_fastq_records, FastqWriter

def test_sanger_encoded_single(tmpdir):
    fastq_path = Path(tmpdir) / "test.fastq"
    fastq_path.write_text("""
@A0216:173:HJNFKDSX:3:1101:2745:1016 1:N:0:TTACGCAC+AGATGGTC\n
GGGAGACGAGCGTCACGTTCATGAGCGCCTCCTCGACCTCGTCGACGGAGTCGAAATTACGCGCCACCCACAGCGGAAATTCGAACGTGGCGACGTTTTCC\n
+\n
BBBFBFFFFFFFBF<FBB0B<BF<FFFFFIIII'<<FF7BF<'7<BBBBB<<BBBBBBBBBBBBBBBBBBBBBB<7BB<<B<BFB<BBBB77<BB<BBBBB\n
""")

    received_records = list(iterate_fastq_records(fastq_path))

    expected_records = [
        FastqRecord("A0216:173:HJNFKDSX:3:1101:2745:1016 1:N:0:TTACGCAC+AGATGGTC", 
                    sequence="GGGAGACGAGCGTCACGTTCATGAGCGCCTCCTCGACCTCGTCGACGGAGTCGAAATTACGCGCCACCCACAGCGGAAATTCGAACGTGGCGACGTTTTCC", 
                    qualities = [33, 33, 33, 37, 33, 37, 37, 37, 37, 37, 37, 37, 33, 37, 27, 37, 33, 33, 15, 33, 27, 33, 37, 27, 37, 37, 37, 37, 37, 40, 40, 40, 40, 6, 27, 27, 37, 37, 22, 33, 37, 27, 6, 22, 27, 33, 33, 33, 33, 33, 27, 27, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 27, 22, 33, 33, 27, 27, 33, 27, 33, 37, 33, 27, 33, 33, 33, 33, 22, 22, 27, 33, 33, 27, 33, 33, 33, 33, 33],
                    comment=None),
    
    ]
    assert received_records == expected_records

def test_sanger_write_single(tmpdir):
    fastq_path = Path(tmpdir) / "test.fastq"

    

    expected_records = [
            FastqRecord("A0216:173:HJNFKDSX:3:1101:2745:1016 1:N:0:TTACGCAC+AGATGGTC", 
                        sequence="GGGAGACGAGCGTCACGTTCATGAGCGCCTCCTCGACCTCGTCGACGGAGTCGAAATTACGCGCCACCCACAGCGGAAATTCGAACGTGGCGACGTTTTCC", 
                        qualities = [33, 33, 33, 37, 33, 37, 37, 37, 37, 37, 37, 37, 33, 37, 27, 37, 33, 33, 15, 33, 27, 33, 37, 27, 37, 37, 37, 37, 37, 40, 40, 40, 40, 6, 27, 27, 37, 37, 22, 33, 37, 27, 6, 22, 27, 33, 33, 33, 33, 33, 27, 27, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 33, 27, 22, 33, 33, 27, 27, 33, 27, 33, 37, 33, 27, 33, 33, 33, 33, 22, 22, 27, 33, 33, 27, 33, 33, 33, 33, 33],
                        comment=None),
        
        ]
    with FastqWriter(fastq_path) as writer:
        writer.writeAll(expected_records)

    received_records = list(iterate_fastq_records(fastq_path))
    assert received_records == expected_records
