from pathlib import Path
from pyjillion.Fastq.bwa import BwaQualityTrimmer
from pyjillion.Fastq.fastq import FastqFileParser, FastqRecord, iterate_fastq_records
DATA_DIR = Path(__file__).parent / "data"

def test_bwa_trim_fastqs():
    input_fastq = DATA_DIR / "bwa_input.fastq"
    expected_fastq = DATA_DIR / "bwa_output.fastq"

    bwa_trimmer = BwaQualityTrimmer()

    actual_trimmed_fastqs = []
    for f in iterate_fastq_records(input_fastq):
       
        actual_region = bwa_trimmer.compute_good_quality_region(f.qualities)
       
        if actual_region:
            actual_trimmed_fastqs.append(f.trim(actual_region))

    assert actual_trimmed_fastqs == [ f for f in iterate_fastq_records(expected_fastq)]

