import pytest
from pyjillion.Fastq.fastq import FastqQualityCodec

@pytest.mark.parametrize("encoded, decoded", [
    ("GFFHGDFEE2", [38,37,37,39,38,35,37,36,36,17]),
    ("HHHHGHHEHHHHHE=HAHCEGEGHAG>CHH>EG5@>5*ECE+>AEEECGG72B&A*)569B+03B72>5.A>+*A>E+7A@G<CAD?@############", [39, 39, 39, 39, 38, 39, 39, 36, 39, 39, 39, 39, 39, 36, 28, 39, 32, 39, 34, 36, 38, 36, 38, 39, 32, 38, 29, 34, 39, 39, 29, 36, 38, 20, 31, 29, 20, 9, 36, 34, 36, 10, 29, 32, 36, 36, 36, 34, 38, 38, 22, 17, 33, 5, 32, 9, 8, 20, 21, 24, 33, 10, 15, 18, 33, 22, 17, 29, 20, 13, 32, 29, 10, 9, 32, 29, 36, 10, 22, 32, 31, 38, 27, 34, 32, 35, 30, 31, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2]),
    ("@;7C9;A)565A;4..9;2;45,?@###########################################################################", [31, 26, 22, 34, 24, 26, 32, 8, 20, 21, 20, 32, 26, 19, 13, 13, 24, 26, 17, 26, 19, 20, 11, 30, 31, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2])
]
)
def test_round_trip_sanger(encoded, decoded):
    quals = FastqQualityCodec.SANGER.decode(encoded)
    assert [q.value for q in quals] == decoded
   
    actual = FastqQualityCodec.SANGER.encode(quals)
    assert  actual == encoded
@pytest.mark.parametrize("encoded, decoded",
  [
    ("bb`a_^[]ZYX\\", [34, 34, 32, 33, 31, 30, 27, 29, 26, 25, 24, 28]),
    ("ZZZZZZZZZZZZXZVZZMVZRXRRRR", [26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 24, 26, 22, 26, 26, 13, 22, 26, 18, 24, 18, 18, 18, 18])
    ]
)
def test_round_trip_illumina(encoded, decoded):
    quals = FastqQualityCodec.ILLUMINA.decode(encoded)
    assert [q.value for q in quals] == decoded
   
    actual = FastqQualityCodec.ILLUMINA.encode(quals)
    assert  actual == encoded

@pytest.mark.parametrize("encoded, decoded",
  [
    ("bb`a_^[]ZYX\\", [34, 34, 32, 33, 31, 30, 27, 29, 26, 25, 24, 28]),
    ("ZZZZZZZZZZZZXZVZZMVZRXRRRR;;;", [26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 26, 24, 26, 22, 26, 26, 13, 22, 26, 18, 24, 18, 18, 18, 18,0,0,0])
    ]
)
def test_round_trip_solexa(encoded, decoded):
    quals = FastqQualityCodec.SOLEXA.decode(encoded)
    assert [q.value for q in quals] == decoded
   
    actual = FastqQualityCodec.SOLEXA.encode(quals)
    assert  actual == encoded
    