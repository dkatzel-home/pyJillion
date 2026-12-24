import pytest
from pyjillion.Sam.cigar import CigarOperation, CigarElement, Cigar
from pyjillion.region import Region, RegionBuilder

@pytest.mark.parametrize(
    "initial, validRange, expected",
    [
        #without previous clips
				pytest.param("8M2I43M", Region.of_length(8+2+50+3), "8M2I43M", id = "no trim"),
				pytest.param("8M2I40M1D3M",Region.of_length(8+2+50+3), "8M2I40M1D3M", id = "no trim with deletion"),
				pytest.param("8M2I40M1P3M",Region.of_length(8+2+50+3), "8M2I40M1P3M", id = "no trim with padding", ),
				
				pytest.param( "8M2I40M3M", RegionBuilder.of_length(40).shift(10).build(), "10S40M3S", id = "validRange exactly on elements multiple elements deep",),
				pytest.param( "8M2I40M3M", RegionBuilder.of_length(42).shift(8).build(), "8S2I40M3S", id = "validRange exactly on elements single element deep",),
				pytest.param( "8M2I40M1D3M", RegionBuilder.of_length(46).shift(4).build(), "4S4M2I40M3S", id = "validRange partial element",),
				pytest.param("8M2I40M1D3M", RegionBuilder.of_length(44).shift(4).build(), "4S4M2I38M5S", id = "validRange partial elements both sides", ),
				
				pytest.param( "8M2I40M1D3M", RegionBuilder.of_length(40).shift(10).build(), "10S40M3S", id = "validRange exactly on elements multiple elements deep with deletion downstream",),
				pytest.param( "8M2I40M1D3M", RegionBuilder.of_length(42).shift(8).build(), "8S2I40M3S", id = "validRange exactly on elements single element deep with deletion downstream",),
				pytest.param("8M2I40M1D3M", RegionBuilder.of_length(43).shift(8).build(), "8S2I40M1D1M2S", id = "validRange exactly on elements single element deep ends in deletion", ),
				
				pytest.param("8M2I40M1P3M", RegionBuilder.of_length(44).shift(4).build(), "4S4M2I38M5S", id = "validRange partial element padding downstream", ),
				
				pytest.param( "8M2I40M1P3M", RegionBuilder.of_length(40).shift(10).build(), "10S40M3S", id = "validRange exactly on elements multiple elements deep with padding downstream",),
				pytest.param( "8M2I40M1P3M", RegionBuilder.of_length(42).shift(8).build(), "8S2I40M3S", id = "validRange exactly on elements single element deep with padding downstream",),
				pytest.param("8M2I40M1P3M", RegionBuilder.of_length(43).shift(8).build(), "8S2I40M1P1M2S", id = "validRange exactly on elements single element deep ends in padding", ),
				
				pytest.param("8M2I40M1D3M", RegionBuilder.of_length(44).shift(4).build(), "4S4M2I38M5S", id = "validRange partial element deletion downstream", ),
				
				
				pytest.param("8M2I43M", Region.EMPTY, "53S", id = "completly trimmed", ),
				pytest.param( "8M2I40M1D3M", Region.EMPTY, "53S", id = "completly trimmed with deletion should ignore deletion",),
				pytest.param("8M2I40M1P3M", Region.EMPTY, "53S", id = "completly with padd padding is ignored", ),
				pytest.param( "2S8M2I43M2S", Region.EMPTY, "57S", id = "completly trimmed soft clips both sides",),
				pytest.param( "2S8M2I43M", Region.EMPTY, "55S", id = "completly trimmed soft clips left side only",),
				pytest.param("8M2I43M2S", Region.EMPTY, "55S", id = "completly trimmed soft clips right side only", ),
				pytest.param("2H8M2I43M2H", Region.EMPTY, "2H53S2H", id = "completly trimmed hard clips both sides", ),
				pytest.param("2H8M2I43M", Region.EMPTY, "2H53S", id = "completly trimmed hard clips left side only", ),
				pytest.param( "8M2I43M2H", Region.EMPTY, "53S2H", id = "completly trimmed hard clips right side only",),
				
				pytest.param( "2H2S8M2I43M2S2H", Region.EMPTY, "2H57S2H", id = "completly trimmed hard and soft clips both sides",),
				pytest.param( "2H2S8M2I43M", Region.EMPTY, "2H55S", id = "completly trimmed hard and soft clips left side only",),
				pytest.param("8M2I43M2S2H", Region.EMPTY, "55S2H", id = "completly trimmed hard and soft clips right side only", ),
				pytest.param( "8M2I40M1D3M", RegionBuilder.of_length(44).shift(10).build(), "10S40M1D3M", id = "left trimOnly",),
				pytest.param( "8M2I40M1D3M",Region.of_length(50), "8M2I40M3S", id = "right trimOnly downstream deletion",),
				pytest.param("8M2I40M3M",Region.of_length(50), "8M2I40M3S", id = "right trimOnly", ),
				
				# with previous clips
				
				pytest.param( "5H1M3H", RegionBuilder.of_length(1).shift(5).build(), "5H1M3H", id = "hard clips no more trim",),
				pytest.param( "5S1M3S", RegionBuilder.of_length(1).shift(5).build(), "5S1M3S", id = "soft clips no more trim",),
				pytest.param( "3H2S1M1S2H", RegionBuilder.of_length(1).shift(5).build(), "3H2S1M1S2H", id = "hard and soft clips no more trim",),
				
				pytest.param( "8H43M", RegionBuilder.of_length(40).shift(11).build(), "8H3S40M", id = "hard clips trim",),
				pytest.param("8H43M", RegionBuilder.of_length(40).shift(8).build(), "8H40M3S", id = "hard clips trim other side", ),
				
				pytest.param( "8S43M", RegionBuilder.of_length(40).shift(11).build(), "11S40M", id = "soft clips trim and merge",),
				pytest.param( "8S43M", RegionBuilder.of_length(40).shift(8).build(), "8S40M3S", id = "soft clips trim and merge other side",),
				pytest.param("8S43M1S", RegionBuilder.of_length(40).shift(8).build(), "8S40M4S", id = "soft clips trim and merge other side trim", ),
				
				# real world examples
				pytest.param("15M3I3M3D122M", RegionBuilder.of_length(93).shift(23).build(), "23S93M27S", id = "clipped insertion and deletions cancel out"),
				pytest.param( "5M1D5M1I138M", RegionBuilder.of_length(127).shift(22).build(), "22S127M", id = "clipped insertion and deletions cancel out2"),
				pytest.param( "11M1I27M1D104M", RegionBuilder.of_length(103).shift(18).build(), "18S21M1D82M22S", id = "clipped insertion with deletion in valid range"),
				
				pytest.param( "20M2D126M", RegionBuilder.of_length(103).shift(20).build(), "20S103M23S", id = "deletion at start of new valid range")
				
    ]
)
def test_trim(initial, validRange, expected):
    cigar = Cigar.parse(initial)
    assert cigar is not None
    assert expected == str(cigar.to_builder().trim(validRange).build())
