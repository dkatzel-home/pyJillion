import pytest

from pyjillion.region import CoordinateSystem, Region, merge_regions

def test_coordinate_system_get_start():
    assert CoordinateSystem.ZERO_BASED.get_start(5) == 5
    assert CoordinateSystem.RESIDUE_BASED.get_start(5) == 4
    assert CoordinateSystem.SPACED_BASED.get_start(5) == 5

def test_coordinate_system_get_end():
    assert CoordinateSystem.ZERO_BASED.get_end(5) == 5
    assert CoordinateSystem.RESIDUE_BASED.get_end(5) == 4
    assert CoordinateSystem.SPACED_BASED.get_end(5) == 4


def test_as_range():
    assert Region(3,5).as_range() == range(3, 6)
    assert Region(3,5, coordinate_system=CoordinateSystem.RESIDUE_BASED).as_range() == range(2, 5)
    assert Region(3,5, coordinate_system=CoordinateSystem.SPACED_BASED).as_range() == range(3, 5)

def test_region_intersects():
    r1 = Region(1, 5)
    r2 = Region(4, 6)
    r3 = Region(6, 8)

    assert r1.intersects(r2) is True
    assert r1.intersects(r3) is False
    assert r2.intersects(r3) is True
@pytest.mark.parametrize("region,expected_length", [
    (Region(1, 5), 5),
    (Region(2, 2), 1),
    (Region(0, 0), 1),
    (Region(1, 1, CoordinateSystem.RESIDUE_BASED), 1),
    (Region(0, -1), 0),
])
def test_region_length(region, expected_length):
    assert len(region) == expected_length   

def test_region_is_empty():
    assert Region(1, 5).is_empty() is False
    assert Region(0, 0).is_empty() is False
    assert Region(1, 0).is_empty() is True

def test_merge_regions():
    r1 = Region(1, 5)
    r2 = Region(4, 6)
    r3 = Region(6, 8)
    r4 = Region(9, 10)
    assert merge_regions([r1]) == [r1]
    assert merge_regions([r1, r2]) == [Region(1, 6)]
    assert merge_regions([r1, r3]) == [Region(1, 8)]
    assert merge_regions([r2, r3]) == [Region(4, 8)]
    assert merge_regions([r1, r4]) == [r1, r4]

def test_merge_regions_empty():
    assert merge_regions([]) == []  

def test_starts_before_and_ends_after():
    r1 = Region(1, 5)
    r2 = Region(4, 6)
    
    assert r1.starts_before(r2) is True
    assert r1.ends_after(r2) is False
    assert r2.starts_before(r1) is False
    assert r2.ends_after(r1) is True

@pytest.mark.parametrize("a,expected", [
    (Region(0, 5), 6),
    (Region(2, 5), 4),
    (Region(0, 0), 1),
    (Region(0, -1), 0),
    (Region(1,10), 10),
    (Region(1,10, coordinate_system=CoordinateSystem.RESIDUE_BASED), 10),
    (Region(1,10, coordinate_system=CoordinateSystem.SPACED_BASED), 9)
])
def test_len(a: Region, expected):
    assert len(a) == expected

@pytest.mark.parametrize("a,b,intersection", [
    (Region(1, 5), Region(1,5), Region(1,5)),
    (Region(2, 5), Region(2,10), Region(2,5)),
    (Region(0, 0), Region(5,10), Region(0,-1)),
    (Region(1, 10), Region(5,10), Region(5,10)),
    (Region(5, 10), Region(1,10), Region(5,10)),
    (Region(1, 10), Region(2,8), Region(2,8)),
    
],
 ids=repr)
def test_intersection(a: Region, b:Region, intersection: Region):
    assert a.intersection(b) == intersection

def test_default_format_uses_residue():
    region = Region(1,5)
   
    assert f"{region}" == "2..6"

def test_formatting():
    region = Region(1,5)
   
    assert f"{region:bz}" == "1"
    assert f"{region:ez}" == "5"
    assert f"{region:br}" == "2"
    assert f"{region:er}" == "6"
    assert f"{region:bs}" == "1"
    assert f"{region:es}" == "6"

    assert f"[ {region:br}..{region:er} ]" == "[ 2..6 ]"
    assert f"[ {region:br} - {region:er} ]" == "[ 2 - 6 ]"