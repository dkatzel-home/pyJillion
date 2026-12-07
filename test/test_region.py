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

def test_coordinate_system_as_range():
    assert CoordinateSystem.ZERO_BASED.as_range(3, 5) == range(3, 6)
    assert CoordinateSystem.RESIDUE_BASED.as_range(3, 5) == range(2, 5)
    assert CoordinateSystem.SPACED_BASED.as_range(3, 5) == range(3, 5)


def test_as_range():
    assert CoordinateSystem.ZERO_BASED.as_range(3, 5) == range(3, 6)
    assert CoordinateSystem.RESIDUE_BASED.as_range(3, 5) == range(2, 5)
    assert CoordinateSystem.SPACED_BASED.as_range(3, 5) == range(3, 5)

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