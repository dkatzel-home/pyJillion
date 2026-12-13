import pytest

from pyjillion.region import CoordinateSystem, Region, RegionBuilder

def test_to_builder():
    region = Region(1,6)
    builder = region.to_builder()
    assert 1 == builder.begin
    assert 6 == builder.end
    assert 6 == len(builder)
    assert builder.is_not_empty() is True
    assert builder.is_empty() is False

def test_create_with_coordinate_system():
    builder = RegionBuilder(1,10, coordinate_system=CoordinateSystem.RESIDUE_BASED)
    assert 0 == builder.begin
    assert 9 == builder.end

def test_expand_begin():
    builder = RegionBuilder(1,5)
    builder.expand_begin(2)
    assert -1 == builder.begin

def test_range():
    builder = RegionBuilder(1,5)
    assert range(1,6) == builder.as_range()

def test_contract_begin():
    builder = RegionBuilder(1,5)
    builder.contract_begin(2)

    assert 3 == builder.begin
def test_expand_end():
    builder = RegionBuilder(1,5)
    builder.expand_end(2)
    assert 7 == builder.end
def test_contract_end():
    builder = RegionBuilder(1,5)
    builder.contract_end(2)
    assert 3 == builder.end

def test_length_factory():
    region = RegionBuilder.of_length(10).shift(5).build()

    assert region == Region(5, 14)