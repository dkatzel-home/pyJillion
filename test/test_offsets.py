import pytest

from pyjillion.offsets import Offsets
from pyjillion.region import Region
def test_basic():
    sut = Offsets([1,2,3])
    assert 3 == len(sut)
    assert 2 == sut[1]

    assert [1,2,3] == [o for o in sut]

def test_create_from_unsorted():
    sut = Offsets.from_unsorted([1,3,2])
    assert 3 == len(sut)
    assert 2 == sut[1]

    assert [1,2,3] == [o for o in sut]

def test_create_from_sorted():
    sut = Offsets.from_sorted([1,2,3])
    assert 3 == len(sut)
    assert 2 == sut[1]

    assert [1,2,3] == [o for o in sut]

def test_clear():
     sut = Offsets([1,2,3])
     sut.clear()

     assert 0 == len(sut)
def test_contains():
    sut = Offsets([1,2,4, 8, 10])

    assert sut.contains(1) == True
    assert sut.contains(0) == False
    assert sut.contains(4) == True
    assert sut.contains(5) == False
    assert sut.contains(10) == True
    assert sut.contains(11) == False

def test_intersection():
    sut = Offsets([1,2,4, 8, 10])
    assert sut == sut.intersection(Region(0,10))
    assert Offsets([1,2,4]) == sut.intersection(Region(0,7))
    assert Offsets([2,4]) == sut.intersection(Region(2,7))

def test_add():
    sut = Offsets([1,2,4, 8, 10])
    sut.add(5)

    assert Offsets([1,2,4,5, 8, 10]) == sut

def test_add_and_shift():
    sut = Offsets([1,2,4, 8, 10])
    sut.add_and_shift(5)

    assert Offsets([1,2,4,5, 9, 11]) == sut

def test_add_and_shift_already_exists():
    sut = Offsets([1,2,4, 8, 10])
    sut.add_and_shift(4)

    assert Offsets([1,2,4,5, 9, 11]) == sut
def test_append():
    sut = Offsets([1,2,4, 8, 10])
    sut.add(11)

    assert Offsets([1,2,4, 8, 10, 11]) == sut

def test_remove():
    sut = Offsets([1,2,4, 8, 10])
    sut.remove(11)

    assert Offsets([1,2,4, 8, 10]) == sut

    sut.remove(4)
    assert Offsets([1,2,8, 10]) == sut
def test_remove_and_shift():
    sut = Offsets([1,2,4, 8, 10])
    sut.remove_and_shift(9)
    assert Offsets([1,2,4, 8, 9]) == sut

    sut.remove_and_shift(4)
    assert Offsets([1,2, 7, 8]) == sut

def test_remove_and_shift_all():
    sut = Offsets([1,2,4, 8, 10])
    sut.remove_and_shift(0)
    assert Offsets([0,1,3,7,9]) == sut

def test_remove_and_shift_last():
    sut = Offsets([1,2,4, 8, 10])
    sut.remove_and_shift(10)
    assert Offsets([1,2,4, 8]) == sut

def test_remove_and_shift_beyond_last():
    sut = Offsets([1,2,4, 8, 10])
    sut.remove_and_shift(11)
    assert Offsets([1,2,4, 8, 10]) == sut

def test_iter():
    sut = Offsets([1,2,4, 8, 10])
    assert [1,2,4, 8, 10] == [n for n in sut]

def test_ungap_no_gaps():
    sut = Offsets([1,2,4, 8, 10])
    sut.ungap(Offsets([]))
    assert Offsets([1,2,4, 8, 10]) == sut

def test_ungap_on_empty():
    sut = Offsets([])
    sut.ungap(Offsets([1,2,4, 8, 10]))
    assert Offsets([]) == sut

@pytest.mark.parametrize("ns,gaps,expected", [
    ([1,2,4, 8, 10], [9], [1,2,4, 8, 9]),
    ([1,2,4, 8, 10], [11], [1,2,4, 8, 10]),
    ([1,2,4, 8, 10], [5], [1,2,4, 7, 9]),
    ([1,2,4, 8, 10], [5,6], [1,2,4, 6, 8]),
    ([1,2,4, 8, 10], [5,6, 9], [1,2,4, 6, 7]),
    ([1,2,4, 8, 10], [0], [0,1,3,7,9]),
])
def test_ungap(ns, gaps, expected):
    sut = Offsets(ns)
    sut.ungap(Offsets(gaps))
    assert Offsets(expected) == sut

@pytest.mark.parametrize("offsets, amount,expected", [
    ([1,2,4, 8, 10], 9, [10,11,13,17,19]),
    ([1,2,4, 8, 10], 0, [1,2,4, 8, 10]),
    ([1,2,4, 8, 10], -1, [0,1,3,7,9]),
])
def test_shift(offsets, amount, expected):
    sut = Offsets(offsets)
    sut.shift(amount)
    assert sut ==Offsets(expected) 

def test_copy():
    sut1 = Offsets([1,2,3,4,5])

    copy = sut1.copy()
    copy.append(8)

    assert Offsets([1,2,3,4,5]) == sut1
    assert Offsets([1,2,3,4,5,8]) == copy

def test_reverse_coords():
    # A-AA-AA-AAA
    # AAA-AA-AA-A

    sut = Offsets([1,4,7])
    sut.reverse_coordinates(10)

    assert Offsets([3,6,9]) == sut

