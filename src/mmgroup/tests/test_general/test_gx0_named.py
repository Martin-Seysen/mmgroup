import pytest
from mmgroup.general import Gx0Subgroup
from mmgroup.general import gx0_named_subgroups as N

# Every name is intersected with G_x0, so several names give the same
# bitmap. Each group is tested only once, under its first name.
NAMED = [
    ("N_x0", 0x300), ("N_x0_e", 0x1300),
    ("Q_x0", 0x4300), ("AutPL", 0x2300), ("G_x0", 0x100),
    ("G_x0 & B", 0x101),
]

@pytest.mark.general
@pytest.mark.parametrize("name, flags", NAMED)
def test_named_subgroup(name, flags):
    r"""Fast test: construct the group, but do not check its order

    The constructor has already checked the order internally.
    """
    assert N._flags_from_name(name) == flags
    H = Gx0Subgroup(name)
    assert H.name == name
    assert 1 <= len(H.generators) <= N.MAX_GEN

@pytest.mark.general
@pytest.mark.slow
@pytest.mark.parametrize("name, flags", NAMED)
def test_named_subgroup_order(name, flags):
    r"""Slow test: recompute the order of the group"""
    H = Gx0Subgroup(name)
    assert H.order() == N.START_ORDERS[flags]

@pytest.mark.parametrize("names", [
    ("N_x0", "N_0", "G_2", "N_0 & G_x0"),
    ("N_x0_e", "N_0_e"),
    ("G_x0", "G_1", "M & G_x0"),
    ("G_x0 & B", "B"),
])
def test_aliases(names):
    r"""Names that give the same bitmap, e.g. ``N_0 & G_x0 = N_x0``

    That these names describe the same group has been checked by
    comparing orders and generators.
    """
    assert len(set(N._flags_from_name(n) for n in names)) == 1

@pytest.mark.general
def test_bad_name():
    with pytest.raises(ValueError):
        Gx0Subgroup("no_such_group")

START_NAMES = [
    "G_10", "G_5t", "G_3", "G_5l", "2E_6", "G_4",
    "AutPL_e & Q_x0", "AutPL & Q_x0 & B", "AutPL_e & AutPL & Q_x0",
]

@pytest.mark.general
@pytest.mark.parametrize("name", START_NAMES)
def test_start_points(name):
    r"""Fast test: construct the group, but do not check its order"""
    assert N._flags_from_name(name) in N.START_ORDERS
    H = Gx0Subgroup(name)
    assert 1 <= len(H.generators) <= N.MAX_GEN

@pytest.mark.general
@pytest.mark.slow
@pytest.mark.parametrize("name", START_NAMES)
def test_start_points_order(name):
    r"""Slow test: recompute the order of the group"""
    flags = N._flags_from_name(name)
    H = Gx0Subgroup(name)
    assert H.order() == N.START_ORDERS[flags]

def test_best_start_point():
    for flags in [s[0] for s in N.START_POINTS]:
        assert N.best_start_point(flags)[0] == flags
    # 'B & N_x0' is contained in G_x0 & B; the nearest start point
    # that contains all bits is the one with least Hamming distance
    X = N._flags_from_name("B & N_x0")
    S = N.best_start_point(X)[0]
    assert S & X == X

def test_stored_generators():
    r"""Check the table of stored generators; no orders are computed"""
    from mmgroup.general.gx0_named_data import GENERATORS
    starts = set(N.START_ORDERS)
    assert set(GENERATORS) == starts - {0x4300}
    for flags in starts:
        gens = N.stored_start_generators(flags)
        assert 1 <= len(gens) <= N.MAX_GEN
