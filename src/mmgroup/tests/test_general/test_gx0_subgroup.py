r"""Test class ``Gx0Subgroup`` in module ``mmgroup.general``"""

import random
import pytest

from mmgroup import Xsp2_Co1, XLeech2
from mmgroup.general import Gx0Subgroup
from mmgroup.general.gx0_subgroup import _mat_rows, _left_kernel
from mmgroup.general.gx0_subgroup import SearchLimitExceeded


def rand_of_order(k):
    while True:
        g = Xsp2_Co1('r', 'G_x0')
        o = g.order()
        if o % k == 0:
            return g ** (o // k)


def rand_word(gens, n = 40):
    g = Xsp2_Co1()
    for _ in range(n):
        g = g * random.choice(gens) ** random.choice((1, -1))
    return g


def fix_dim(g):
    rows = _mat_rows(g)
    return len(_left_kernel([r ^ (1 << i) for i, r in enumerate(rows)]))


def check(H, a, b):
    h = H.conjugate(a, b)
    assert h is not None
    assert h**-1 * a * h == b
    return h


@pytest.mark.general
def test_cyclic_group():
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    for k in (1, 5, 17):
        a = Xsp2_Co1('r', 'G_x0')
        check(H, a, (x**k)**-1 * a * x**k)
    a, g = Xsp2_Co1('r', 'G_x0'), Xsp2_Co1('r', 'G_x0')
    assert H.conjugate(a, g**-1 * a * g) is None


@pytest.mark.general
def test_subgroup_of_Qx0():
    qs = [Xsp2_Co1(XLeech2(random.getrandbits(25))) for _ in range(5)]
    H = Gx0Subgroup(qs)
    for _ in range(3):
        a = Xsp2_Co1('r', 'G_x0')
        h0 = rand_word(qs, 10)
        check(H, a, h0**-1 * a * h0)


@pytest.mark.general
@pytest.mark.slow
def test_M24():
    gens = [Xsp2_Co1('p', 'r') for _ in range(2)]
    H = Gx0Subgroup(gens)
    for _ in range(2):
        a = rand_word(gens)
        hh = rand_word(gens)
        check(H, a, hh**-1 * a * hh)
    # involutions with different fixed spaces are not conjugate
    inv = {}
    for _ in range(300):
        g = rand_word(gens)
        o = g.order()
        if o % 2 == 0:
            h = g ** (o // 2)
            inv.setdefault(fix_dim(h), h)
    dims = sorted(inv)
    assert len(dims) >= 2
    assert H.conjugate(inv[dims[0]], inv[dims[1]]) is None


@pytest.mark.general
@pytest.mark.slow
@pytest.mark.parametrize("order", [2, 4, 7, 13, 23])
def test_full_group(order):
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)])
    a = rand_of_order(order)
    h = Xsp2_Co1('r', 'G_x0')
    check(H, a, h**-1 * a * h)


@pytest.mark.general
@pytest.mark.slow
def test_node_limit():
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)],
                    max_nodes = 1)
    a = rand_of_order(13)
    h = Xsp2_Co1('r', 'G_x0')
    with pytest.raises(SearchLimitExceeded):
        H.conjugate(a, h**-1 * a * h)


#####################################################################
# Membership, SLPs, random elements, order, centralizer
#####################################################################

from mmgroup.general import StraightLineProgram

CO1_ORDER = 4157776806543360000
ONE = Xsp2_Co1()


def check_member(H, g):
    assert H.contains(g) and g in H
    slp = H.membership_slp(g)
    assert isinstance(slp, StraightLineProgram)
    assert slp.n_gen == len(H.generators)
    assert slp.evaluate(H.generators, identity = ONE) == g


@pytest.mark.general
def test_membership_cyclic():
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    assert H.order() == 23
    for k in (0, 1, 7, 22):
        check_member(H, x ** k)
    for _ in range(3):
        g = Xsp2_Co1('r', 'G_x0')
        assert not H.contains(g)
        assert H.membership_slp(g) is None


@pytest.mark.general
def test_membership_Qx0_subgroup():
    qs = [Xsp2_Co1(XLeech2(random.getrandbits(25))) for _ in range(5)]
    H = Gx0Subgroup(qs)
    assert H.order() in (32, 64)
    for _ in range(4):
        check_member(H, rand_word(qs, 12))
    # an element of Q_x0 that is probably not in H
    q = Xsp2_Co1(XLeech2(random.getrandbits(25)))
    assert H.contains(q) == (H.membership_slp(q) is not None)
    # -1 is in H iff the order is 64
    neg = Xsp2_Co1('x', 0x1000)
    assert H.contains(neg) == (H.order() == 64)


@pytest.mark.general
def test_membership_M24_type_group():
    gens = [Xsp2_Co1('p', 'r') for _ in range(2)]
    H = Gx0Subgroup(gens)
    for _ in range(3):
        check_member(H, rand_word(gens, 50))
    for _ in range(3):
        check_member(H, H.rand())
    assert not H.contains(Xsp2_Co1('x', 'r'))
    # The generators are in the subgroup 2^25 . (2^11 : M24) of G_x0.
    # Two random elements need not generate all of it: the image in
    # M24 may be a proper subgroup, e.g. the sextet group 2^6:3.S6.
    # So we can only check that the order divides the order of that
    # group, and that it is reproducible.
    o = H.order()
    assert (2**36 * 244823040) % o == 0
    assert Gx0Subgroup(gens).order() == o
    assert all(H.contains(g) for g in gens)


@pytest.mark.general
def test_trivial_group():
    H = Gx0Subgroup([])
    assert H.order() == 1
    assert H.contains(ONE) and not H.contains(rand_of_order(3))
    assert H.rand() == ONE
    assert H.membership_slp(ONE) is not None


@pytest.mark.general
@pytest.mark.slow
def test_full_group_order_and_membership():
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)])
    assert H.order() == 2**25 * CO1_ORDER
    g = Xsp2_Co1('r', 'G_x0')
    check_member(H, g)
    check_member(H, H.rand())


@pytest.mark.general
def test_centralizer_cyclic():
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    C = H.centralizer(x)
    assert C.order() == 23
    assert all(z**-1 * x * z == x for z in C.generators)
    assert H.centralizer(ONE).order() == 23


@pytest.mark.general
@pytest.mark.slow
def test_centralizer_full_group():
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)])
    a = rand_of_order(23)
    C = H.centralizer(a)
    assert all(z**-1 * a * z == a for z in C.generators)
    # The centralizer in Co_1 has order 23, and the fixed space of
    # a on the Leech lattice mod 2 has dimension 2, so |C_Q(a)| = 2**3.
    assert C.order() == 23 * 8


#####################################################################
# Parallel execution
#####################################################################

from mmgroup.general import set_n_processes, get_n_processes
from mmgroup.general import parallel


@pytest.mark.general
def test_set_n_processes():
    old = get_n_processes()
    try:
        assert set_n_processes(3) == old
        assert get_n_processes() == 3
        assert parallel.resolve_n_processes(None) == 3
        assert parallel.resolve_n_processes(2) == 2
        assert parallel.resolve_n_processes(0) >= 1
        set_n_processes(0)
        assert get_n_processes() >= 1
        with pytest.raises(ValueError):
            set_n_processes(-1)
        with pytest.raises(ValueError):
            parallel.resolve_n_processes(-2)
    finally:
        set_n_processes(old)


@pytest.mark.general
@pytest.mark.slow
def test_parallel_conjugate_and_centralizer():
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    a = Xsp2_Co1('r', 'G_x0')
    k = 5
    check_h = H.conjugate(a, (x**k)**-1 * a * x**k, n_processes = 2)
    assert check_h is not None and H.contains(check_h)
    assert check_h**-1 * a * check_h == (x**k)**-1 * a * x**k
    g = Xsp2_Co1('r', 'G_x0')
    assert H.conjugate(a, g**-1 * a * g, n_processes = 2) is None
    C = H.centralizer(x, n_gen = 4, n_processes = 2)
    assert C.order() == 23
    assert all(z**-1 * x * z == x for z in C.generators)


@pytest.mark.general
@pytest.mark.slow
def test_global_n_processes_is_used():
    old = set_n_processes(2)
    try:
        x = rand_of_order(23)
        H = Gx0Subgroup([x])
        a = Xsp2_Co1('r', 'G_x0')
        b = x**-1 * a * x
        h = H.conjugate(a, b)
        assert h is not None and h**-1 * a * h == b
    finally:
        set_n_processes(old)


@pytest.mark.general
def test_fallback_without_multiprocessing(monkeypatch):
    # Simulate an operating system without multiprocessing support
    monkeypatch.setattr(parallel, "_multiprocessing", lambda: None)
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    a = Xsp2_Co1('r', 'G_x0')
    b = x**-1 * a * x
    h = H.conjugate(a, b, n_processes = 4)
    assert h is not None and h**-1 * a * h == b
    C = H.centralizer(x, n_gen = 3, n_processes = 4)
    assert C.order() == 23


@pytest.mark.general
@pytest.mark.slow
def test_shared_memory_orbit():
    # The first orbit is shared through shared memory; check the
    # mechanism directly, in this process.
    import numpy as np
    from mmgroup.general.orbit_lin2 import Orbit_Lin2
    from mmgroup.general.gx0_subgroup import _map_bitmatrix
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    with parallel.Workers(2) as w:
        table, gens = H._orbit0_data(w)
        assert isinstance(table, tuple) or isinstance(table, np.ndarray)
        if isinstance(table, tuple):
            table = parallel.attach_array(table)
        orb = Orbit_Lin2((table, gens), (_map_bitmatrix, None))
        for _ in range(50):
            v = random.getrandbits(24)
            assert orb.orbit_rep(v) == H._orbit0.orbit_rep(v)
            assert orb.orbit_size(v) == H._orbit0.orbit_size(v)
        del orb, table


@pytest.mark.general
@pytest.mark.slow
def test_shared_memory_too_small(monkeypatch):
    # Simulate a too small /dev/shm: there must be no bus error, and
    # the orbit must be sent to the workers by pickling instead.
    import os
    import numpy as np
    def no_space(fd, offset, length):
        raise OSError(28, "No space left on device")
    monkeypatch.setattr(os, "posix_fallocate", no_space, raising = False)
    with parallel.Workers(2) as w:
        if w.pool is not None:
            assert w.share(np.zeros(1000, dtype = np.uint32)) is None
    x = rand_of_order(23)
    H = Gx0Subgroup([x])
    a = Xsp2_Co1('r', 'G_x0')
    b = x**-1 * a * x
    h = H.conjugate(a, b, n_processes = 2)
    assert h is not None and h**-1 * a * h == b
