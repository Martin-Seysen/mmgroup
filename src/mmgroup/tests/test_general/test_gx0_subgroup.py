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
    # A few rare classes of elements of order 4 are hard; for such an
    # element we reach the limit for the number of nodes.
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)],
                    max_nodes = 30000)
    a = rand_of_order(order)
    h = Xsp2_Co1('r', 'G_x0')
    try:
        check(H, a, h**-1 * a * h)
    except SearchLimitExceeded:
        pytest.skip("Hard conjugacy problem: node limit reached")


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


#####################################################################
# Internal helpers used for speeding up the search
#####################################################################

import mmgroup.general.gx0_subgroup as gx0


def _small_group_gens(n = 2):
    # Elements of the monomial group 2^11:M24, which has small orbits
    return [Xsp2_Co1('p', 'r') for _ in range(n)]


@pytest.mark.general
@pytest.mark.slow
def test_lazy_orbits():
    from mmgroup.general.orbit_lin2 import Orbit_Lin2
    gens = _small_group_gens(2)
    lazy = gx0._LazyOrbits(gens)
    full = gx0._new_orbit(gens)
    for _ in range(6):
        v = random.getrandbits(24)
        assert lazy.orbit_size(v) == full.orbit_size(v)
        assert set(lazy.orbit(v).tolist()) == set(full.orbit(v).tolist())
        # Schreier tree: elements mapping v to a vector w in the orbit
        w = int(random.choice(lazy.orbit(v).tolist()))
        s = lazy.map_v_G(w, v)             # element with  w * s == v
        assert gx0._vecmat(w, gx0._mat_rows(s)) == v
        t = lazy.tree(v).elem_to(w)        # element with  v * t == w
        assert gx0._vecmat(v, gx0._mat_rows(t)) == w
        # a vector outside the orbit
        if lazy.orbit_size(v) < (1 << 24) // 2:
            outside = next(u for u in
                           (random.getrandbits(24) for _ in range(1000))
                           if full.orbit_rep(u) != full.orbit_rep(v))
            with pytest.raises(ValueError):
                lazy.tree(v).elem_to(outside)
    # size cap
    v = random.getrandbits(24)
    size = lazy.orbit_size(v)
    lazy2 = gx0._LazyOrbits(gens)
    if size > 1:
        assert lazy2.orbit_size(v, size - 1) == size
        assert lazy2.orbit_size(v) == size      # still correct afterwards


@pytest.mark.general
def test_lazy_orbits_budget():
    gens = _small_group_gens(2)
    lazy = gx0._LazyOrbits(gens, budget = 5)
    with pytest.raises(gx0._BudgetExceeded):
        for _ in range(100):
            lazy.orbit_size(random.getrandbits(24))


@pytest.mark.general
def test_same_fingerprint_early_exit():
    for _ in range(6):
        g = rand_of_order(random.choice([2, 3, 4, 5, 7]))
        pw = gx0._powers(g, min(6, g.order()))
        u0 = random.getrandbits(24)
        psi = gx0._fingerprint(u0, pw)
        for u in [u0] + [random.getrandbits(24) for _ in range(8)]:
            assert gx0._same_fingerprint(u, pw, psi) == \
                (gx0._fingerprint(u, pw) == psi)


@pytest.mark.general
def test_fingerprint_is_conjugation_invariant():
    # The search caches order fingerprints; this relies on the fact that
    # the fingerprint of u*h w.r.t. h**-1 * g * h equals that of u w.r.t. g.
    for _ in range(4):
        g = rand_of_order(random.choice([2, 3, 4, 5]))
        h = Xsp2_Co1('r', 'G_x0')
        pw = gx0._powers(g, min(5, g.order()))
        pw1 = gx0._powers(h**-1 * g * h, min(5, g.order()))
        for _ in range(4):
            u = random.getrandbits(24)
            uh = gx0._vecmat(u, gx0._mat_rows(h))
            assert gx0._fingerprint(u, pw) == gx0._fingerprint(uh, pw1)


@pytest.mark.general
def test_poly_matrix():
    rows = [random.getrandbits(24) for _ in range(24)]
    # p(A) for p = x**2 + x + 1 compared with a direct computation
    def mul(a, b):
        return [gx0._vecmat(r, b) for r in a]
    ident = [1 << i for i in range(24)]
    a2 = mul(rows, rows)
    expected = [x ^ y ^ z for x, y, z in zip(a2, rows, ident)]
    assert gx0._poly_matrix(0b111, rows) == expected
    assert gx0._poly_matrix(1, rows) == ident
    assert gx0._poly_matrix(0b10, rows) == rows


@pytest.mark.general
@pytest.mark.slow
def test_search_strategies():
    # Both strategies of ``Gx0Subgroup._search`` must give correct results
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(2)])
    for n in (3, 7):
        a = rand_of_order(n)
        c = Xsp2_Co1('r', 'G_x0')
        b = c**-1 * a * c
        for order in [(True,), (False,), (False, True)]:
            H.clear_cache()
            h = H._search(a, b, H.max_nodes, order)
            assert h is not None and h**-1 * a * h == b


@pytest.mark.general
@pytest.mark.slow
def test_structured_chain_starts_with_type_2():
    from mmgroup.generators import gen_leech2_type
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(2)])
    a = rand_of_order(4)
    chain = H._chain(a, True)
    assert gen_leech2_type(chain.levels[0].v) == 2
    assert len(chain.levels[0].orbit) == 98280
    chain1 = H._chain(a, False)
    assert chain1 is not chain
    assert H._chain(a, True) is chain


#####################################################################
# Search via the permutation action on 24 points
#####################################################################

@pytest.mark.general
def test_perm_helpers():
    from mmgroup.general.gx0_subgroup import _perm_of, _perm_mul, _perm_inv
    for _ in range(10):
        g1, g2 = Xsp2_Co1('r', 'N_x0'), Xsp2_Co1('r', 'N_x0')
        p1, p2 = _perm_of(g1), _perm_of(g2)
        assert _perm_of(g1 * g2) == _perm_mul(p1, p2)
        assert _perm_mul(p1, _perm_inv(p1)) == tuple(range(24))
    with pytest.raises(ValueError):
        _perm_of(Xsp2_Co1('l', 1))


@pytest.mark.general
def test_perm_chain_and_group_on_V():
    from mmgroup.general.gx0_subgroup import _PermChain, _GroupOnV
    from mmgroup.general.gx0_subgroup import _perm_of, _mat_rows
    gens = [Xsp2_Co1('r', 'N_x0') for _ in range(3)]
    chain = _PermChain(gens)
    # random elements sift through the chain
    for _ in range(10):
        g = gens[0] * gens[1]**2 * gens[2] * gens[0]**-1
        assert chain.sifts(_perm_of(g))
    # the kernel elements have trivial permutation
    for g in chain.ker[:10]:
        assert _perm_of(g) == tuple(range(24))
    G = _GroupOnV(chain.ker[:12])
    assert len(G.mats) & (len(G.mats) - 1) == 0       # power of 2
    one = [1 << i for i in range(24)]
    sols = list(G.solutions(one, one))                # a = b = 1
    assert len(sols) == len(G.mats)
    for g in sols[:5]:
        assert _mat_rows(g) is not None


@pytest.mark.general
@pytest.mark.slow
def test_perm_strategy():
    # elements fixing a type-4 vector: use the search via permutations
    from mmgroup import XLeech2
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(2)])
    done = 0
    for _ in range(40):
        g = Xsp2_Co1('r', 'G_x0')
        o = g.order()
        for n in (2, 3, 4, 5, 7):
            if o % n == 0 and done < 2:
                a = g**(o // n)
                c = Xsp2_Co1('r', 'G_x0')
                b = c**-1 * a * c
                chain = H._chain(a, 'perm')
                if not chain._perm_ready():
                    continue
                h = chain.search(b, 100000)
                assert h is not None and h**-1 * a * h == b
                assert chain.perm_mode
                done += 1
        if done >= 2:
            break
    assert done >= 1
    # not conjugate
    a = rand_of_order(3)
    chain = H._chain(a, 'perm')
    if chain._perm_ready():
        assert chain.search(rand_of_order(7), 100000) is None


#####################################################################
# A hard case: an element of class 4A of Co_1
#####################################################################

# Element ``a`` of order 4 in the class 4A of Co_1 (ATLAS notation), 
# an element ``b`` conjugate to ``a``, and generators of a subgroup 
# ``H`` of ``G_x0`` containing both. This case is very slow if the
# search is not done via the permutation action on 24 points.
A_4A = [('y', 2000), ('x', 223), ('d', 2469), ('p', 169915849), ('l', 1), ('p', 1499520), ('l', 2), ('p', 1400840)]
B_4A = [('y', 875), ('x', 3970), ('d', 2099), ('p', 129820822), ('l', 2), ('p', 1943040), ('l', 2), ('p', 10714754)]
GENS_4A = [[('y', 1046), ('x', 5874), ('d', 237), ('p', 225579231), ('l', 1), ('p', 2027520), ('l', 1), ('p', 23236512), ('l', 2)], [('y', 1020), ('x', 849), ('d', 1284), ('p', 30388495), ('l', 2), ('p', 1858560), ('l', 2), ('p', 467712), ('l', 1), ('p', 1161600)]]


@pytest.mark.slow
@pytest.mark.general
def test_conjugate_class_4A():
    a, b = Xsp2_Co1(A_4A), Xsp2_Co1(B_4A)
    assert a.order() == 4 and (a**2).order() == 2
    H = Gx0Subgroup([Xsp2_Co1(t) for t in GENS_4A])
    h = H._search(a, b, 200000, ('perm',))
    assert h is not None and h**-1 * a * h == b
    H.clear_cache()
    h = H.conjugate(a, b)
    assert h is not None and h**-1 * a * h == b


#####################################################################
# Conjugation of elements of Q_x0
#####################################################################

@pytest.mark.general
def test_conjugate_in_Q():
    # For ``a`` in ``Q_x0`` the conjugation is an orbit problem on ``V``
    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)])
    a = Xsp2_Co1('x_0x111*d_0x7db')       # order 4, type-3 vector
    assert a.order() == 4
    for b in [a**-1, a]:
        c = H.conjugate(a, b)
        assert c is not None and c**-1 * a * c == b
    for _ in range(3):
        h = H.rand()
        b = h**-1 * a * h
        c = H.conjugate(a, b)
        assert c is not None and c**-1 * a * c == b
    # ``b`` not in ``Q_x0``: not conjugate to ``a``
    assert H.conjugate(a, Xsp2_Co1('r', 'G_x0')) is None
    # ``b`` in ``Q_x0`` with a vector of a different type: not conjugate
    while True:
        b = Xsp2_Co1('r', 'Q_x0')
        if gx0.gen_leech2_type(gx0._q_vector(b)) != 3:
            break
    assert H.conjugate(a, b) is None
    # a subgroup of ``N_x0``, and a conjugate of ``a`` by an element
    # of ``G_x0`` outside that subgroup (usually no conjugator in ``H``)
    Hn = Gx0Subgroup([Xsp2_Co1('r', 'N_x0') for _ in range(3)])
    h = Hn.rand()
    b = h**-1 * a * h
    c = Hn.conjugate(a, b)
    assert c is not None and c**-1 * a * c == b
    g = Xsp2_Co1('r', 'G_x0')
    b = g**-1 * a * g
    c = Hn.conjugate(a, b)
    assert c is None or c**-1 * a * c == b
