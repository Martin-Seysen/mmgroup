r"""Subgroups of the group :math:`G_{x0}` given by generators

The group :math:`G_{x0}` has structure :math:`2^{1+24}.\mbox{Co}_1`. Its
elements are modelled by class ``Xsp2_Co1``. Such an element acts on the
Leech lattice mod 2, i.e. on the vector space :math:`V = \mbox{GF}_2^{24}`,
as an element of :math:`\mbox{Co}_1`; the kernel of that action is the
normal subgroup :math:`Q_{x0} = 2^{1+24}`.

Class ``Gx0Subgroup`` models a subgroup :math:`H` of :math:`G_{x0}`
given by a list of generators. Its main method ``conjugate`` takes two
elements :math:`a, b` of :math:`G_{x0}` (not necessarily in :math:`H`)
and finds an element :math:`h \in H` with :math:`h^{-1} a h = b`.

Algorithm
.........

Let :math:`\bar H` be the image of :math:`H` in
:math:`\mbox{GL}_2(24)`, and let :math:`K = H \cap Q_{x0}` be the kernel
of :math:`H \rightarrow \bar H`. We proceed in two steps.

1. *Action on* :math:`V`. We compute a stabilizer chain
   :math:`H = H_0 > H_1 > \ldots > H_k` of :math:`H` with respect to a
   sequence of base vectors :math:`v_0, \ldots, v_{k-1}` in :math:`V`,
   with :math:`H_{i+1}` the stabilizer of :math:`v_i` in :math:`H_i`,
   and :math:`H_k = K`. For a conjugator :math:`h = t \cdot s_{0}` with
   :math:`s_0 \in H_0` mapping :math:`v_0` to a vector :math:`w`, the
   element :math:`t \in H_1` must conjugate :math:`a` into
   :math:`b_1 = s_0 b s_0^{-1}`. This leads to a backtrack search
   over the possible images :math:`w` of :math:`v_0`, :math:`v_1`, ...
   Let :math:`p` be an annihilating polynomial of :math:`v_i` under
   :math:`\bar a`. Then :math:`w` must lie in the kernel of
   :math:`p(\bar b_i)`; the base vectors are chosen in small
   :math:`\bar a`-invariant subspaces of that form, so that the sets
   of candidates for :math:`w` are small. Candidates are filtered
   further by comparing the orbits of :math:`v_i \bar a^j` and
   :math:`w \bar b_i^j` under :math:`H`.

2. *Action on* :math:`Q_{x0}`. At the end of the chain we have to find
   an element :math:`t \in K` with :math:`t^{-1} a t = b_k`. Here
   :math:`a^{-1} b_k` must be an element :math:`r` of :math:`Q_{x0}`,
   and we have to solve :math:`a^{-1} t^{-1} a t = r` in the 2-group
   :math:`K \subset Q_{x0}`. The vector part of that equation is
   linear over :math:`\mbox{GF}_2`; the remaining sign
   :math:`\pm 1` is a polynomial of degree at most 2 in the free
   parameters, so a solution is found among the points of weight at
   most 2.

Correctness and randomization
.............................

Every element returned by ``conjugate`` has been verified exactly.
Generators of the stabilizers :math:`H_i` are computed as random
Schreier generators, see :cite:`HE05`, Section 4.1. There is a
small probability that these generators generate a proper subgroup
of the stabilizer. In that case ``conjugate`` may return ``None``
although :math:`a` and :math:`b` are conjugate in :math:`H`.
This probability can be reduced by increasing parameter
``n_stab_gen`` of the constructor.

Memory
......

An object of class ``Orbit_Lin2`` for the 24-dimensional space needs
about 128 MB. An instance of class ``Gx0Subgroup`` keeps one such
object (for the group :math:`H` itself); the objects for the
stabilizers are compressed after use.
"""

import random
import numpy as np
from random import randint, getrandbits, sample

from mmgroup import Xsp2_Co1, XLeech2, mat24
from mmgroup.generators import gen_leech2_type
from mmgroup.clifford12 import xsp2co1_isotropic_type4_span
from mmgroup.clifford12 import bitmatrix64_mul
from mmgroup.clifford12 import affine_rep_2_24_orbit_bfs
from mmgroup.clifford12 import affine_rep_2_24_orbit_word
from mmgroup.general.orbit_lin2 import Orbit_Lin2
from mmgroup.general.straight_line_program import StraightLineProgram
from mmgroup.general.parallel import resolve_n_processes, Workers
from mmgroup.general.parallel import attach_array


DIM = 24
IDENT = [1 << i for i in range(DIM)]
VMASK = (1 << DIM) - 1
ONE = Xsp2_Co1()
_IDENTITY_ROWS = [1 << _i for _i in range(24)]
NEG = Xsp2_Co1('x', 0x1000)      # the central element -1 of G_x0


#####################################################################
# Bit vectors and bit matrices
#####################################################################
# A vector in GF(2)^24 is an integer, a matrix is a list of 24 integers
# (the rows). The action is by right multiplication  v -> v * M.

def _vecmat(v, rows):
    r"""Return the product of vector ``v`` and the bit matrix ``rows``"""
    r = 0
    while v:
        low = v & -v
        r ^= rows[low.bit_length() - 1]
        v ^= low
    return r


def _matmul(a, b):
    return [_vecmat(row, b) for row in a]


def _mat_rows(g):
    r"""Return the action of an element ``g`` of ``G_x0`` on ``V``"""
    # ``leech_mod2_op`` calls the C function directly and is much faster
    # than ``as_compressed_Co1_bitmatrix``; both return the same matrix
    return (g.leech_mod2_op & 0xffffff).tolist()


def _apply_rows(arr, rows):
    r"""Multiply an array of vectors with a bit matrix

    Here ``arr`` is a numpy array of type ``uint32``. The function
    returns the array of the products of the entries of ``arr`` with
    the matrix given by ``rows``.
    """
    if len(arr) <= _APPLY_ROWS_C_LIMIT:
        # The C function is much faster for short arrays
        m = np.array(rows, dtype = np.uint64)
        return bitmatrix64_mul(arr.astype(np.uint64), m).astype(np.uint32)
    res = np.zeros(len(arr), dtype = np.uint32)
    for k, row in enumerate(rows):
        if row:
            res ^= ((arr >> np.uint32(k)) & np.uint32(1)) * np.uint32(row)
    return res


_APPLY_ROWS_C_LIMIT = 3000


def _eliminate(rows):
    r"""Gaussian elimination of a list of integers

    Return a pair ``(pivots, kernel)``. Here ``pivots`` maps a pivot
    bit to a pair ``(vector, combination)``, where ``combination`` is
    the bit mask of the rows that sum up to ``vector``.
    ``kernel`` is a list of bit masks of rows that sum up to zero.
    """
    piv, ker = {}, []
    for i, r in enumerate(rows):
        vec, comb = r, 1 << i
        while vec:
            p = vec.bit_length() - 1
            if p in piv:
                bv, bc = piv[p]
                vec ^= bv
                comb ^= bc
            else:
                piv[p] = (vec, comb)
                break
        else:
            ker.append(comb)
    return piv, ker


def _left_kernel(rows):
    r"""Return basis of the vectors ``v`` with ``v * rows = 0``"""
    return _eliminate(rows)[1]


def _solve_left(rows, target):
    r"""Solve  ``x * rows = target``  for a bit vector ``x``

    The function returns a pair ``(x, kernel)``, where ``kernel`` is
    a basis of the solutions of ``x * rows = 0``; or ``None`` if there
    is no solution.
    """
    piv, ker = _eliminate(rows)
    vec, comb = target, 0
    while vec:
        p = vec.bit_length() - 1
        if p not in piv:
            return None
        bv, bc = piv[p]
        vec ^= bv
        comb ^= bc
    return comb, ker


def _echelon(rows):
    r"""Return echelon basis of the span of ``rows``

    The result is a list of vectors with distinct leading bits, in
    order of descending leading bit.
    """
    piv = {}
    for r in rows:
        vec = r
        while vec:
            p = vec.bit_length() - 1
            if p in piv:
                vec ^= piv[p]
            else:
                piv[p] = vec
                break
    return [piv[p] for p in sorted(piv, reverse = True)]


def _in_span(v, ech):
    r"""Test if the vector ``v`` is in the span with echelon basis ``ech``"""
    for b in ech:
        if (v >> (b.bit_length() - 1)) & 1:
            v ^= b
    return v == 0


def _in_span_array(arr, ech):
    r"""Vectorized version of function ``_in_span``; return boolean array"""
    arr = arr.copy()
    for b in ech:
        p = np.uint32(b.bit_length() - 1)
        arr ^= ((arr >> p) & np.uint32(1)) * np.uint32(b)
    return arr == 0


def _span_array(basis):
    r"""Return array of all vectors in the span of a list of vectors"""
    arr = np.zeros(1, dtype = np.uint32)
    for b in basis:
        arr = np.concatenate((arr, arr ^ np.uint32(b)))
    return arr


def _random_in_span(basis, n):
    r"""Return array of ``n`` random vectors in the span of ``basis``"""
    masks = np.random.randint(0, 1 << len(basis), size = n,
        dtype = np.int64).astype(np.uint32)
    arr = np.zeros(n, dtype = np.uint32)
    for k, b in enumerate(basis):
        arr ^= ((masks >> np.uint32(k)) & np.uint32(1)) * np.uint32(b)
    return arr


#####################################################################
# Polynomials over GF(2), encoded as integers
#####################################################################

def _pdivmod(a, b):
    db = b.bit_length()
    q = 0
    while a.bit_length() >= db:
        shift = a.bit_length() - db
        q ^= 1 << shift
        a ^= b << shift
    return q, a


def _pmod(a, b):
    return _pdivmod(a, b)[1]


def _pmul(a, b):
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        b >>= 1
    return r


def _pgcd(a, b):
    while b:
        a, b = b, _pmod(a, b)
    return a


def _plcm(a, b):
    return _pdivmod(_pmul(a, b), _pgcd(a, b))[0]


_BIT_INDEX = np.arange(DIM, dtype = np.uint32)


def _poly_matrix(p, rows):
    r"""Return the matrix ``p(A)`` for a polynomial ``p`` and ``A = rows``

    The polynomial ``p`` is an integer, with bit ``k`` the coefficient
    of ``x**k``. The matrices are multiplied with numpy; this is much
    faster than multiplying python integers row by row.
    """
    n = len(rows)
    a = np.array(rows, dtype = np.uint32)
    A = ((a[:, None] >> _BIT_INDEX[None, :n]) & 1).astype(np.int32)
    I = np.eye(n, dtype = np.int32)
    res = np.zeros((n, n), dtype = np.int32)
    for bit in range(p.bit_length() - 1, -1, -1):
        res = (res @ A) & 1
        if (p >> bit) & 1:
            res ^= I
    packed = (res.astype(np.uint32) << _BIT_INDEX[None, :n]).sum(axis = 1)
    return [int(x) for x in packed]


def _vec_minpoly(v, rows):
    r"""Return the minimal polynomial of the vector ``v`` under a matrix

    This is the monic polynomial ``p`` of least degree with
    ``v * p(A) = 0``. The result is a polynomial encoded as an integer.
    """
    basis = {}
    x, j = v, 0
    while True:
        vec, comb = x, 1 << j
        while vec:
            p = vec.bit_length() - 1
            if p in basis:
                bv, bc = basis[p]
                vec ^= bv
                comb ^= bc
            else:
                basis[p] = (vec, comb)
                break
        else:
            return comb
        x = _vecmat(x, rows)
        j += 1


def _matrix_minpoly(rows):
    r"""Return the minimal polynomial of a bit matrix"""
    mu = 1
    for e in IDENT:
        mu = _plcm(mu, _vec_minpoly(e, rows))
    return mu


def _factor_poly(p):
    r"""Factor a polynomial of degree at most 24 over GF(2)

    Return a list of pairs ``(q, e)``, where ``q`` is an irreducible
    polynomial and ``e`` is its multiplicity. This is done by trial
    division, which is sufficient for the small degrees used here.
    """
    factors = []
    deg = 1
    while 2 * deg <= p.bit_length() - 1:
        for q in range(1 << deg, 1 << (deg + 1)):
            if 2 * deg > p.bit_length() - 1:
                break
            e = 0
            while True:
                quo, rem = _pdivmod(p, q)
                if rem:
                    break
                p, e = quo, e + 1
            if e:
                factors.append((q, e))
        deg += 1
    if p.bit_length() > 1:
        factors.append((p, 1))
    return factors


def _invariant_subspaces(rows):
    r"""Return list of bases of certain subspaces invariant under ``A``

    Let ``mu`` be the minimal polynomial of the matrix ``A = rows`` and
    let ``q`` run over products of irreducible factors of ``mu``. The
    function returns the kernels of ``q(A)`` as a list of vector
    bases, ordered by increasing dimension. The last entry is
    the whole space.
    """
    mu = _matrix_minpoly(rows)
    factors = _factor_poly(mu)
    polys = []
    for q, e in factors:
        for k in range(1, e + 1):
            qk = 1
            for _ in range(k):
                qk = _pmul(qk, q)
            polys.append(qk)
    if 1 < len(factors) <= 6:
        for mask in range(1, 1 << len(factors)):
            sel = [f for i, f in enumerate(factors) if (mask >> i) & 1]
            if len(sel) > 1:
                r = 1
                for q, e in sel:
                    for _ in range(e):
                        r = _pmul(r, q)
                polys.append(r)
    result, seen = [], set()
    for q in polys:
        ker = _left_kernel(_poly_matrix(q, rows))
        key = tuple(sorted(ker))
        if 0 < len(ker) < DIM and key not in seen:
            seen.add(key)
            result.append(ker)
    result.sort(key = len)
    result.append(list(IDENT))
    return result


#####################################################################
# Elements of Q_x0 and random elements
#####################################################################

def _q_vector(q):
    r"""Return the vector part of an element of :math:`Q_{x0}`

    This is the image of ``q`` in the Leech lattice mod 2, as an
    integer. The function raises ``ValueError`` if ``q`` is not
    in :math:`Q_{x0}`.
    """
    return int(XLeech2(q).value) & VMASK


class _ProductReplacement:
    r"""Generate pseudo-random elements of a group given by generators

    This implements the product replacement algorithm as described
    in the documentation of class ``Random_Subgroup`` in module
    ``mmgroup.general.orbit_lin2``.
    """
    def __init__(self, generators, r = 12, n_init = 80):
        gens = list(generators)
        assert len(gens) > 0
        r = max(r, len(gens))
        self.x = [gens[i % len(gens)] for i in range(r)]
        self.acc = gens[0] ** 0
        for _ in range(n_init):
            self.rand()

    def rand(self):
        n = len(self.x)
        i = randint(0, n - 1)
        j = randint(0, n - 2)
        if j >= i:
            j += 1
        e = randint(0, 1)
        xj = self.x[j] ** (-1 if randint(0, 1) else 1)
        if e:
            self.x[i] = self.x[i] * xj
        else:
            self.x[i] = xj * self.x[i]
        self.acc = self.acc * self.x[i] if randint(0, 1) else \
            self.x[i] * self.acc
        return self.acc


def _powers(g, n):
    r"""Return the list ``[g**0, g**1, ..., g**(n-1)]``"""
    res = [g**0]
    for _ in range(1, n):
        res.append(res[-1] * g)
    return res


def _fingerprint(u, powers):
    r"""Order fingerprint of a vector ``u`` in ``V`` w.r.t. an element ``g``

    ``powers`` is the list of the first powers of ``g``. Let ``x`` be a
    lift of ``u`` to ``Q_x0``. The fingerprint is the unordered pair of
    the tuples of the orders of ``x * g**e`` and ``-x * g**e``. If
    ``g1 = h**-1 * g * h`` then ``u`` w.r.t. ``g`` and ``u * h`` w.r.t.
    ``g1`` have the same fingerprint (Lemma 16 in Dietrich, Lee, Pisani,
    Rizzoli, "Finding 59:29 in the Monster", arXiv:2607.28900).
    """
    x = Xsp2_Co1(XLeech2(u))
    xz = x * NEG
    t1 = tuple((x * p).order() for p in powers)
    t2 = tuple((xz * p).order() for p in powers)
    return frozenset((t1, t2))


def _same_fingerprint(u, powers, psi):
    r"""Test ``_fingerprint(u, powers) == psi``, stopping early

    Here ``psi`` is a frozenset with one or two tuples of orders. The
    orders are computed one by one, and the computation stops as soon
    as the orders computed so far cannot be the start of a tuple of
    ``psi``. Most candidates are rejected after one or two orders.
    """
    x = Xsp2_Co1(XLeech2(u))
    alive = list(psi)
    t1 = []
    for e, p in enumerate(powers):
        o = (x * p).order()
        t1.append(o)
        alive = [t for t in alive if t[e] == o]
        if not alive:
            return False
    t1 = tuple(t1)
    # Now ``t1`` is in ``psi``. The other tuple of ``psi`` (or ``t1``
    # again if ``psi`` has one element) must be the tuple for ``-x``.
    others = [t for t in psi if t != t1]
    target = others[0] if others else t1
    xz = x * NEG
    for e, p in enumerate(powers):
        if (xz * p).order() != target[e]:
            return False
    return True


def _map_bitmatrix(g):
    return g.as_compressed_Co1_bitmatrix()


def _orbit_generators(generators, n_max):
    r"""Select generators for an ``Orbit_Lin2`` object

    The time for computing an orbit object is proportional to the
    number of generators, and only the action on ``V`` matters. So we
    select at most ``n_max`` generators with distinct nontrivial
    matrices from the list ``generators``.
    """
    seen, out = set(), []
    for g in generators:
        key = tuple(_mat_rows(g))
        if key != tuple(IDENT) and key not in seen:
            seen.add(key)
            out.append(g)
            if len(out) >= n_max:
                break
    return out


def _new_orbit(generators):
    orb = Orbit_Lin2(_map_bitmatrix, generators)
    orb._finalize()
    return orb


#####################################################################
# Stabilizer chain with respect to an element a
#####################################################################

class SearchLimitExceeded(RuntimeError):
    r"""Raised by ``Gx0Subgroup.conjugate`` if ``max_nodes`` is exceeded"""


class _BudgetExceeded(Exception):
    r"""Raised when the computation of orbits by search gets too long"""


class _Tree:
    r"""Schreier tree of the orbit of a vector ``v`` under a group

    The tree is computed by breadth-first search. Method ``elem_to(w)``
    returns an element ``s`` of the group with ``v * s == w``.
    """
    def __init__(self, lazy, v):
        arr = lazy.orbit(v)
        self.gens = lazy.gens
        self.sarr = sarr = np.sort(arr)
        n = len(sarr)
        # ``pos`` maps a vector in the orbit to its index in ``sarr``
        pos = lazy.position_table()
        pos[sarr] = np.arange(n, dtype = np.int32)
        seen = np.zeros(n, dtype = np.bool_)
        self.par = par = np.full(n, -1, dtype = np.int32)
        self.gid = gid = np.zeros(n, dtype = np.int16)
        self.root = root = int(pos[v])
        seen[root] = True
        fv = np.array([v], dtype = np.uint32)
        fl = np.array([root], dtype = np.int64)
        while len(fv):
            nv, nl = [], []
            for k in range(len(self.gens)):
                loc = pos[lazy.image(k, fv)]
                m = ~seen[loc]
                if m.any():
                    u, idx = np.unique(loc[m], return_index = True)
                    seen[u] = True
                    par[u] = fl[m][idx]
                    gid[u] = k
                    nv.append(sarr[u])
                    nl.append(u)
            if not nv:
                break
            fv = np.concatenate(nv)
            fl = np.concatenate(nl)
        pos[sarr] = 0

    def elem_to(self, w):
        loc = int(np.searchsorted(self.sarr, w))
        if loc >= len(self.sarr) or int(self.sarr[loc]) != w:
            raise ValueError("Vector not in orbit")
        path = []
        while loc != self.root:
            path.append(int(self.gid[loc]))
            loc = int(self.par[loc])
        res = ONE
        for k in reversed(path):
            res = res * self.gens[k]
        return res


class _LazyOrbits:
    r"""Orbits of a group on ``V``, computed on demand by search

    The group is given by a list ``gens`` of generators. An object of
    class ``Orbit_Lin2`` computes the orbits of **all** vectors in
    ``V``, which takes about a second even for a small group. If we
    need the orbits of a few vectors only and these orbits are small,
    it is much faster to compute just these orbits by a breadth-first
    search. This class provides the methods of ``Orbit_Lin2`` that are
    used for building a stabilizer chain, as far as they are needed there.
    The total number of vectors visited is limited by ``budget``;
    if that limit is exceeded then an exception ``_BudgetExceeded``
    is raised.
    """
    BUDGET = 1 << 24

    def __init__(self, gens, budget = None):
        self.gens = list(gens)
        self.tabs = []
        for g in self.gens:
            rows = _mat_rows(g)
            tab = []
            for k in range(3):
                t = np.zeros(1, dtype = np.uint32)
                for r in rows[8*k : 8*k + 8]:
                    t = np.concatenate((t, t ^ np.uint32(r)))
                tab.append(t)
            self.tabs.append(tab)
        self.lab = np.zeros(1 << DIM, dtype = np.int32)
        self._pos = None
        self.arrs = []
        self.trees = {}
        self.budget = self.BUDGET if budget is None else budget
        self.used = 0

    def image(self, k, f):
        r"""Image of the uint32 array ``f`` under generator number ``k``"""
        t0, t1, t2 = self.tabs[k]
        return t0[f & 255] ^ t1[(f >> 8) & 255] ^ t2[f >> 16]

    def _orbit_id(self, v, cap = None):
        r"""Return the (positive) number of the orbit of ``v``

        If ``cap`` is given and the orbit has more than ``cap`` vectors
        then the search is aborted and 0 is returned.
        """
        lab = self.lab
        oid = int(lab[v])
        if oid:
            return oid
        oid = len(self.arrs) + 1
        lab[v] = oid
        frontier = np.array([v], dtype = np.uint32)
        parts = [frontier]
        n_vis = 1
        while True:
            nxt = []
            for k in range(len(self.gens)):
                img = self.image(k, frontier)
                new = img[lab[img] == 0]
                if len(new):
                    new = np.unique(new)
                    lab[new] = oid
                    nxt.append(new)
            if not nxt:
                break
            frontier = nxt[0] if len(nxt) == 1 else np.concatenate(nxt)
            parts.append(frontier)
            self.used += len(frontier)
            n_vis += len(frontier)
            if self.used > self.budget:
                raise _BudgetExceeded()
            if cap is not None and n_vis > cap:
                lab[np.concatenate(parts)] = 0      # undo the labelling
                return 0
        self.arrs.append(np.concatenate(parts))
        return oid

    def position_table(self):
        r"""Return a zeroed table of size ``2**24`` for temporary use"""
        if self._pos is None:
            self._pos = np.zeros(1 << DIM, dtype = np.int32)
        return self._pos

    def orbit(self, v):
        return self.arrs[self._orbit_id(v) - 1]

    def orbit_size(self, v, cap = None):
        r"""Return the size of the orbit of ``v``, or ``cap + 1`` if larger"""
        oid = self._orbit_id(v, cap)
        return cap + 1 if oid == 0 else len(self.arrs[oid - 1])

    def mul_v_g(self, v, g):
        return _vecmat(v, _mat_rows(g))

    def map_v_G(self, img, v):
        r"""Return ``s`` in the group with ``img * s == v``"""
        tree = self.trees.get(v)
        if tree is None:
            tree = self.trees[v] = _Tree(self, v)
        return tree.elem_to(img) ** -1

    def tree(self, v):
        self.orbit(v)
        tree = self.trees.get(v)
        if tree is None:
            tree = self.trees[v] = _Tree(self, v)
        return tree


def _flatten(rows):
    r"""Return a bit matrix as one integer"""
    x = 0
    for i, r in enumerate(rows):
        x |= r << (24 * i)
    return x


def _tail_generators(gens, max_rank = 12):
    r"""Check if a group acts on ``V`` as a group of maps ``1 + N``

    Let ``gens`` be a list of elements of ``G_x0``, with the matrices
    ``1 + N_j`` on ``V``. If ``N_j * N_k = 0`` for all ``j, k`` then
    the matrices of the group generated by these elements are the
    matrices ``1 + N``, where ``N`` is any sum of some of the ``N_j``.
    This holds e.g. for the subgroup ``2**11`` of the stabilizer
    ``2**11 : M_24`` in ``Co_1`` of a type-4 vector.

    In this case the function returns a list of pairs ``(g, N)``
    for some of the ``g`` in ``gens``, such that the ``N`` are a basis
    of the space of all ``N_j``. Otherwise (or if that space has
    dimension greater than ``max_rank``) it returns ``None``.
    """
    piv, sel = {}, []
    for g in gens:
        rows = _mat_rows(g)
        N = [r ^ (1 << i) for i, r in enumerate(rows)]
        vec = _flatten(N)
        while vec:
            p = vec.bit_length() - 1
            if p in piv:
                vec ^= piv[p]
            else:
                piv[p] = vec
                sel.append((g, N))
                break
        if len(sel) > max_rank:
            return None
    for _, N1 in sel:
        for _, N2 in sel:
            if any(_matmul(N1, N2)):
                return None
    return sel


#####################################################################
# Permutation part of the stabilizer of a type-4 vector
#####################################################################
# The stabilizer of the standard type-4 vector Omega in G_x0 is the
# group N_x0 = 2**(1+24).2**11.M_24 generated by the elements
# with tags 'x', 'y', 'd', 'p'. An element of N_x0 maps to a
# permutation of 24 points in M_24; this is the permutation given by
# its (unique) tag 'p'. The kernel of that map is E = 2**(1+24).2**11.

_IDENT_PERM = tuple(range(24))


def _perm_of(g):
    r"""Return the permutation of the 24 points of an element of N_x0

    Raise ``ValueError`` if ``g`` is not in ``N_x0``.
    """
    p = None
    for tag, val in g.as_tuples():
        if tag == 'p':
            if p is not None:
                raise ValueError("Element not in N_x0")
            p = val
        elif tag not in 'xyd':
            raise ValueError("Element not in N_x0")
    if p is None:
        return _IDENT_PERM
    return tuple(mat24.m24num_to_perm(p))


def _perm_mul(p, q):
    r"""Product ``p * q`` of permutations (``p`` is applied first)"""
    return tuple([q[x] for x in p])


def _perm_inv(p):
    r = [0] * 24
    for i, x in enumerate(p):
        r[x] = i
    return tuple(r)


def _cycle_lengths(p):
    r"""Return the list of the lengths of the cycles containing a point"""
    res = [0] * 24
    for x in range(24):
        if not res[x]:
            cyc, y = [x], p[x]
            while y != x:
                cyc.append(y)
                y = p[y]
            for y in cyc:
                res[y] = len(cyc)
    return res


def _tail_solutions(tail, a_rows, b_rows, rnd = False, a_n = None):
    r"""Solve  ``a * (1 + N) = (1 + N) * b``  for ``N`` in a space

    Here ``tail`` is a list of pairs ``(g, N_g)`` as returned by function
    ``_tail_generators``, and ``a_rows``, ``b_rows`` are bit matrices.
    ``a_n`` may be the list of the flattened products ``a * N_g``.
    The function yields the elements ``g`` (products of the elements
    ``g`` in ``tail``) with matrix ``1 + N``  that satisfy the equation.
    """
    if not tail:
        if b_rows == a_rows:
            yield ONE
        return
    if a_n is None:
        a_n = [_flatten(_matmul(a_rows, N)) for _, N in tail]
    cols = [an ^ _flatten(_matmul(N, b_rows))
            for an, (_, N) in zip(a_n, tail)]
    piv, ker = _eliminate(cols)
    vec, comb = _flatten(a_rows) ^ _flatten(b_rows), 0
    while vec:
        p = vec.bit_length() - 1
        if p not in piv:
            return                  # no solution
        bv, bc = piv[p]
        vec ^= bv
        comb ^= bc
    k = len(ker)
    order = random.sample(range(1 << k), 1 << k) if rnd \
        else range(1 << k)
    for t in order:
        mask = comb
        for i in range(k):
            if (t >> i) & 1:
                mask ^= ker[i]
        g = ONE
        for j, (gj, _) in enumerate(tail):
            if (mask >> j) & 1:
                g = g * gj
        rows = _mat_rows(g)
        assert _matmul(a_rows, rows) == _matmul(rows, b_rows)
        yield g


class _GroupOnV:
    r"""A small group of elements of ``G_x0`` acting on ``V``

    The group is given by a list of generators. We compute the list of
    all the matrices of the group on ``V`` (as a numpy array of shape
    ``(n, 24)``) together with a word in the generators for each matrix.
    This is used for the kernel ``E`` of the action of
    ``N_x0`` on the 24 points modulo ``Q``, which acts on ``V`` as an
    elementary abelian group of order at most ``2**11``. Raises
    ``ValueError`` if the group has more than ``MAX_SIZE`` matrices.
    """
    MAX_SIZE = 1 << 12

    def __init__(self, gens):
        ident = np.array([[1 << i for i in range(24)]], dtype = np.uint32)
        self.mats = ident
        self.words = [()]
        self.basis = []
        self.basis_rows = []
        known = {ident[0].tobytes()}
        for g in gens:
            rows = _mat_rows(g)
            key = np.array(rows, dtype = np.uint32).tobytes()
            if key in known:
                continue
            self.basis.append(g)
            self.basis_rows.append(rows)
            changed = True
            while changed:
                changed = False
                for j, R in enumerate(self.basis_rows):
                    new = self._times(self.mats, R)
                    for t in range(len(new)):
                        k = new[t].tobytes()
                        if k not in known:
                            known.add(k)
                            self.mats = np.vstack([self.mats, new[t:t+1]])
                            self.words.append(self.words[t] + (j,))
                            changed = True
                    if len(self.mats) > self.MAX_SIZE:
                        raise ValueError("Group too large")

    @staticmethod
    def _times(mats, rows):
        r"""Multiply all matrices in ``mats`` from the right by ``rows``"""
        res = np.zeros_like(mats)
        for i in range(24):
            res[:, i] = _apply_rows(mats[:, i].copy(), rows)
        return res

    def solutions(self, a_rows, b_rows, rnd = False):
        r"""Yield the elements ``g`` of the group with ``a * g = g * b``"""
        M = self.mats
        ok = np.ones(len(M), dtype = np.bool_)
        for i in range(24):
            lhs = np.zeros(len(M), dtype = np.uint32)
            r = a_rows[i]
            while r:
                low = r & -r
                lhs ^= M[:, low.bit_length() - 1]
                r ^= low
            rhs = _apply_rows(M[:, i].copy(), b_rows)
            ok &= (lhs == rhs)
            if not ok.any():
                return
        idx = np.nonzero(ok)[0].tolist()
        if rnd:
            random.shuffle(idx)
        for t in idx:
            g = ONE
            for j in self.words[t]:
                g = g * self.basis[j]
            yield g


class _PermLevel:
    __slots__ = ('beta', 'trans')


class _PermChain:
    r"""Stabilizer chain of a subgroup of ``N_x0`` acting on 24 points

    The group is given by a list of elements of ``N_x0`` (class
    ``Xsp2_Co1``). The chain is computed by the random Schreier-Sims
    method; the transversals contain group elements as well as the
    corresponding permutations. After construction, attribute ``ker``
    contains a list of elements of the kernel of the action on the
    24 points; they generate that kernel (with high probability).
    """
    N_GEN = 30
    N_CHECK = 25

    def __init__(self, gens):
        if not gens:
            raise ValueError("Empty list of generators")
        n_gen = self.N_GEN
        for _ in range(4):
            if self._build(gens, n_gen):
                return
            n_gen *= 2
        raise ValueError("Cannot compute permutation chain")

    def _build(self, gens, n_gen):
        self.levels, self.ker = [], []
        cur = [g for g in gens if _perm_of(g) != _IDENT_PERM]
        self.ker = [g for g in gens if _perm_of(g) == _IDENT_PERM]
        while cur:
            perms = [_perm_of(g) for g in cur]
            # base point: a moved point with a large orbit
            best, best_orb = None, []
            for x in range(24):
                if all(p[x] == x for p in perms):
                    continue
                orb, seen = [x], {x}
                for y in orb:
                    for p in perms:
                        if p[y] not in seen:
                            seen.add(p[y])
                            orb.append(p[y])
                if len(orb) > len(best_orb):
                    best, best_orb = x, orb
            lev = _PermLevel()
            lev.beta = best
            lev.trans = {best: (_IDENT_PERM, ONE)}
            for x in best_orb:
                px, ex = lev.trans[x]
                for p, g in zip(perms, cur):
                    y = p[x]
                    if y not in lev.trans:
                        lev.trans[y] = (_perm_mul(px, p), ex * g)
            self.levels.append(lev)
            pr = _ProductReplacement(cur)
            new = []
            for _ in range(n_gen):
                r = pr.rand()
                pt, et = lev.trans[_perm_of(r)[best]]
                x = r * et**-1
                if _perm_of(x) == _IDENT_PERM:
                    self.ker.append(x)
                else:
                    new.append(x)
            cur = new
        # check the chain with random elements of the group
        pr = _ProductReplacement(list(gens))
        for _ in range(self.N_CHECK):
            r = pr.rand()
            if not self.sifts(_perm_of(r)):
                return False
        return True

    def sifts(self, p):
        for lev in self.levels:
            t = lev.trans.get(p[lev.beta])
            if t is None:
                return False
            p = _perm_mul(p, _perm_inv(t[0]))
        return p == _IDENT_PERM

    def solutions(self, pa, pb, len_a, len_b, rnd = False, count = None):
        r"""Yield all pairs ``(perm, element)`` with ``pa * z == z * pb``

        Here ``z`` is in the group; ``len_a`` and ``len_b`` are
        the lists of the cycle lengths of ``pa`` and ``pb``. The function
        ``count`` is called for every node of the search tree.
        """
        levels = self.levels
        n = len(levels)

        def rec(i, g, chosen, m, used):
            if count is not None:
                count()
            if i == n:
                if _perm_mul(pa, g) == _perm_mul(g, pb):
                    z = ONE
                    for et in reversed(chosen):
                        z = z * et
                    yield g, z
                return
            lev = levels[i]
            beta = lev.beta
            keys = list(lev.trans)
            if rnd:
                random.shuffle(keys)
            for x in keys:
                c = g[x]
                if len_b[c] != len_a[beta]:
                    continue
                if beta in m:
                    if m[beta] != c:
                        continue
                    m1, used1 = m, used
                else:
                    if c in used:
                        continue
                    m1, used1 = dict(m), set(used)
                    ok, u, v = True, beta, c
                    for _ in range(len_a[beta]):
                        if u in m1:
                            if m1[u] != v:
                                ok = False
                                break
                        elif v in used1:
                            ok = False
                            break
                        else:
                            m1[u] = v
                            used1.add(v)
                        u, v = pa[u], pb[v]
                    if not ok:
                        continue
                pt, et = lev.trans[x]
                yield from rec(i + 1, _perm_mul(pt, g), chosen + [et], m1, used1)

        yield from rec(0, _IDENT_PERM, [], {}, set())


class _Level:
    r"""One level of a stabilizer chain

    Attributes:

    ``orb``:    object of class ``Orbit_Lin2`` for the group ``H_i``
                (compressed, except for level 0)
    ``v``:      the base vector ``v_i``
    ``orbit``:  sorted array of the orbit of ``v`` under ``H_i``
    ``poly``:   the least polynomial ``g`` with ``v * g(a)`` in the
                subspace ``M_i`` spanned by the vectors
                ``v_l * a**j``, ``l < i``
    ``mcomb``:  list of pairs ``(l, j)`` such that ``v * g(a)`` is the
                sum of the vectors ``v_l * a**j``
    ``rels``:   a basis of the linear relations between the vectors
                ``v_l * a**j``, ``l < i``; each relation is a list of
                pairs ``(l, j)`` of vectors that sum up to zero
    ``dim``:    the dimension of the kernel of ``g(a)``
    ``pa``:     list of the vectors ``v * a**j``, ``0 <= j <= period``
    ``la``:     list of the orbit representatives of ``pa`` in ``H``
    ``period``: smallest ``j > 0`` with ``v * a**j == v``
    ``to_rep``: element of ``H_i`` mapping ``v`` to the representative
                of its orbit
    ``sig``:    signature of ``v`` with respect to ``a``
    ``probes``: list of triples ``(l, j, orbit)``. Here ``orbit`` is the
                sorted orbit of ``v + v_l * a**j`` under ``H_i``. The image
                ``w`` of ``v`` must satisfy that ``w`` plus the image of
                ``v_l * a**j`` is in that orbit.
    """
    __slots__ = ('orb', 'tree', 'v', 'orbit', 'poly', 'mcomb', 'rels', 'dim',
                 'pa', 'la', 'period', 'to_rep', 'sig', 'probes', 'psi0',
                 'psi_probes')


class _ConjugacySearch:
    r"""Stabilizer chain of a group ``H`` adapted to an element ``a``

    The base vectors of the chain depend on the matrix of ``a`` only.
    Method ``search`` finds an element ``h`` of ``H`` with
    ``h**-1 * a * h == b`` for a given ``b``.

    Suppose that ``t`` conjugates ``a`` into ``b_i`` and fixes the base
    vectors ``v_l``, ``l < i``. Then ``t`` maps ``v_l * a**j`` to
    ``v_l * b_i**j``. So ``t`` induces a linear map on the space
    ``M_i`` spanned by the vectors ``v_l * a**j``. This map determines
    the image of ``v_i`` up to an affine subspace, see class ``_Level``.
    """
    def __init__(self, H, a, structured = True):
        self.H = H
        self.a = a
        self.structured = structured is True
        self.perm_requested = (structured == 'perm')
        self.a_rows = _mat_rows(a)
        self.orb0 = None            # Orbit_Lin2 object for H, may be None
        self.levels = []
        self.K_basis = []
        self.sig_polys = self._signature_polys()
        self.a_powers = _powers(a, min(self.N_ORDER_EXP, a.order()))
        self.nodes = 0
        self.max_nodes = None
        self._b0_powers, self._fp_cache = None, {}
        self.tail_level, self.tail = None, []
        self._pd, self.perm_mode = None, False
        self._perm_cand_key, self._perm_cand, self._perm_fp = None, [], {}
        self._build(H)

    # ------------------------------------------------------------
    # construction of the chain
    # ------------------------------------------------------------

    def _choose_base_vector(self, orb, subspaces):
        r"""Choose a base vector for a level of the chain

        We select the first subspace in the list ``subspaces`` that
        contains a vector moved by the group, and in that subspace
        a vector with a large orbit. This keeps the chain short. The
        number of candidates for the image of the vector is bounded
        by the size of the subspace and by the size of the orbit. If
        the subspace is large (dimension > 17) then we restrict
        the orbit size to ``2**17`` if possible.
        """
        if self.structured:
            v = self._choose_structured_vector(orb, subspaces)
            if v is not None:
                return v
        if isinstance(orb, _LazyOrbits):
            return self._choose_base_vector_lazy(orb, subspaces)
        for ker in subspaces:
            if len(ker) <= 16:
                arr = _span_array(ker)[1:]
            else:
                arr = np.unique(_random_in_span(ker, 20000))
                arr = arr[arr != 0]
            cap = (1 << 17) if len(ker) > 17 else None
            best, best_size = None, 1
            small, small_size = None, None
            for v in arr.tolist():
                size = orb.orbit_size(v)
                if size <= 1:
                    continue
                if cap is None or size <= cap:
                    if size > best_size:
                        best, best_size = v, size
                if small is None or size < small_size:
                    small, small_size = v, size
            if best is None:
                best = small
            if best is not None:
                return best
        return None

    N_STRUCT_SAMPLE = 100000    # random vectors tried for a type-2 vector
    N_STRUCT_PICK = 40          # candidates whose orbits are computed

    def _has_type4_pair(self):
        t2 = [lv.v for lv in self.levels if gen_leech2_type(lv.v) == 2]
        return any(gen_leech2_type(p ^ q) == 4
                   for i, p in enumerate(t2) for q in t2[i+1:])

    def _choose_structured_vector(self, orb, subspaces):
        r"""Choose a base vector following the structure of :math:`G_{x0}`

        The first base vector is a type-2 vector :math:`v_1`. Its
        stabilizer in :math:`G_{x0}` is related to :math:`Co_2`, which
        operates on the 22-dimensional space :math:`v_1^\perp / v_1`.
        The next base vector is a type-2 vector :math:`v_2`, such that
        :math:`v_1 + v_2` has type 4. Then the type-4 vector
        :math:`w = v_1 + v_2` is fixed, so that the remaining group is
        a subgroup of :math:`2^{k}.M_{24}`. That group stabilizes the
        12-dimensional isotropic space :math:`Y` corresponding to
        :math:`w`, and it acts on :math:`Y` as a subgroup of
        :math:`M_{24}`. Then the next base vectors are taken from
        :math:`Y`, where all orbits are small. As usual, we take
        vectors in the invariant subspaces of ``a`` and orbits that
        are not too large.

        The function returns ``None`` if no such vector is found; then
        the generic method is used.
        """
        ty = lambda x: gen_leech2_type(int(x))
        lazy = isinstance(orb, _LazyOrbits)
        cap = (1 << 17)

        def pick(cands):
            best, best_size = None, 1
            for v in cands:
                size = orb.orbit_size(v, cap) if lazy \
                    else orb.orbit_size(v)
                if size > best_size:
                    best, best_size = v, size
            return best

        fixed = [lv.v for lv in self.levels]
        t2 = [x for x in fixed if ty(x) == 2]
        pair = None
        for i, p in enumerate(t2):
            for q in t2[i+1:]:
                if ty(p ^ q) == 4:
                    pair = (p, q)
                    break
            if pair:
                break
        if pair:
            data = np.zeros(24, dtype = np.uint32)
            d = xsp2co1_isotropic_type4_span(pair[0] ^ pair[1], data, 0)
            if d < 0 or (d & 0xff) != 12:
                return None
            Y = _span_array([int(x) for x in data[:12]])[1:]
            for ker in subspaces:
                arr = Y[_in_span_array(Y, _echelon(ker))]
                if len(arr) == 0:
                    continue
                arr = arr.astype(np.uint32)
                if lazy:
                    moved = np.zeros(len(arr), dtype = np.bool_)
                    for k in range(len(orb.gens)):
                        moved |= orb.image(k, arr) != arr
                    arr = arr[moved]
                if len(arr) == 0:
                    continue
                if len(arr) > self.N_STRUCT_PICK:
                    arr = arr[np.random.permutation(len(arr))
                              [:self.N_STRUCT_PICK]]
                v = pick(arr.tolist())
                if v is not None:
                    return v
            return None
        for ker in subspaces:
            if len(ker) <= 16:
                arr = _span_array(ker)[1:]
            else:
                arr = np.unique(_random_in_span(ker, self.N_STRUCT_SAMPLE))
                arr = arr[arr != 0]
            c = [x for x in arr.tolist() if ty(x) == 2]
            if t2:
                c = [x for x in c if ty(x ^ t2[0]) == 4]
            if c:
                random.shuffle(c)
                v = pick(c[:self.N_STRUCT_PICK])
                if v is not None:
                    return v
        return None

    N_SAMPLE_TOP = 24       # candidates with large orbits under H
    N_SAMPLE_RND = 24       # additional random candidates

    def _choose_base_vector_lazy(self, orb, subspaces):
        r"""Variant of ``_choose_base_vector`` for lazy orbit objects

        Computing the orbit sizes of all vectors in a subspace by search
        is too slow. The orbit of a vector under the current group is
        contained in its orbit under ``H``. So we compute the orbits
        of the vectors with large orbits under ``H`` and of some random
        vectors, and take the best one.
        """
        for ker in subspaces:
            if len(ker) <= 16:
                arr = _span_array(ker)[1:]
            else:
                arr = np.unique(_random_in_span(ker, 20000))
                arr = arr[arr != 0]
            arr = arr.astype(np.uint32)
            moved = np.zeros(len(arr), dtype = np.bool_)
            for k in range(len(orb.gens)):
                moved |= orb.image(k, arr) != arr
            arr = arr[moved]
            if len(arr) == 0:
                continue
            size0 = np.array([self.orb0.orbit_size(x) for x in arr.tolist()])
            order = np.argsort(-size0, kind = 'stable')
            cands = arr[order[:self.N_SAMPLE_TOP]].tolist()
            cands += arr[np.random.randint(0, len(arr),
                self.N_SAMPLE_RND)].tolist()
            cap = (1 << 17) if len(ker) > 17 else None
            best, best_size = None, 1
            small, small_size = None, None
            for v in cands:
                if best is not None and orb.used > orb.budget // 4:
                    break           # enough work; take the best so far
                size = orb.orbit_size(v)
                if size <= 1:
                    continue
                if cap is None or size <= cap:
                    if size > best_size:
                        best, best_size = v, size
                if small is None or size < small_size:
                    small, small_size = v, size
            if best is None:
                best = small
            if best is not None:
                return best
        return None

    def _signature_polys(self):
        r"""Return polynomials ``f`` used for testing images of vectors

        These are the powers ``q**k`` of the irreducible factors ``q`` of
        the minimal polynomial of ``a``. A conjugator maps the kernel and
        the image of ``f(a)`` to the kernel and the image of ``f(b)``.
        """
        polys = []
        for q, e in _factor_poly(_matrix_minpoly(self.a_rows)):
            f = 1
            for _ in range(e):
                f = _pmul(f, q)
                polys.append(f)
        return polys

    def _signature(self, v, rows):
        r"""Signature of the vector ``v`` with respect to a matrix"""
        sig = []
        for f in self.sig_polys:
            P = _poly_matrix(f, rows)
            sig.append((_vecmat(v, P) == 0, _in_span(v, _echelon(P))))
        return tuple(sig)

    def _signature_filter(self, lvl, cand, acc_rows):
        r"""Keep the candidates with the same signature as the base vector

        The kernel and the image of ``f(b_i)``, for ``b_i = acc * b *
        acc**-1``, are the images under ``acc**-1`` of the kernel and
        the image of ``f(b)``. So a vector ``w`` is in the kernel
        (or image) of ``f(b_i)`` if and only if ``w * acc`` is in the
        kernel (or image) of ``f(b)``. We use the matrices ``f(b)`` for
        the element ``b`` at the root of the tree, which are computed only
        once for the search.
        """
        if len(cand) == 0:
            return cand
        u = _apply_rows(cand, acc_rows)
        mask = None
        for (P, ech), (in_ker, in_img) in zip(self._sig_root, lvl.sig):
            m = (_apply_rows(u, P) == 0) == in_ker
            m &= _in_span_array(u, ech) == in_img
            mask = m if mask is None else (mask & m)
            if not mask.any():
                return cand[:0]
        return cand if mask is None else cand[mask]

    def _choose_forced_vector(self, orb):
        r"""Choose a base vector in the space spanned by earlier ones

        We look for a vector ``v_l * a**j`` of an earlier level that is
        moved by the current group, and take one with a largest orbit.
        The image of such a vector is determined by the images of the
        earlier base vectors, so it does not create new branches. But
        we obtain an exact test for the orbit of that image under the
        current group, which is much finer than the test with orbits
        of the whole group ``H``. Return ``None`` if there is no
        such vector.
        """
        best, best_size, seen = None, 1, set()
        for lv in self.levels:
            for x in lv.pa[:lv.period]:
                if x not in seen:
                    seen.add(x)
                    size = orb.orbit_size(x)
                    if size > best_size:
                        best, best_size = x, size
        return best

    def _make_level(self, orb, v):
        a_rows = self.a_rows
        i = len(self.levels)
        lvl = _Level()
        lvl.v = v
        # Generators of the space M_i and their linear relations
        gl = [(l, j, lv.pa[j]) for l, lv in enumerate(self.levels)
              for j in range(lv.period)]
        piv, rel = _eliminate([vec for _, _, vec in gl])
        lvl.rels = [[(gl[k][0], gl[k][1]) for k in range(len(gl))
                     if (m >> k) & 1] for m in rel]
        # Least polynomial g with  v * g(a) in M_i
        n_g = len(gl)
        basis = dict(piv)
        x, j = v, 0
        while True:
            vec, comb = x, 1 << (n_g + j)
            while vec:
                p = vec.bit_length() - 1
                if p in basis:
                    bv, bc = basis[p]
                    vec ^= bv
                    comb ^= bc
                else:
                    basis[p] = (vec, comb)
                    break
            else:
                break
            x = _vecmat(x, a_rows)
            j += 1
        lvl.poly = sum(1 << l for l in range(j + 1)
                       if (comb >> (n_g + l)) & 1)
        lvl.mcomb = [(gl[k][0], gl[k][1]) for k in range(n_g)
                     if (comb >> k) & 1]
        lvl.dim = len(_left_kernel(_poly_matrix(lvl.poly, a_rows)))
        lvl.orbit = np.sort(orb.orbit(v))
        pa = [v]
        while True:
            pa.append(_vecmat(pa[-1], a_rows))
            if pa[-1] == v:
                break
        lvl.pa = pa
        lvl.period = len(pa) - 1
        if isinstance(orb, _LazyOrbits):
            lvl.to_rep, lvl.tree = None, orb.tree(v)
        else:
            lvl.to_rep, lvl.tree = orb.map_v_G(v), None
        lvl.sig = self._signature(v, a_rows)
        lvl.psi0 = _fingerprint(v, self.a_powers)
        lvl.psi_probes = []
        for l, lv in enumerate(self.levels):
            for j in range(min(lv.period, self.N_PSI_SHIFT)):
                u = v ^ lv.pa[j]
                if u and len(lvl.psi_probes) < self.MAX_PSI_PROBES:
                    lvl.psi_probes.append(
                        (l, j, _fingerprint(u, self.a_powers)))
        # Orbits of sums of ``v`` with some earlier vectors ``v_l * a**j``
        lvl.probes = []
        for l, lv in enumerate(self.levels):
            for j in range(min(lv.period, self.N_PROBE_SHIFT)):
                u = v ^ lv.pa[j]
                if u == 0 or len(lvl.probes) >= self.MAX_PROBES:
                    continue
                if isinstance(orb, _LazyOrbits):
                    size = orb.orbit_size(u, self.MAX_LAZY_PROBE_ORBIT)
                else:
                    size = orb.orbit_size(u)
                if size <= self.MAX_PROBE_ORBIT:
                    arr = np.sort(orb.orbit(u)) if size > 1 else \
                        np.array([u], dtype = np.uint32)
                    lvl.probes.append((l, j, arr))
        return lvl

    USE_TAIL = True
    N_PROBE_SHIFT = 3
    N_ORDER_EXP = 6          # powers used in order fingerprints
    N_PSI_SHIFT = 2
    MAX_PSI_PROBES = 2
    MAX_PROBES = 24
    MAX_PROBE_ORBIT = 1 << 21
    MAX_LAZY_PROBE_ORBIT = 1 << 17   # limit for orbits computed by search

    def _build(self, H):
        gens = [g for g in H.generators if g != ONE]
        subspaces = None
        level = 0
        while True:
            if self.tail_level is None and self.USE_TAIL:
                tail = _tail_generators(gens)
                if tail is not None:
                    self.tail_level, self.tail = len(self.levels), tail
                    self.tail_AN = [_flatten(_matmul(self.a_rows, N))
                                    for _, N in tail]
            if all(_mat_rows(g) == IDENT for g in gens):
                break               # the remaining group is inside Q_x0
            if subspaces is None:
                subspaces = _invariant_subspaces(self.a_rows)
            if level == 0:
                # The orbit object for H itself is shared by all chains
                if H._orbit0 is None:
                    H._orbit0 = _new_orbit(_orbit_generators(
                        gens, H.MAX_GEN))
                orb = self.orb0 = H._orbit0
                og = None
            else:
                og = _orbit_generators(gens, H.n_orbit_gen)
            use_lazy = level > 0
            while True:
                if og is not None:
                    orb = _LazyOrbits(og) if use_lazy else _new_orbit(og)
                try:
                    v = None
                    if self.structured and self._has_type4_pair():
                        # Fix the part of the group acting on Y first
                        v = self._choose_structured_vector(orb, subspaces)
                    if v is None:
                        v = self._choose_forced_vector(orb)
                    if v is None:
                        v = self._choose_base_vector(orb, subspaces)
                    assert v is not None
                    lvl = self._make_level(orb, v)
                    # Compute random Schreier generators of the stabilizer
                    pr = _ProductReplacement(gens)
                    new_gens, bad = [], None
                    for _ in range(H.n_stab_gen):
                        g = pr.rand()
                        img = orb.mul_v_g(v, g)
                        try:
                            s = orb.map_v_G(img, v)
                        except ValueError:
                            bad = g
                            break
                        x = g * s
                        if x != ONE:
                            new_gens.append(x)
                except _BudgetExceeded:
                    # Search is too slow: compute all orbits with union-find
                    use_lazy = False
                    continue
                if bad is None:
                    break
                # The generators in ``og`` generate a proper subgroup of
                # the current group; add an element that is not in it.
                if og is None or len(og) >= H.MAX_GEN:
                    raise ValueError("Cannot compute orbits of subgroup")
                og.append(bad)
            # Keep the full table for H only; compress the others
            if isinstance(orb, _LazyOrbits):
                lvl.orb = None
            else:
                lvl.orb = orb if level == 0 else orb.compress([v])
            del orb
            self.levels.append(lvl)
            gens = new_gens
            level += 1
            if not gens:
                break
        if self.tail_level is None:
            self.tail_level = len(self.levels)
        # Labels of the orbits of v * a**j under H
        for lvl in self.levels:
            lvl.la = [self.orb0.orbit_rep(x) for x in lvl.pa]
        # Basis of K = H_k, a subgroup of Q_x0
        basis = []
        piv = {}
        for g in gens:
            kappa = _q_vector(g)
            vec = kappa
            while vec:
                p = vec.bit_length() - 1
                if p in piv:
                    vec ^= piv[p]
                else:
                    piv[p] = vec
                    basis.append((g, kappa))
                    break
        self.K_basis = basis

    # ------------------------------------------------------------
    # the search
    # ------------------------------------------------------------

    def _node_data(self, i, b_rows):
        r"""Check necessary conditions at a node of the search tree

        Here ``b_rows`` is the matrix of the element ``b_i``. If
        the conditions fail then we return ``None``. Otherwise we
        return the list ``pb``, where ``pb[l][j]`` is ``v_l * b_i**j``
        for ``l < i`` and ``j`` less than the period of ``v_l``.
        """
        orbit_rep = self.orb0.orbit_rep if i else None
        pb = []
        for lvl in self.levels[:i]:
            x = lvl.v
            row = [x]
            for j in range(1, lvl.period):
                x = _vecmat(x, b_rows)
                if orbit_rep(x) != lvl.la[j]:
                    return None
                row.append(x)
            if _vecmat(x, b_rows) != lvl.v:
                return None
            pb.append(row)
        if i:
            # The images of the generators of M_i must satisfy
            # the same linear relations as the generators.
            for rel in self.levels[i].rels if i < len(self.levels) \
                else self._final_rels():
                acc = 0
                for l, j in rel:
                    acc ^= pb[l][j]
                if acc:
                    return None
        return pb

    def _final_rels(self):
        r"""Return the relations between all vectors ``v_l * a**j``"""
        if getattr(self, '_final_rels_cache', None) is None:
            gl = [(l, j, lv.pa[j]) for l, lv in enumerate(self.levels)
                  for j in range(lv.period)]
            rel = _eliminate([vec for _, _, vec in gl])[1]
            self._final_rels_cache = [[(gl[k][0], gl[k][1])
                for k in range(len(gl)) if (m >> k) & 1] for m in rel]
        return self._final_rels_cache

    def _fp_ok(self, u, psi, acc_rows):
        r"""Test whether the fingerprint of ``u`` w.r.t. the node is ``psi``

        At a node of the search tree we have an element
        ``b_i = acc * b * acc**-1``, where ``b`` is the element at the
        root of the tree. The order fingerprint of ``u`` w.r.t. ``b_i``
        is equal to the fingerprint of ``u * acc`` w.r.t. ``b``. So
        we may use the powers of ``b`` and cache the results; the same
        vector ``u * acc`` is tested again and again at different nodes.
        """
        u = _vecmat(u, acc_rows)
        key = (u, psi)
        res = self._fp_cache.get(key)
        if res is None:
            res = self._fp_cache[key] = \
                _same_fingerprint(u, self._b0_powers, psi)
        return res

    def _psi_ok(self, lvl, w, pb, acc_rows):
        r"""Order fingerprints of the base vector and its image must agree"""
        if not self._fp_ok(w, lvl.psi0, acc_rows):
            return False
        for l, j, psi in lvl.psi_probes:
            u = w ^ pb[l][j]
            if u == 0 or not self._fp_ok(u, psi, acc_rows):
                return False
        return True

    def _pattern_ok(self, lvl, w, b_rows):
        orbit_rep = self.orb0.orbit_rep
        x = w
        for j in range(1, lvl.period):
            x = _vecmat(x, b_rows)
            if orbit_rep(x) != lvl.la[j]:
                return False
        return _vecmat(x, b_rows) == w

    def _vector_filter(self, lvl, cand, b_rows):
        r"""Remove candidates that cannot be images of the base vector

        Here ``cand`` is an array of candidates ``w``. The map that sends
        ``v * a**j`` to ``w * b**j`` must preserve the orbits of ``H`` on
        the vectors of the space spanned by the vectors ``v * a**j``.
        We test this for the vectors ``v * a**j`` and for sums of two
        of these vectors, using a table of orbit labels.
        """
        labels = self.H._label_table()
        if labels is None or len(cand) <= self.FILTER_MIN:
            return cand
        pa, la = lvl.pa, lvl.la
        n = lvl.period
        P = [cand]
        for j in range(1, n):
            P.append(_apply_rows(P[-1], b_rows))
            mask = labels[P[-1]] == np.uint32(la[j])
            P = [p[mask] for p in P]
            if len(P[0]) == 0:
                return P[0]
        for j in range(n):
            if len(P[0]) <= self.FILTER_STOP:
                break
            for l in range(j + 1, n):
                x = pa[j] ^ pa[l]
                mask = labels[P[j] ^ P[l]] == labels[x]
                P = [p[mask] for p in P]
                if len(P[0]) <= self.FILTER_STOP:
                    break
        return P[0]

    FILTER_MIN = 256        # filter arrays with more candidates than this
    FILTER_STOP = 32        # stop filtering below this number

    def _candidates(self, lvl, b_rows, pb, acc_rows):
        r"""Return candidates for the image of the base vector

        The candidates are the vectors ``w`` in the orbit of the base
        vector that satisfy ``w * g(b) = target``, where ``g`` is the
        polynomial ``lvl.poly``, and ``target`` is computed from
        the images of the earlier base vectors.
        """
        G = _poly_matrix(lvl.poly, b_rows)
        target = 0
        for l, j in lvl.mcomb:
            target ^= pb[l][j]
        sol = _solve_left(G, target)
        if sol is None:
            return []
        w0, ker = sol
        if len(ker) != lvl.dim:
            return []
        orbit = lvl.orbit
        if len(ker) <= 24 and (1 << len(ker)) <= 2 * len(orbit) + 64:
            S = _span_array(ker) ^ np.uint32(w0)
            pos = np.searchsorted(orbit, S)
            pos[pos >= len(orbit)] = 0
            cand = S[orbit[pos] == S]
        else:
            cand = orbit[_apply_rows(orbit, G) == np.uint32(target)]
        cand = self._signature_filter(lvl, cand, acc_rows)
        for l, j, arr in lvl.probes:
            if len(cand) == 0:
                break
            x = cand ^ np.uint32(pb[l][j])
            pos = np.searchsorted(arr, x)
            pos[pos >= len(arr)] = 0
            cand = cand[arr[pos] == x]
        return self._vector_filter(lvl, cand, b_rows).tolist()

    def _iter(self, i, b, rnd = False, acc = None, only = None):
        r"""Generate the Co_1-level conjugators from ``a`` to ``b_i``

        The generator yields elements ``t`` of ``H_i`` such that ``t``
        conjugates the action of ``a`` on ``V`` into the action of ``b_i``
        on ``V``. This is a depth-first search of the tree described
        in the documentation of the class. If ``rnd`` is ``True`` then the
        candidates for the images of the base vectors are tried in random
        order. Argument ``acc`` is the product of the elements ``s`` used
        so far, i.e. ``b_i = acc * b * acc**-1`` for the element ``b``
        at the root of the tree; it is ``None`` at the root. If ``only``
        is a list of vectors then these are used as the candidates
        at the root instead of computing them.
        """
        if acc is None:
            acc = ONE
        if i == 0 and self.perm_mode and only is None:
            yield from self._perm_leaves(b, rnd)
            return
        self.nodes += 1
        if self.max_nodes is not None and self.nodes > self.max_nodes:
            raise SearchLimitExceeded(
                "Search limit of %d nodes exceeded" % self.max_nodes)
        b_rows = _mat_rows(b)
        pb = self._node_data(i, b_rows)
        if pb is None:
            return
        if i == self.tail_level:
            if self.tail or i < len(self.levels):
                yield from self._tail_leaves(b_rows, rnd)
            elif b_rows == self.a_rows:
                yield ONE
            return
        lvl = self.levels[i]
        acc_rows = _mat_rows(acc)
        if only is not None and i == 0:
            cands = list(only)
        else:
            cands = self._candidates(lvl, b_rows, pb, acc_rows)
        if rnd:
            random.shuffle(cands)
        for w in cands:
            if not self._pattern_ok(lvl, w, b_rows):
                continue
            if not self._psi_ok(lvl, w, pb, acc_rows):
                continue
            # Element of H_i mapping v to w. We do not pass ``w`` to
            # ``map_v_G`` since this uses ``orbit_rep``, which fails
            # for some small orbits in compressed objects in
            # versions of Orbit_Lin2 with a known bug in the C code.
            if lvl.tree is not None:
                s = lvl.tree.elem_to(w)
            else:
                s = lvl.to_rep * lvl.orb.map_v_G(w)**-1
            for t in self._iter(i + 1, s * b * s**-1, rnd, s * acc):
                yield t * s

    N_QUICK = 3         # leaves tried by the direct lift
    N_CENT = 14         # number of elements generating the centralizer
    N_SIGN = 80         # random elements used for fixing a sign

    def search(self, b, max_nodes = None, rnd = False):
        r"""Find ``h`` in ``H`` with ``h**-1 * self.a * h == b``"""
        a = self.a
        self.nodes, self.max_nodes = 0, max_nodes
        self._b0_powers = _powers(b, len(self.a_powers))
        self._fp_cache = {}
        self._perm_cand_key = None       # new element b
        b0_rows = _mat_rows(b)
        self._sig_root = []
        for f in self.sig_polys:
            P = _poly_matrix(f, b0_rows)
            self._sig_root.append((P, _echelon(P)))
        self.perm_mode = bool(self.perm_requested and self.PERM_MODE
                              and self._perm_prepare())
        leaves, exhausted, h = self._first_leaves(b, self.N_QUICK,
                                                  max_nodes, rnd)
        g1 = leaves[0] if leaves else None
        if h is None and g1 is not None and not exhausted:
            h = self._search_cosets(g1, b)
        if h is not None:
            assert h**-1 * a * h == b
        return h

    def _tail_leaves(self, b_rows, rnd = False):
        r"""Yield the conjugators in the last part of the search

        At this stage the current group acts on ``V`` as the group of
        the matrices ``1 + N``, see function ``_tail_generators``.
        We have to find all such ``1 + N`` with
        ``a * (1 + N) = (1 + N) * b``, where ``b`` is the matrix given by
        ``b_rows``. This is a system of linear equations for the
        coefficients of ``N`` in terms of the basis of ``N_j``.
        """
        yield from _tail_solutions(self.tail, self.a_rows, b_rows, rnd,
                                   self.tail_AN if self.tail else None)

    PERM_MODE = True

    def _perm_ready(self):
        r"""Return ``True`` if the search via permutations is possible"""
        return self.PERM_MODE and self._perm_prepare()

    def _perm_prepare(self):
        r"""Prepare the search via the permutation part of ``N_x0``

        We look for a type-4 vector ``w`` fixed by ``a`` (more precisely,
        by its matrix on ``V``). Let ``g0`` in ``G_x0`` map the standard
        type-4 vector ``Omega`` to ``w``. Then ``g0**-1 * a * g0`` and
        the stabilizer of ``w`` in ``H`` are mapped into the group
        ``N_x0`` of the elements fixing ``Omega``. Return ``False`` if
        this is not possible.
        """
        if self._pd is not None:
            return self._pd is not False
        self._pd = False
        H, orb = self.H, self.orb0
        if orb is None:
            return False
        fix = _left_kernel([r ^ (1 << i) for i, r in enumerate(self.a_rows)])
        if len(fix) == 0:
            return False
        if len(fix) <= 16:
            arr = _span_array(fix)[1:]
        else:
            arr = np.unique(_random_in_span(fix, 20000))
            arr = arr[arr != 0]
        w4 = [x for x in arr.tolist() if gen_leech2_type(x) == 4]
        if not w4:
            return False
        w = random.choice(w4)
        gens = [g for g in H.generators if g != ONE]
        pr = _ProductReplacement(gens)
        try:
            to_rep = orb.map_v_G(w)
            hw = []
            for _ in range(H.n_stab_gen):
                g = pr.rand()
                img = orb.mul_v_g(w, g)
                x = g * orb.map_v_G(img, w)
                if x != ONE:
                    hw.append(x)
            g0 = Xsp2_Co1('c', XLeech2(w))
            if (XLeech2('Omega') * g0).ord & 0xffffff != w:
                return False
            g0i = g0**-1
            k0 = [g0 * x * g0i for x in hw]
            chain = _PermChain(k0)
            tail = _GroupOnV(chain.ker)
        except ValueError:
            return False
        self._pd = {'w': w, 'to_rep': to_rep, 'g0': g0, 'g0i': g0i,
                    'chain': chain, 'tail': tail, 'psi': _fingerprint(
                        w, self.a_powers)}
        return True

    def _perm_candidates(self, b):
        r"""Return the type-4 vectors fixed by ``b`` (cached)"""
        key = tuple(_mat_rows(b))
        if self._perm_cand_key != key:
            fixb = _left_kernel([r ^ (1 << i) for i, r in enumerate(key)])
            if len(fixb) == 0:
                cands = []
            else:
                if len(fixb) <= 16:
                    arr = _span_array(fixb)[1:]
                else:
                    arr = np.unique(_random_in_span(fixb, 20000))
                    arr = arr[arr != 0]
                cands = [x for x in arr.tolist() if gen_leech2_type(x) == 4]
            self._perm_cand_key, self._perm_cand = key, cands
            self._perm_fp = {}
        return self._perm_cand

    def _perm_leaves(self, b, rnd = False):
        r"""Yield the Co_1-level conjugators from ``a`` to ``b``

        Same as the leaves of the tree searched by method ``_iter``, but
        found with the help of the permutation action on 24 points,
        see ``_perm_prepare``. For every type-4 vector ``w1`` fixed
        by ``b`` we find ``s`` in ``H`` with ``w * s = w1``. Then
        we look for ``z`` in the stabilizer of ``w`` in ``H`` that
        conjugates ``a`` into ``s * b * s**-1`` on ``V``.
        """
        pd = self._pd
        w, chain, tail = pd['w'], pd['chain'], pd['tail']
        g0, g0i, to_rep = pd['g0'], pd['g0i'], pd['to_rep']
        orb = self.orb0
        a0 = g0 * self.a * g0i
        pa = _perm_of(a0)
        len_a = _cycle_lengths(pa)
        cands = self._perm_candidates(b)
        if rnd:
            cands = list(cands)
            random.shuffle(cands)
        fpc = self._perm_fp

        def count():
            self.nodes += 1
            if self.max_nodes is not None and self.nodes > self.max_nodes:
                raise SearchLimitExceeded(
                    "Search limit of %d nodes exceeded" % self.max_nodes)

        for w1 in cands:
            count()
            ok = fpc.get(w1)
            if ok is None:
                ok = fpc[w1] = _same_fingerprint(
                    w1, self._b0_powers, pd['psi'])
            if not ok:
                continue
            try:
                s = to_rep * orb.map_v_G(w1)**-1
            except ValueError:
                continue                # not in the orbit of w
            b0 = g0 * (s * b * s**-1) * g0i
            pb = _perm_of(b0)
            len_b = _cycle_lengths(pb)
            if sorted(len_a) != sorted(len_b):
                continue
            b0_rows = _mat_rows(b0)
            for zp, k in chain.solutions(pa, pb, len_a, len_b, rnd, count):
                a1 = k**-1 * a0 * k
                for e in tail.solutions(_mat_rows(a1), b0_rows, rnd):
                    z = g0i * (k * e) * g0
                    yield z * s

    N_ROOT_BUDGET = 300     # initial node limit for a root candidate

    def _root_candidates(self, b):
        r"""Return the candidates for the image of the first base vector"""
        b_rows = _mat_rows(b)
        pb = self._node_data(0, b_rows)
        if pb is None:
            return []
        lvl = self.levels[0]
        acc_rows = _mat_rows(ONE)
        return list(self._candidates(lvl, b_rows, pb, acc_rows))

    def _first_leaves(self, b, n_leaves, max_nodes, rnd = False):
        r"""Return the first leaves of the search tree for ``b``

        The function returns a triple ``(leaves, exhausted, h)``, where
        ``leaves`` is a list of at most ``n_leaves`` conjugators found
        at the leaves of the tree, and ``exhausted`` is ``True`` if the
        whole tree has been searched. Each leaf is tried to be lifted
        to a conjugator ``h`` by method ``_lift_leaf``; the search stops
        as soon as that succeeds. Otherwise ``h`` is ``None``.

        A depth-first search may spend a very long time in the subtree
        of a wrong candidate for the first base vector, while the
        subtree of the right candidate is small. So we search the
        subtrees of all candidates for the first base vector in turn,
        with a node limit that is doubled after each round. The total
        number of nodes visited is limited by ``max_nodes``.
        """
        if self.perm_mode:
            self.nodes, self.max_nodes = 0, max_nodes
            leaves = []
            for g in self._perm_leaves(b, rnd):
                leaves.append(g)
                h = self._lift_leaf(g, b)
                if h is not None or len(leaves) >= n_leaves:
                    return leaves, False, h
            return leaves, True, None
        if self.tail_level == 0:
            self.nodes, self.max_nodes = 0, max_nodes
            leaves = []
            for g in self._iter(0, b):
                leaves.append(g)
                h = self._lift_leaf(g, b)
                if h is not None or len(leaves) >= n_leaves:
                    return leaves, False, h
            return leaves, True, None
        roots = self._root_candidates(b)
        if rnd:
            random.shuffle(roots)
        alive = [(w, 0) for w in roots]       # (candidate, leaves seen)
        leaves, total, budget = [], 0, self.N_ROOT_BUDGET
        while alive:
            next_alive = []
            for w, seen in alive:
                lim = budget if max_nodes is None else \
                    min(budget, max(max_nodes - total, 0))
                self.nodes, self.max_nodes = 0, lim
                n_seen, done = 0, True
                try:
                    for g in self._iter(0, b, rnd, None, [w]):
                        n_seen += 1
                        if n_seen > seen:
                            leaves.append(g)
                            h = self._lift_leaf(g, b)
                            if h is not None or len(leaves) >= n_leaves:
                                self.nodes += total
                                self.max_nodes = max_nodes
                                return leaves, False, h
                except SearchLimitExceeded:
                    done = False
                    next_alive.append((w, max(seen, n_seen)))
                total += self.nodes
                if max_nodes is not None and total > max_nodes:
                    self.nodes, self.max_nodes = total, max_nodes
                    raise SearchLimitExceeded(
                        "Search limit of %d nodes exceeded" % max_nodes)
            alive = next_alive
            budget *= 2
        self.nodes, self.max_nodes = total, max_nodes
        return leaves, True, None

    def _lift_leaf(self, g, b):
        r"""Try to lift a Co_1-level conjugator ``g`` using ``K`` only

        Let ``g`` be an element of ``H`` that conjugates the action of
        ``a`` on ``V`` into the action of ``b`` on ``V``. The function
        tries to find ``t`` in ``K`` such that ``t * g`` conjugates
        ``a`` into ``b``.
        """
        t = self._conjugate_in_K(g * b * g**-1)
        return None if t is None else t * g

    def _search_cosets(self, g1, b):
        r"""Search for a conjugator in the case of an obstruction

        Let ``g1`` be a Co_1-level conjugator, and ``a1 = g1 * b * g1**-1``.
        The elements ``c`` of ``H`` with ``c**-1 * a * c == a1`` are
        searched for in the group ``C`` of all ``c`` in ``H`` that
        centralize ``a`` modulo ``Q_x0``. Conjugation of ``a`` by ``c``
        maps ``a * q`` to ``a * q'``, for ``q`` in ``Q_x0``. On the
        vector part of ``q``, this is an affine operation
        ``v -> v * M_c + vec([a, c])`` on ``V``, where ``M_c`` is the
        matrix of ``c`` on ``V``. So we obtain the vector part of ``c``
        from an orbit search with the C functions
        ``affine_rep_2_24_orbit_bfs`` and ``affine_rep_2_24_orbit_word``.
        Then we correct the remaining sign with random elements of the
        stabilizer of the vector in ``C``.
        """
        a = self.a
        a1 = g1 * b * g1**-1
        w = _q_vector(a**-1 * a1)
        # Generators of C: from random leaves of the search and from K
        cents = []
        for _ in range(3 * self.N_CENT):
            g = next(self._iter(0, b, True), None)
            if g is None:
                break
            c = g * g1**-1
            if c != ONE and all(c != x for x in cents):
                cents.append(c)
                if len(cents) >= self.N_CENT:
                    break
        gens = cents + [k for k, _ in self.K_basis]
        if not gens:
            return None
        a_inv = a**-1
        n_gen = len(gens)
        assert n_gen <= 254
        # Affine action  v -> v * M_c + vec([a, c])  of the generators
        # on V, passed to the C functions as flat arrays
        pM = np.array([r for c in gens for r in _mat_rows(c)],
                      dtype=np.uint32)
        pd = np.array([_q_vector(a_inv * c**-1 * a * c) for c in gens],
                      dtype=np.uint32)
        tab = np.zeros(1 << 24, dtype=np.uint8)
        n_vis = np.zeros(1, dtype=np.uint32)
        # Stop the breadth-first search as soon as  w  has been reached
        res = affine_rep_2_24_orbit_bfs(pM, pd, n_gen, 0, w, tab, n_vis)
        if res < 0:
            raise ValueError("Affine orbit search failed with code %d" % res)
        if res == 0:
            return None
        pw = np.zeros(1 << 12, dtype=np.uint8)

        def element(x):
            """Return  c  in the group with  0 * c == x  (affine action)"""
            k = affine_rep_2_24_orbit_word(pM, pd, n_gen, 0, x, tab,
                                           pw, len(pw))
            if k < 0:
                raise ValueError("Affine word search failed: %d" % k)
            c = ONE
            for j in pw[:k].tolist():
                c = c * gens[j]
            return c

        c0 = element(w)
        # Now  c0**-1 * a * c0  is  a1  up to the sign
        found = None
        if c0**-1 * a * c0 == a1:
            found = c0
        else:
            # For fixing the sign we need the whole orbit of 0
            tab[:] = 0
            res = affine_rep_2_24_orbit_bfs(pM, pd, n_gen, 0, 0xffffffff,
                 tab, n_vis)
            if res < 0:
                raise ValueError("Affine orbit search failed: %d" % res)
            pr = _ProductReplacement(gens)
            for _ in range(self.N_SIGN):
                g = pr.rand()
                rows, d = _mat_rows(g), _q_vector(a_inv * g**-1 * a * g)
                img = _vecmat(w, rows) ^ d
                # ``s`` maps ``img`` to ``w``; it is  W(img)**-1 * W(w)
                s = element(img)**-1 * c0
                c = c0 * (g * s)             # affine image of 0 is again w
                if c**-1 * a * c == a1:
                    found = c
                    break
        return None if found is None else found * g1

    # ------------------------------------------------------------
    # the last step, inside the group K = H cap Q_x0
    # ------------------------------------------------------------

    def _conjugate_in_K(self, y):
        r"""Find ``t`` in ``K`` with ``t**-1 * a * t == y``

        Here ``a`` and ``y`` must have the same action on ``V``.
        """
        a = self.a
        r = a**-1 * y                  # an element of Q_x0
        K = self.K_basis
        if not K:
            return ONE if r == ONE else None
        rho = _q_vector(r)
        a_rows = self.a_rows
        # vector part of  a**-1 * t**-1 * a * t  is  vec(t) * (a + 1)
        rows = [_vecmat(kappa, a_rows) ^ kappa for _, kappa in K]
        sol = _solve_left(rows, rho)
        if sol is None:
            return None
        e0, kernel = sol
        r_inv = r**-1
        a_inv = a**-1

        def t_of(mask):
            t = ONE
            for i, (k, _) in enumerate(K):
                if (mask >> i) & 1:
                    t = t * k
            return t

        def sign(mask):
            # The vector part of F is zero, so F == 1 or F == -1
            t = t_of(mask)
            F = a_inv * t**-1 * a * t * r_inv
            if F == ONE:
                return 0
            assert F == NEG
            return 1

        # The sign is a polynomial of degree <= 2 in the free parameters
        # in the kernel. So it has a zero iff it has a zero of weight <= 2.
        if sign(e0) == 0:
            return self._check_K(t_of(e0), y)
        for kv in kernel:
            if sign(e0 ^ kv) == 0:
                return self._check_K(t_of(e0 ^ kv), y)
        for i, k1 in enumerate(kernel):
            for k2 in kernel[i+1:]:
                if sign(e0 ^ k1 ^ k2) == 0:
                    return self._check_K(t_of(e0 ^ k1 ^ k2), y)
        return None

    def _check_K(self, t, y):
        assert t**-1 * self.a * t == y
        return t


#####################################################################
# The class Gx0Subgroup
#####################################################################


#####################################################################
# Stabilizer chain with a fixed base, for membership tests
#####################################################################

class _SLPProductReplacement:
    r"""Product replacement that records an SLP for each element

    This works as class ``_ProductReplacement``, but every element is a
    pair ``(g, k)``, where ``g`` is a group element and ``k`` is the
    index of a line in a straight-line program ``slp`` computing ``g``.
    """
    def __init__(self, elems, slp, r = 12, n_init = 80):
        self.slp = slp
        r = max(r, len(elems))
        self.x = [elems[i % len(elems)] for i in range(r)]
        self.acc = (ONE, slp.one())
        for _ in range(n_init):
            self.rand()

    def rand(self):
        slp, x = self.slp, self.x
        n = len(x)
        i = randint(0, n - 1)
        j = randint(0, n - 2)
        if j >= i:
            j += 1
        gj, kj = x[j]
        if randint(0, 1):
            gj, kj = gj**-1, slp.inv(kj)
        gi, ki = x[i]
        if randint(0, 1):
            new = (gi * gj, slp.mul(ki, kj))
        else:
            new = (gj * gi, slp.mul(kj, ki))
        x[i] = new
        ga, ka = self.acc
        if randint(0, 1):
            self.acc = (ga * new[0], slp.mul(ka, new[1]))
        else:
            self.acc = (new[0] * ga, slp.mul(new[1], ka))
        return self.acc


class _MLevel:
    r"""One level of the stabilizer chain used for membership tests

    Attributes:

    ``v``:      the base vector; it is the representative of its orbit
    ``orb``:    compressed ``Orbit_Lin2`` object for the group ``H_i``
    ``orbit``:  sorted array of the orbit of ``v`` under ``H_i``
    ``elems``:  list of the generators of ``H_i`` used in ``orb``
    ``lines``:  list of the line numbers of these generators
    """
    __slots__ = ('v', 'orb', 'orbit', 'elems', 'lines')


class _MembershipChain:
    r"""Stabilizer chain with a fixed base for a subgroup ``H``

    The base ``v_0, ..., v_{k-1}`` is a list of vectors in
    :math:`V = \mbox{GF}_2^{24}`. Let ``H_0 = H``, and let ``H_{i+1}``
    be the stabilizer of ``v_i`` in ``H_i``. The group ``H_k`` acts
    trivially on ``V``, so it is a subgroup ``K`` of :math:`Q_{x0}`.
    Generators of the groups ``H_{i+1}`` are random Schreier
    generators. Each generator is stored together with a line number
    in the straight-line program ``slp``, which expresses it in terms
    of the generators of ``H``.
    """
    N_CHECK = 25            # random elements for checking the chain

    def __init__(self, H, n_stab_gen):
        self.H = H
        for attempt in range(4):
            self._build(n_stab_gen)
            if self._verify():
                return
            n_stab_gen *= 2
        raise ValueError("Cannot compute a complete stabilizer chain "
            "for the subgroup")

    # ------------------------------------------------------------
    # construction
    # ------------------------------------------------------------

    @staticmethod
    def _select(cur, n_max):
        r"""Select elements with distinct nontrivial matrices"""
        seen, out = set(), []
        for g, k in cur:
            key = tuple(_mat_rows(g))
            if key != tuple(IDENT) and key not in seen:
                seen.add(key)
                out.append((g, k))
                if len(out) >= n_max:
                    break
        return out

    @staticmethod
    def _choose_vector(orb):
        r"""Return a vector with a large orbit under the group of ``orb``"""
        best, best_size = None, 1
        for _ in range(40):
            v = getrandbits(DIM) or 1
            size = orb.orbit_size(v)
            if size > best_size:
                best, best_size = v, size
        if best is None:
            reps, sizes = orb.representatives()
            for r, size in zip(reps.tolist(), sizes.tolist()):
                if size > best_size:
                    best, best_size = r, size
        return best

    def _build(self, n_stab_gen):
        H = self.H
        self.slp = slp = StraightLineProgram(len(H.generators))
        cur = [(g, slp.gen(i)) for i, g in enumerate(H.generators)
               if g != ONE]
        self.levels = []
        while any(_mat_rows(g) != IDENT for g, _ in cur):
            level = len(self.levels)
            og = self._select(cur, H.MAX_GEN if level == 0
                              else H.n_orbit_gen)
            while True:
                elems = [g for g, _ in og]
                orb = None
                if level == 0 and H._orbit0 is not None:
                    old = H._orbit0.generators()
                    if len(old) == len(elems) and all(
                            x == y for x, y in zip(old, elems)):
                        orb = H._orbit0
                if orb is None:
                    orb = _new_orbit(elems)
                    if level == 0:
                        H._orbit0 = orb
                v = self._choose_vector(orb)
                v = int(orb.orbit_rep(v))
                pr = _SLPProductReplacement(cur, slp)
                new, bad = [], None
                for _ in range(n_stab_gen):
                    g, k = pr.rand()
                    w = orb.mul_v_g(v, g)
                    if orb.orbit_rep(w) != v:
                        bad = (g, k)
                        break
                    m, ml = self._word_element(
                        orb.map_v_word_G(w), elems, [l for _, l in og],
                        slp)
                    x = g * m
                    if x != ONE:
                        new.append((x, slp.mul(k, ml)))
                if bad is None:
                    break
                if len(og) >= H.MAX_GEN:
                    raise ValueError("Too many generators for orbit")
                og.append(bad)
            lvl = _MLevel()
            lvl.v = v
            lvl.orbit = np.sort(orb.orbit(v))
            lvl.orb = orb.compress([v])
            lvl.elems = elems
            lvl.lines = [l for _, l in og]
            self.levels.append(lvl)
            cur = new
        self._make_K(cur)

    @staticmethod
    def _word_element(word, elems, lines, slp):
        r"""Return element and line for a word given by ``map_v_word_G``

        The word is a list of pairs ``(i, e)`` with ``e = +-1``
        referring to generator number ``i``.
        """
        m, ml = ONE, None
        for i, e in word:
            i = int(i)
            g, l = elems[i], lines[i]
            if e < 0:
                g, l = g**-1, slp.inv(l)
            m = m * g
            ml = l if ml is None else slp.mul(ml, l)
        if ml is None:
            ml = slp.one()
        return m, ml

    def _make_K(self, cur):
        r"""Compute a basis of ``K`` and decide whether ``-1`` is in ``K``"""
        slp = self.slp
        piv, basis, extra = {}, [], []
        for g, k in cur:
            vec = _q_vector(g)
            while vec:
                p = vec.bit_length() - 1
                if p in piv:
                    vec ^= piv[p]
                else:
                    piv[p] = vec
                    basis.append((g, k, _q_vector(g)))
                    break
            else:
                extra.append((g, k))
        self.K_basis = basis
        self.minus_line = None
        # Find out whether the central element -1 is in K. It is, iff
        # a square or a commutator of basis elements is -1, or if an
        # extra generator differs from the product of basis elements
        # with the same vector part by a factor -1.
        for g, k, _ in basis:
            if g * g == NEG:
                self.minus_line = slp.mul(k, k)
                return
        for i, (g1, k1, _) in enumerate(basis):
            for g2, k2, _ in basis[i+1:]:
                if (g1**-1 * g2**-1 * g1 * g2) == NEG:
                    self.minus_line = slp.comm(k1, k2)
                    return
        for g, k in extra:
            t, tl = self._K_product(_q_vector(g))
            if g * t**-1 == NEG:
                self.minus_line = slp.mul(k, slp.inv(tl))
                return

    def _K_product(self, u, slp = None):
        r"""Product of basis elements of ``K`` with vector part ``u``

        Return the pair ``(t, line)``, or ``None`` if there is no
        such product.
        """
        rows = [kappa for _, _, kappa in self.K_basis]
        sol = _solve_left(rows, u) if rows else (0, []) if u == 0 else None
        if sol is None:
            return None
        mask = sol[0]
        slp = self.slp if slp is None else slp
        t, tl = ONE, None
        for i, (g, k, _) in enumerate(self.K_basis):
            if (mask >> i) & 1:
                t = t * g
                tl = k if tl is None else slp.mul(tl, k)
        if tl is None:
            tl = slp.one()
        return t, tl

    def _verify(self):
        r"""Check the chain with random elements of ``H``"""
        gens = [g for g in self.H.generators if g != ONE]
        if not gens:
            return True
        pr = _ProductReplacement(gens)
        return all(self.sift(pr.rand())[0] for _ in range(self.N_CHECK))

    # ------------------------------------------------------------
    # sifting
    # ------------------------------------------------------------

    def sift(self, g, want_slp = False):
        r"""Sift an element ``g`` of ``G_x0`` through the chain

        Return a pair ``(is_member, data)``. If ``want_slp`` is set and
        ``g`` is in ``H`` then ``data`` is a program computing ``g``
        from the generators of ``H``; otherwise ``data`` is ``None``.
        """
        slp = self.slp.copy() if want_slp else None
        x, ms = g, []
        for lvl in self.levels:
            w = _vecmat(lvl.v, _mat_rows(x))
            pos = int(np.searchsorted(lvl.orbit, w))
            if pos >= len(lvl.orbit) or int(lvl.orbit[pos]) != w:
                return False, None
            m, ml = self._word_element(lvl.orb.map_v_word_G(w),
                lvl.elems, lvl.lines, slp if want_slp else _NoSLP)
            x = x * m
            ms.append(ml)
        if _mat_rows(x) != IDENT:
            return False, None
        sol = self._K_product(_q_vector(x), slp if want_slp else _NoSLP)
        if sol is None:
            return False, None
        t, tl = sol
        rem = x * t**-1
        if rem == NEG:
            if self.minus_line is None:
                return False, None
        elif rem != ONE:
            return False, None
        if not want_slp:
            return True, None
        line = tl
        if rem == NEG:
            line = slp.mul(self.minus_line, line)
        for ml in reversed(ms):
            line = slp.mul(line, slp.inv(ml))
        return True, slp.reduced([line])

    def order(self):
        r"""Return the order of the group ``H`` (as far as the chain is right)"""
        o = 1 << len(self.K_basis)
        if self.minus_line is not None:
            o *= 2
        for lvl in self.levels:
            o *= len(lvl.orbit)
        return o


class _NoSLP:
    r"""Replacement for a program when no program is wanted"""
    @staticmethod
    def inv(l):
        return None
    @staticmethod
    def mul(a, b):
        return None
    @staticmethod
    def one():
        return None


class Gx0Subgroup:
    r"""Model a subgroup :math:`H` of :math:`G_{x0}` given by generators

    :param generators: list of generators of the subgroup :math:`H`;
        each generator must be an instance of class ``Xsp2_Co1`` (or
        an element of the Monster group that lies in :math:`G_{x0}`).
        At most 127 generators are supported.

        Alternatively (experimental), ``generators`` may be a string.
        Then it is the name of a subgroup of the Monster as in function
        ``MM('r', name)``, e.g. ``'N_x0'`` or ``'B'``, and :math:`H` is
        the intersection of that subgroup with :math:`G_{x0}`;
        several names may be joined with ``'&'``. The generators are
        computed by function ``named_subgroup_generators`` in module
        ``mmgroup.general.gx0_named_subgroups``; this is fast for
        groups with stored generators and may take up to a minute
        for other groups, where random elements are added until the
        order is correct. A ``ValueError`` is raised for a bad name.

    :param n_stab_gen: number of random Schreier generators computed
        for each stabilizer in the stabilizer chains used by
        method ``conjugate``. The default is sufficient for all
        groups :math:`H`, with a very high probability.

    :param max_nodes: limit for the number of nodes visited in the
        backtrack search of method ``conjugate``; ``None`` means no
        limit. Exceeding it raises ``SearchLimitExceeded``.

    :param n_orbit_gen: maximum number of generators passed to the
        objects of class ``Orbit_Lin2`` that model the action of the
        stabilizers on :math:`V`. The running time of the main
        computation is roughly proportional to that number.

    Methods:

    ``conjugate(a, b)``
        computes an element :math:`h` of :math:`H` with
        :math:`h^{-1} a h = b` for given elements :math:`a, b` of
        :math:`G_{x0}`, or returns ``None`` if there is no such element.

    ``contains(g)``, ``g in H``
        constructive membership test: decides whether :math:`g` is in
        :math:`H`.

    ``membership_slp(g)``
        returns a straight-line program that computes :math:`g` from the
        generators of :math:`H`, or ``None`` if :math:`g` is not in
        :math:`H`.

    ``rand()``
        returns a pseudo-random element of :math:`H`.

    ``order()``
        returns the order of :math:`H`.

    ``centralizer(a)``
        returns the centralizer of :math:`a` in :math:`H` as a new
        instance of this class.
    """
    MAX_GEN = 127
    MAX_CACHE = 8

    def __init__(self, generators, n_stab_gen = 48, n_orbit_gen = 8,
                 max_nodes = 200000):
        self.name = None
        if isinstance(generators, str):
            from mmgroup.general.gx0_named_subgroups import \
                named_subgroup_generators
            self.name = generators
            generators = named_subgroup_generators(generators)
        gens = []
        for g in generators:
            if not isinstance(g, Xsp2_Co1):
                g = Xsp2_Co1(g)
            gens.append(g)
        if len(gens) > self.MAX_GEN:
            raise ValueError("Too many generators for class Gx0Subgroup")
        self._gens = tuple(gens)
        self.n_stab_gen = n_stab_gen
        self.n_orbit_gen = n_orbit_gen
        self.max_nodes = max_nodes
        self._orbit0 = None          # Orbit_Lin2 object for H
        self._labels = None          # table of orbit labels, see below
        self._cache = {}             # chains for elements a
        self._mchain = None          # chain for membership tests
        self._rand = None            # random generator

    @property
    def generators(self):
        r"""Return the tuple of the generators of the group"""
        return self._gens

    def __repr__(self):
        if self.name:
            return "<Gx0Subgroup '%s' with %d generators>" % (
                self.name, len(self._gens))
        return "<Gx0Subgroup with %d generators>" % len(self._gens)

    MAX_LABEL_ORBITS = 60000

    def _label_table(self):
        r"""Return table mapping a vector to the representative of its orbit

        The table is an array of ``2**24`` integers of type ``uint32``.
        It is computed on demand from the orbits of ``H`` on ``V``; the
        function returns ``None`` if ``H`` has too many orbits, in
        which case the table is not worth the effort.
        """
        if self._labels is None:
            orb = self._orbit0
            reps, sizes = orb.representatives()
            if len(reps) > self.MAX_LABEL_ORBITS:
                self._labels = False
            else:
                tab = np.zeros(1 << DIM, dtype = np.uint32)
                for r in reps.tolist():
                    tab[orb.orbit(r)] = r
                self._labels = tab
        return self._labels if self._labels is not False else None

    def clear_cache(self):
        r"""Release the stored stabilizer chains, but not the orbit of H

        The chains are stored for the last few elements ``a`` that
        have been passed to method ``conjugate``.
        """
        self._cache.clear()

    def _has_chain(self, a):
        rows = tuple(_mat_rows(a))
        return any(key[0] == rows for key in self._cache)

    def _chain(self, a, structured = True):
        key = (tuple(_mat_rows(a)), structured)
        chain = self._cache.get(key)
        if chain is None:
            if len(self._cache) >= self.MAX_CACHE:
                self._cache.pop(next(iter(self._cache)))
            chain = _ConjugacySearch(self, a, structured)
            self._cache[key] = chain
        else:
            # Chains built from a different a with the same matrix
            # have the same base; we must only replace ``a`` itself.
            chain.a = a
        return chain

    # ------------------------------------------------------------
    # membership, random elements, order, centralizer
    # ------------------------------------------------------------

    def _membership_chain(self):
        if self._mchain is None:
            self._mchain = _MembershipChain(self, self.n_stab_gen)
        return self._mchain

    def _as_elem(self, g):
        return g if isinstance(g, Xsp2_Co1) else Xsp2_Co1(g)

    def contains(self, g):
        r"""Return ``True`` if the element ``g`` of :math:`G_{x0}` is in :math:`H`"""
        g = self._as_elem(g)
        if not any(x != ONE for x in self._gens):
            return g == ONE
        return self._membership_chain().sift(g)[0]

    __contains__ = contains

    def membership_slp(self, g):
        r"""Return a straight-line program expressing ``g`` in the generators

        If ``g`` is in :math:`H` then the function returns an instance
        of class ``StraightLineProgram`` with ``len(self.generators)``
        generators. Evaluating it with ``self.generators`` yields ``g``.
        The program is verified by that evaluation before it is
        returned. If ``g`` is not in :math:`H` then ``None`` is
        returned.
        """
        g = self._as_elem(g)
        if not any(x != ONE for x in self._gens):
            if g != ONE:
                return None
            s = StraightLineProgram(len(self._gens))
            s.one()
            return s
        ok, slp = self._membership_chain().sift(g, True)
        if not ok:
            return None
        if slp.evaluate(self._gens, identity = ONE) != g:
            raise RuntimeError("Internal error: membership program is wrong")
        return slp

    def rand(self):
        r"""Return a pseudo-random element of :math:`H`"""
        gens = [x for x in self._gens if x != ONE]
        if not gens:
            return ONE
        if self._rand is None:
            self._rand = _ProductReplacement(gens)
        return self._rand.rand()

    def order(self):
        r"""Return the order of :math:`H`

        The order is the product of the orbit lengths of the stabilizer
        chain, times the order of :math:`H \cap Q_{x0}`. It is correct
        if the chain is correct, which has been checked with random
        elements of :math:`H`.
        """
        if not any(x != ONE for x in self._gens):
            return 1
        return self._membership_chain().order()

    def centralizer(self, a, n_gen = 12, n_processes = None):
        r"""Return the centralizer of ``a`` in :math:`H`

        Here ``a`` is an element of :math:`G_{x0}`; it need not be in
        :math:`H`. The function returns the subgroup
        :math:`C_H(a) = \{h \in H \mid h^{-1} a h = a\}` as an
        instance of class ``Gx0Subgroup``, generated by ``n_gen``
        random elements and (if ``a`` is in :math:`H`) by ``a``
        itself. There is a small probability that a proper subgroup
        is returned.

        If ``n_processes`` is greater than one then the ``n_gen``
        conjugacy searches are distributed over that number of
        processes, see function ``set_n_processes`` in module
        ``mmgroup.general``; the default is the global setting. While
        the other processes work, the calling process tests whether
        ``a`` is in :math:`H`. Every worker process builds its own
        search structure for ``a``; this pays off only if the searches
        are expensive compared to that construction.
        """
        a = self._as_elem(a)
        n = resolve_n_processes(n_processes)
        hs = [self.rand() for _ in range(n_gen)]
        zs, in_H = None, None
        if n > 1 and n_gen > 1 and not self._has_chain(a):
            m = min(n, n_gen)
            with Workers(m) as w:
                if w.pool is not None:
                    seed = getrandbits(32)
                    orb_data = self._orbit0_data(w)  # workers start up
                    tasks = [(self._gens, self._params(), orb_data, a,
                              hs[k::m], seed) for k in range(m)]
                    res = w.pool.map_async(_task_centralizer, tasks)
                    in_H = self.contains(a)       # overlaps the workers
                    zs = [z for part in res.get() for z in part]
        if zs is None:
            in_H = self.contains(a)
            zs = []
            for h in hs:
                t = self.conjugate(a, h**-1 * a * h, n_processes = 1)
                if t is None:
                    raise RuntimeError("Conjugacy search failed for an "
                        "element that is conjugate by construction")
                zs.append(t * h**-1)
        gens = []
        if in_H and a != ONE:
            gens.append(a)
        for z in zs:
            if z != ONE and z not in gens:
                gens.append(z)
        return Gx0Subgroup(gens[:self.MAX_GEN], self.n_stab_gen,
            self.n_orbit_gen, self.max_nodes)

    def _params(self):
        return (self.n_stab_gen, self.n_orbit_gen, self.max_nodes)

    def _orbit0_data(self, workers):
        r"""Return the finalized orbit object of ``H`` as data for workers

        The orbit of :math:`H` on :math:`V` is the first and most
        expensive step in the construction of every chain. It is
        computed here once, and made available to the worker processes
        of ``workers`` (an object of class ``Workers``), so that they
        need not compute it again. The table of the orbit is a numpy
        array of 128 MB. It is copied once into shared memory, which all
        workers map without copying it again. If shared memory is not
        available then the array is sent to every worker by pickling.
        Returns a pair ``(table, generators)``, where ``table`` is a
        descriptor of the shared array or the array itself; or ``None``
        if the orbit is not needed.
        """
        gens = [g for g in self._gens if g != ONE]
        if all(_mat_rows(g) == IDENT for g in gens):
            return None
        if self._orbit0 is None:
            self._orbit0 = _new_orbit(_orbit_generators(gens, self.MAX_GEN))
        table, orbit_gens = self._orbit0.pickle()[0]
        desc = workers.share(table)
        return (table if desc is None else desc), orbit_gens

    def conjugate(self, a, b, n_processes = None):
        r"""Find an element of :math:`H` that conjugates ``a`` into ``b``

        Here ``a`` and ``b`` are elements of :math:`G_{x0}`, given as
        instances of class ``Xsp2_Co1``. They need not be in :math:`H`.
        The function returns an element ``h`` of :math:`H`, given as an
        instance of class ``Xsp2_Co1``, such that ``h**-1 * a * h == b``
        (i.e. ``a ** h == b`` in the notation of class ``MM``); or it
        returns ``None`` if no such element exists.

        The method builds a search structure for ``a``, which depends
        on the matrix of ``a`` on the Leech lattice mod 2 only. That
        structure is cached in this object, so that later calls with the
        same ``a`` (or an element with the same matrix) are much faster
        than the first call. Parameter ``max_nodes`` of the constructor
        limits the number of nodes visited in the search tree; if it is
        exceeded then ``SearchLimitExceeded`` is raised.

        If ``a`` is an element of :math:`Q_{x0}`, i.e. if its matrix on
        the Leech lattice mod 2 is the identity, then the problem is
        solved by an orbit computation for the generators of :math:`H`
        on the Leech lattice mod 2, using the C functions in module
        ``affine_rep_2_24``, instead of a search. This takes about
        0.1 seconds.

        If ``n_processes`` is greater than one then that number of
        processes run the same search independently, each with its own
        random choices, see function ``set_n_processes`` in module
        ``mmgroup.general``; the default is the global setting. The
        first definite answer is used and the other processes are
        terminated. This does not reduce the work. It helps only if the
        run time of a single search depends strongly on its random
        choices. Every process has to build its own search structure,
        and the calling process does not cache it, so parallel runs are
        slower than serial runs for repeated calls with the same ``a``.
        If the search structure for ``a`` is already cached in this
        object, or if ``a`` is in :math:`Q_{x0}`, then the search is
        done serially. Parameter ``max_nodes`` applies to every process
        separately.
        """
        if not isinstance(a, Xsp2_Co1):
            a = Xsp2_Co1(a)
        if not isinstance(b, Xsp2_Co1):
            b = Xsp2_Co1(b)
        if a == b:
            return ONE
        if not self._gens:
            return None
        if _mat_rows(a) == _IDENTITY_ROWS:
            # ``a`` is in ``Q_x0``: this is an orbit problem on ``V``
            done, h = self._conjugate_in_Q(a, b)
            if done:
                return h
        n = resolve_n_processes(n_processes)
        if n > 1 and not self._has_chain(a):
            done, h = self._conjugate_parallel(a, b, n)
            if done:
                return h
        return self._search(a, b, self.max_nodes)

    N_SIGN_Q = 200      # random elements for fixing a sign in ``Q_x0``

    def _conjugate_in_Q(self, a, b):
        r"""Conjugation of an element ``a`` of ``Q_x0`` in ``H``

        This is used if the matrix of ``a`` on ``V`` is the identity, i.e.
        if ``a`` lies in ``Q_x0``. Then ``h**-1 * a * h`` is in ``Q_x0``
        for all ``h`` in ``H``, and its vector part is the image of the
        vector part ``v`` of ``a`` under ``h``. So we first compute the
        orbit of ``v`` under the generators of ``H`` with a breadth-first
        search (C function ``affine_rep_2_24_orbit_bfs``). A word in the
        generators that maps ``v`` to the vector part of ``b`` gives
        an element ``c`` of ``H`` with ``c**-1 * a * c`` equal to ``b`` up
        to a sign. If the sign is wrong then we multiply ``c`` with random
        elements of ``H`` that fix the vector part of ``b``.

        Return a pair ``(done, h)``. If ``done`` is ``False`` then this
        method cannot handle the case and the caller has to use the
        general search. Otherwise ``h`` is the conjugator or ``None``.
        As in the general search, ``None`` is correct with high
        probability only if the sign cannot be fixed.
        """
        gens = self._gens
        n_gen = len(gens)
        if n_gen > 254:
            return False, None
        if _mat_rows(b) != _IDENTITY_ROWS:
            return True, None
        va, vb = _q_vector(a), _q_vector(b)
        pM = np.array([r for g in gens for r in _mat_rows(g)],
                      dtype = np.uint32)
        pd = np.zeros(n_gen, dtype = np.uint32)
        tab = np.zeros(1 << DIM, dtype = np.uint8)
        n_vis = np.zeros(1, dtype = np.uint32)
        res = affine_rep_2_24_orbit_bfs(pM, pd, n_gen, va, 0xffffffff,
                                        tab, n_vis)
        if res < 0:
            raise ValueError("Orbit search failed with code %d" % res)
        if not tab[vb]:
            return True, None
        pw = np.zeros(1 << 12, dtype = np.uint8)

        def element(x):
            """Return ``c`` in ``H`` with ``va * c == x``"""
            nonlocal pw
            while True:
                k = affine_rep_2_24_orbit_word(pM, pd, n_gen, va, x, tab,
                                               pw, len(pw))
                if k != -4:
                    break
                pw = np.zeros(2 * len(pw), dtype = np.uint8)
            if k < 0:
                raise ValueError("Word search failed with code %d" % k)
            c = ONE
            for j in pw[:k].tolist():
                c = c * gens[j]
            return c

        c = element(vb)
        if c**-1 * a * c == b:
            return True, c
        for _ in range(self.N_SIGN_Q):
            g = self.rand()
            x = _vecmat(vb, _mat_rows(g))
            # ``z`` fixes ``vb``: ``vb * g == x``, then back to ``va``
            # and forward to ``vb``
            z = g * element(x)**-1 * c
            h = c * z
            if h**-1 * a * h == b:
                return True, h
        return True, None

    _ORDERS = [(True, 'perm', False), ('perm', True, False),
               (False, 'perm', True)]
    PORTFOLIO_START = 2000      # first node limit of ``_search``
    PORTFOLIO_FACTOR = 4        # factor for increasing that limit

    def _search(self, a, b, max_nodes, order = (True, 'perm', False)):
        r"""Search a conjugator with two strategies in turn

        The search structure for ``a`` may follow the structure of
        :math:`G_{x0}` (``True``, see ``_choose_structured_vector``), or
        be chosen generically (``False``), or the search may use the
        permutation action of the stabilizer of a type-4 vector
        fixed by ``a`` (``'perm'``, see ``_perm_prepare``). Which of
        them is much faster depends on ``a``. So we run them in turn
        with an increasing limit for the number of nodes until one
        succeeds. The limit
        ``max_nodes`` applies to each of the two searches.
        """
        limit = self.PORTFOLIO_START
        while True:
            lim = limit if max_nodes is None else min(limit, max_nodes)
            for structured in order:
                chain = self._chain(a, structured)
                if structured == 'perm' and not chain._perm_ready():
                    continue
                try:
                    return chain.search(b, lim)
                except SearchLimitExceeded:
                    pass
            if max_nodes is not None and lim >= max_nodes:
                raise SearchLimitExceeded(
                    "Search limit of %d nodes exceeded" % max_nodes)
            limit *= self.PORTFOLIO_FACTOR

    def _conjugate_parallel(self, a, b, n):
        r"""Parallel version of the search, see ``conjugate``

        Every worker process runs the complete search, with its own
        random choices. The first definite answer is used and the other
        processes are terminated. Returns a pair ``(done, h)``; if
        ``done`` is ``False`` then the caller has to do a serial search.
        """
        with Workers(n) as w:
            if w.pool is None:
                return False, None
            orb_data = self._orbit0_data(w)  # while the workers start up
            tasks = [(self._gens, self._params(), orb_data, a, b,
                      self.max_nodes, getrandbits(32),
                      self._ORDERS[k % len(self._ORDERS)])
                     for k in range(n)]
            n_limit = 0
            for status, h in w.pool.imap_unordered(_task_conjugate, tasks):
                if status == 'found' and h**-1 * a * h == b:
                    return True, h
                elif status == 'none':
                    return True, None
                elif status == 'limit':
                    n_limit += 1
        if n_limit == n:
            raise SearchLimitExceeded(
                "Search limit of %d nodes exceeded" % self.max_nodes)
        return False, None


#####################################################################
# Worker functions for parallel computations
#####################################################################

_WORKER_GROUPS = {}


def _worker_group(gens, params, orb_data = None):
    r"""Return a ``Gx0Subgroup`` object cached in a worker process

    ``orb_data`` is the pickled orbit object of the group, as sent by
    the calling process, see method ``_orbit0_data``.
    """
    key = (tuple(tuple(g.as_tuples()) for g in gens), params)
    H = _WORKER_GROUPS.get(key)
    if H is None:
        _WORKER_GROUPS.clear()
        H = Gx0Subgroup(gens, *params)
        if orb_data is not None:
            table, orbit_gens = orb_data
            if isinstance(table, tuple):        # descriptor of shared memory
                table = attach_array(table)
            H._orbit0 = Orbit_Lin2((table, orbit_gens),
                                   (_map_bitmatrix, None))
        _WORKER_GROUPS[key] = H
    return H


def _seed_random(seed):
    random.seed(seed)
    np.random.seed(seed & 0xffffffff)


def _task_conjugate(args):
    r"""Run a complete conjugacy search in a worker process"""
    gens, params, orb_data, a, b, max_nodes, seed, order = args
    H = _worker_group(gens, params, orb_data)
    _seed_random(seed)
    H.clear_cache()
    try:
        h = H._search(a, b, max_nodes, order)
    except SearchLimitExceeded:
        return 'limit', None
    return ('none' if h is None else 'found'), h


def _task_centralizer(args):
    r"""Compute elements of a centralizer in a worker process"""
    gens, params, orb_data, a, hs, seed = args
    H = _worker_group(gens, params, orb_data)
    _seed_random(seed)
    zs = []
    for h in hs:
        t = H.conjugate(a, h**-1 * a * h, n_processes = 1)
        if t is None:
            raise RuntimeError("Conjugacy search failed for an element "
                "that is conjugate by construction")
        zs.append(t * h**-1)
    return zs
