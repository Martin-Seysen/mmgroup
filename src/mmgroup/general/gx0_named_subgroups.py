r"""Generators for named subgroups of :math:`G_{x0}`

Function ``named_subgroup_generators`` in this module computes a
list of generators of the intersection of :math:`G_{x0}` with a subgroup
of the Monster given by a name. These names are the same as the names
of subgroups accepted by function ``MM('r', name)``, e.g. ``'N_x0'``,
``'B'`` or ``'N_x0 & B'``; see section **The Monster group** of the
**API reference**. The result is used by the constructor of class
``Gx0Subgroup`` when it is called with a string instead of a list of
generators.

Subgroups of the Monster are described by a bitmap, see function
``_parse_group_description`` in module ``random_mm``. A bit set in
that bitmap means an additional condition on the elements of the
group; so a bitmap with more bits set describes a smaller group.
The bit ``FLAG_G_X0`` is always set here, so we compute the
intersection with :math:`G_{x0}`.

We have a table ``START_POINTS`` of bitmaps ``S`` of groups
:math:`H_S` for which we know the order and a way to generate them.
Given a bitmap ``X``, we consider the start points ``S`` that contain
all bits of ``X``; then :math:`H_S \subset H_X`. We take the start
point with the least Hamming distance to ``X`` and, among these,
the one with the largest order. Then we add random elements of
:math:`H_X` until the order of the generated group does not grow
any more (or is the known order of :math:`H_X`).

The generators of the start points are stored in module
``gx0_named_data``; so no group order has to be computed when a
start point is requested. They have been found by function
``search_start_generators``, and they are checked in the (slow) tests.
The remaining part of this docstring describes how they were found.

Generators of a start point are obtained as follows.
The quotient of :math:`N_{x0}` by its normal 2-subgroup
is the Mathieu group :math:`M_{24}`. So for subgroups
of :math:`N_{x0}` we start with standard generators of
:math:`M_{24}` as defined in the ATLAS of group representations, and
lift them to :math:`N_{x0}`. Each lift is multiplied with a random
element of the normal 2-subgroup. For :math:`Q_{x0}` we use 24
fixed generators. For the other start points we use random elements.
"""

import warnings

from mmgroup import Xsp2_Co1
from mmgroup import mat24
from mmgroup.structures.random_mm import _parse_group_description
from mmgroup.structures.random_mm import _embded_small_into_large
from mmgroup.structures.random_mm import _iter_tags_yxdp
from mmgroup.general.gx0_named_data import GENERATORS


# Bit in the bitmap returned by function ``_parse_group_description``
# that describes the intersection with the group G_x0
FLAG_G_X0 = 0x100
# Bit describing the intersection with N_0 (and hence with N_x0)
FLAG_N_0 = 0x200
# Bit describing the subgroup Q_x0
FLAG_Q_X0 = 0x4000
# The bits of the bitmap that describe a subgroup of the Monster
FLAG_MASK = 0xffffff
# Bits that describe a subgroup of G_x0 containing the 2-group of N_x0
# and not contained in N_x0
FLAGS_LARGE = 0x7f


#####################################################################
# Standard generators of the Mathieu group M_24
#####################################################################

# Standard generators of M_24 as permutations of the 24 points
# 0,...,23 of the Golay code. By the ATLAS of group representations
# they are two elements A, B of M_24 such that A is in class 2B,
# B is in class 3A, AB has order 23, and ABABABBABABBABB has order 4.
# Class 2B consists of the fixed-point-free involutions and class
# 3A consists of the elements of cycle type 1^6 3^6.

M24_STD_A = [4, 21, 5, 9, 0, 2, 22, 10, 16, 3, 7, 12,
             11, 14, 13, 20, 8, 18, 17, 23, 15, 1, 6, 19]
M24_STD_B = [11, 1, 2, 14, 8, 4, 13, 7, 5, 3, 17, 20,
             22, 21, 9, 15, 16, 19, 12, 10, 0, 6, 18, 23]


def m24_standard_generators():
    r"""Return standard generators of :math:`M_{24}` lifted to :math:`G_{x0}`

    The function returns a list of two instances of class ``Xsp2_Co1``
    that are the standard lifts (generators with tag ``p``) of the
    standard generators of :math:`M_{24}`. These lifts generate a
    group of order :math:`2^{11} \cdot |M_{24}|`, whose image in
    :math:`M_{24}` is the group :math:`M_{24}`.
    """
    return [Xsp2_Co1('p', mat24.perm_to_m24num(p))
            for p in (M24_STD_A, M24_STD_B)]


#####################################################################
# Table of start points
#####################################################################

_M24 = mat24.MAT24_ORDER
_CO1 = 4157776806543360000
_CO2 = 42305421312000
_U62 = 9196830720          # order of U_6(2)

# Each entry of the table has the form ``(bitmap, order, recipe)``.
# Recipes used for finding the stored generators (see function
# ``search_start_generators``): 'm24': lifts of standard generators
# of M_24 with random multipliers; 'q': the 24 standard generators of
# Q_x0, which are not stored; 'rand': random elements of the group.
# Some orders have been found by sampling only: 0x6301, 0x7300, 0x737f
# and the six groups 0x102, ..., 0x140 except 0x120 (2E_6).
START_POINTS = [
    (0x100,  2**25 * _CO1,        'rand'),  # G_x0
    (0x101,  2**24 * _CO2,        'rand'),  # G_x0 & B
    (0x300,  2**36 * _M24,        'm24'),   # N_x0 = N_0 & G_x0
    (0x1300, 2**35 * _M24,        'm24'),   # N_x0_e
    (0x2300, 2**12 * _M24,        'm24'),   # AutPL
    (0x3300, 2**11 * _M24,        'm24'),   # AutPL_e
    (0x4300, 2**25,               'q'),     # Q_x0
    (0x7300, 2**11,               'rand'),  # AutPL_e & Q_x0
    (0x6301, 2**12,               'rand'),  # AutPL & Q_x0 & B
    (0x737f, 2**11,               'rand'),  # all bits
    (0x102,  2992430846155161600, 'rand'),  # G_10
    (0x104,  66498463247892480,   'rand'),  # G_5t
    (0x108,  28499341391953920,   'rand'),  # G_3
    (0x110,  22166154415964160,   'rand'),  # G_5l
    (0x120,  2**23 * _U62 * 6,    'rand'),  # 2E_6 = 2^23.U_6(2).S_3
    (0x140,  4433230883192832,    'rand'),  # G_4
]

START_ORDERS = {s: o for s, o, _ in START_POINTS}

# Names of the bits in a bitmap, used for generating random elements
_BIT_NAMES = [
    (0x1, 'B'), (0x2, 'G_10'), (0x4, 'G_5t'), (0x8, 'G_3'),
    (0x10, 'G_5l'), (0x20, '2E_6'), (0x40, 'G_4'),
    (0x100, 'G_x0'), (0x200, 'N_0'), (0x1000, 'N_0_e'),
    (0x2000, 'AutPL'), (0x4000, 'Q_x0'),
]

def _bitmap_name(flags):
    r"""Return a name for a bitmap that can be passed to ``MM('r', .)``

    Bit 0x1000 together with 0x2000 yields the name ``AutPL_e``.
    """
    names = [n for b, n in _BIT_NAMES if flags & b]
    if flags & 0x3000 == 0x3000:
        names.remove('N_0_e')
        names.remove('AutPL')
        names.append('AutPL_e')
    return ' & '.join(names)


def _rand_elem(flags):
    r"""Return a random element of the subgroup given by a bitmap"""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return Xsp2_Co1('r', _bitmap_name(flags))


#####################################################################
# Generators of Q_x0 and random elements of the 2-group
#####################################################################

def q_x0_generators():
    r"""Return 24 generators of :math:`Q_{x0} = 2^{1+24}`

    These are the elements with tags ``d`` and ``x`` for the basis
    vectors with indices ``0,...,11`` of the Golay cocode and of the
    Golay code. The central element :math:`x_{-1}` is generated as
    a commutator.
    """
    gens = [Xsp2_Co1('d', 1 << i) for i in range(12)]
    gens += [Xsp2_Co1('x', 1 << i) for i in range(12)]
    return gens


_TAG_NAMES = {0x1: 'd', 0x2: 'p', 0x3: 'x', 0x4: 'y'}

def _random_2_group_element(flags):
    r"""Return random element of the normal 2-group of a group

    The element is a product of random elements with tags ``y``,
    ``x``, ``d`` as far as these elements are in the subgroup given by
    the bitmap ``flags``.
    """
    atoms = []
    for t in _iter_tags_yxdp(flags):
        tag = _TAG_NAMES[t >> 28]
        if tag != 'p':
            atoms.append((tag, t & 0xfffffff))
    return Xsp2_Co1(atoms)


def _start_generators(flags, recipe):
    r"""Return generators for the start point; they may generate too little

    This function is used for the search in function
    ``search_start_generators`` only.
    """
    if recipe == 'q':
        return q_x0_generators()
    if recipe == 'm24':
        return [g * _random_2_group_element(flags)
                for g in m24_standard_generators()]
    return [_rand_elem(flags), _rand_elem(flags)]


#####################################################################
# Main function
#####################################################################

MAX_ADDED = 40           # maximum number of added generators
MAX_GEN = 100            # maximum number of generators returned
BATCH = 3                # number of random elements added at a time
BATCH_2_GROUP = 20       # same, if the order is a power of 2
N_STABLE = 2             # stop if order stable after that many batches

def _order(gens):
    from mmgroup.general.gx0_subgroup import Gx0Subgroup
    return Gx0Subgroup(gens).order()


def _flags_from_name(name):
    r"""Return the bitmap for the intersection of a group with G_x0

    The bitmap is computed by function ``_parse_group_description``.
    It may raise ``ValueError`` for an illegal name. Then the bit for
    the intersection with :math:`G_{x0}` is set in the bitmap.
    """
    if not isinstance(name, str):
        raise TypeError("Name of a subgroup must be a string")
    flags = _parse_group_description(name) & FLAG_MASK
    return _embded_small_into_large(flags | FLAG_G_X0)


def _hamming(x, s):
    return bin(s & ~x).count('1')

def best_start_point(flags):
    r"""Return the start point to be used for the bitmap ``flags``

    The function returns a tuple ``(bitmap, order, recipe)``. The
    start point has all bits of ``flags`` set, the least Hamming
    distance to ``flags``, and the largest order among these.
    """
    cands = [t for t in START_POINTS if t[0] & flags == flags]
    return min(cands, key = lambda t: (_hamming(flags, t[0]), -t[1]))


def _grow(gens, flags, order, expected):
    r"""Add random elements of the group given by ``flags`` to ``gens``

    The function stops when the order of the generated group is
    ``expected`` (if given) or is stable. It returns ``(gens, order)``.
    """
    gens = list(gens)
    n_added, n_stable = 0, 0
    while n_stable < N_STABLE:
        if expected is not None and order == expected:
            return gens, order
        small_2 = order & (order - 1) == 0 and order <= 2**26
        if small_2:
            n_batch = BATCH_2_GROUP
        else:
            n_batch = BATCH
        new = [_rand_elem(flags) for _ in range(n_batch)]
        new_order = _order(gens + new)
        if expected is not None and new_order > expected:
            raise RuntimeError("Order too large for subgroup %#x" % flags)
        if new_order > order:
            if small_2:
                # keep only the elements that enlarge the group
                # (this is cheap for small 2-groups)
                for g in new:
                    o = _order(gens + [g])
                    if o > order:
                        gens.append(g)
                        order = o
                order = max(order, _order(gens))
            else:
                gens += new
                order = new_order
            n_stable = 0
        else:
            n_stable += 1
        n_added += n_batch
        if n_added > MAX_ADDED * 10 or len(gens) > MAX_GEN:
            raise RuntimeError("Could not generate subgroup %#x" % flags)
    return gens, order


def search_start_generators(flags):
    r"""Search for generators of a start point

    Here ``flags`` is the bitmap of a start point in table
    ``START_POINTS`` (not the bitmap for :math:`Q_{x0}`). The function
    returns a list of generators that generate a group of the
    order given in the table. This function has been used to
    generate the file ``gx0_named_data.py``; the result is random.
    """
    s, s_order, recipe = [t for t in START_POINTS if t[0] == flags][0]
    gens = _start_generators(s, recipe)
    gens, order = _grow(gens, s, _order(gens), s_order)
    if order != s_order:
        raise RuntimeError("Could not generate subgroup %#x" % s)
    return gens


def stored_start_generators(flags):
    r"""Return the generators of the start point with bitmap ``flags``"""
    if flags == 0x4300:
        return q_x0_generators()
    return [Xsp2_Co1(s) for s in GENERATORS[flags]]


def named_subgroup_generators(name):
    r"""Return generators of the intersection of a subgroup with :math:`G_{x0}`

    :param name: name of a subgroup of the Monster, as in function
        ``MM('r', name)``. Several names may be joined with ``'&'``
        for intersecting subgroups. The result is always intersected with
        :math:`G_{x0}`; so e.g. names ``'N_0'`` and ``'N_x0'`` give the
        same group, and ``'B'`` gives ``'G_x0 & B'``.

    The function returns a list of instances of class ``Xsp2_Co1``.
    It raises ``ValueError`` if the name is not the name of a subgroup,
    and ``RuntimeError`` if the group could not be generated.
    The order of the group is checked if it is known; otherwise
    a ``UserWarning`` is issued.
    """
    flags = _flags_from_name(name)
    s, s_order, recipe = best_start_point(flags)
    gens = stored_start_generators(s)
    if s != flags:
        expected = START_ORDERS.get(flags)
        gens, order = _grow(gens, flags, s_order, expected)
        if expected is None:
            warnings.warn("Order of subgroup '%s' has not been verified"
                % name, UserWarning)
    return gens
