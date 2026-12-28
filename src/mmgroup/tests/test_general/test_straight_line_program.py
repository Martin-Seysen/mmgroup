r"""Test class ``StraightLineProgram`` in module ``mmgroup.general``"""

import random
import pytest

from mmgroup.general import StraightLineProgram as SLP


class Perm:
    r"""Permutation group element, for testing"""
    def __init__(self, p):
        self.p = tuple(p)
    def __mul__(self, o):                    # apply self first
        return Perm(o.p[i] for i in self.p)
    def __pow__(self, e):
        n = len(self.p)
        if e < 0:
            inv = [0] * n
            for i, x in enumerate(self.p):
                inv[x] = i
            return Perm(inv) ** -e
        r = Perm(range(n))
        for _ in range(e):
            r = r * self
        return r
    def __eq__(self, o):
        return self.p == o.p
    def __hash__(self):
        return hash(self.p)


class Free:
    r"""Reduced word in a free group, for testing"""
    def __init__(self, w = ()):
        self.w = tuple(w)
    def __mul__(self, o):
        w = list(self.w)
        for x in o.w:
            if w and w[-1] == (x[0], -x[1]):
                w.pop()
            else:
                w.append(x)
        return Free(w)
    def __pow__(self, e):
        base = self if e >= 0 else Free((i, -s) for i, s in
                                        reversed(self.w))
        r = Free()
        for _ in range(abs(e)):
            r = r * base
        return r
    def __eq__(self, o):
        return self.w == o.w
    def __hash__(self):
        return hash(self.w)


def rand_perm(n):
    p = list(range(n))
    random.shuffle(p)
    return Perm(p)


def build_example():
    s = SLP(2)
    a, b = s.gen(0), s.gen(1)
    c = s.comm(a, b)
    d = s.pow(s.mul(c, a), 3)
    s.set_outputs([s.mul(d, s.inv(b))])
    return s

@pytest.mark.general
def test_validation():
    with pytest.raises(ValueError):
        SLP(1, [('gen', 1)])
    with pytest.raises(ValueError):
        SLP(1, [('gen', 0), ('mul', 0, 1)])
    with pytest.raises(ValueError):
        SLP(1, [('foo',)])
    with pytest.raises(ValueError):
        SLP(1, [('gen', 0), ('pow', 0, 1.5)])
    with pytest.raises(ValueError):
        SLP(1, [('gen', 0)], outputs = [3])


@pytest.mark.general
def test_evaluate_matches_direct():
    s = build_example()
    for _ in range(5):
        a, b = rand_perm(7), rand_perm(7)
        c = (a**-1 * b**-1) * (a * b)
        expected = ((c * a) ** 3) * b ** -1
        assert s.evaluate([a, b]) == expected
        assert s([a, b]) == expected


@pytest.mark.general
def test_free_group_word_expansion():
    s = build_example()
    x = [Free([(0, 1)]), Free([(1, 1)])]
    word = s.to_word()
    w = Free()
    for i, e in word:
        w = w * x[i] ** e
    assert w == s.evaluate(x)
    assert len(word) == s.word_length()[0]
    with pytest.raises(ValueError):
        s.to_word(max_length = 3)


@pytest.mark.general
def test_operators_and_compose():
    g = SLP.generators(3)
    t = g[0] * g[1] ** -1 * g[2] ** 2
    assert t.n_gen == 3 and len(t.outputs) == 1
    gens = [rand_perm(6) for _ in range(3)]
    assert t.evaluate(gens) == gens[0] * gens[1]**-1 * gens[2]**2
    # substitution
    inner = SLP.generators(3)
    subst = [inner[1] * inner[2], inner[0], inner[2] ** -1]
    u = t.compose(subst)
    h = [subst_k.evaluate(gens) for subst_k in subst]
    assert u.evaluate(gens) == t.evaluate(h)
    assert t.inverse().evaluate(gens) == t.evaluate(gens) ** -1


@pytest.mark.general
def test_neutral_element_and_shared_lines():
    s = SLP(1)
    a = s.gen(0)
    s.set_outputs([s.mul(s.one(), a)])
    p = rand_perm(5)
    assert s.evaluate([p]) == p
    assert s.evaluate([p], identity = Perm(range(5))) == p
    # sharing: 2**k-th power by repeated squaring stays short
    s = SLP(1)
    x = s.gen(0)
    for _ in range(40):
        x = s.mul(x, x)
    s.set_outputs([x])
    assert len(s) == 41
    assert s.word_length() == [2 ** 40]


@pytest.mark.general
def test_storage_and_multiple_outputs():
    s = build_example()
    s.set_outputs([s.outputs[0], 0, 1])
    t = SLP.from_data(s.to_data())
    assert t == s
    a, b = rand_perm(6), rand_perm(6)
    r = t.evaluate([a, b])
    assert r[1] == a and r[2] == b
    str(s), repr(s)


@pytest.mark.general
def test_with_gx0_elements():
    from mmgroup import Xsp2_Co1
    gens = [Xsp2_Co1('r', 'G_x0') for _ in range(2)]
    s = build_example()
    a, b = gens
    c = (a**-1 * b**-1) * (a * b)
    assert s.evaluate(gens) == ((c * a) ** 3) * b ** -1


@pytest.mark.general
def test_reduced():
    s = SLP(2)
    a, b = s.gen(0), s.gen(1)
    unused = s.pow(b, 5)
    x = s.mul(a, s.inv(a))
    y = s.mul(x, b)
    t = s.reduced([y])
    assert len(t) < len(s)
    p, q = rand_perm(5), rand_perm(5)
    assert t.evaluate([p, q]) == q
    assert s.reduced().evaluate([p, q]) == s.evaluate([p, q])
