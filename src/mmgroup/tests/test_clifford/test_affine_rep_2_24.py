"""Test the C functions in file ``affine_rep_2_24.c``"""

import random
import numpy as np
import pytest

from mmgroup.clifford12 import affine_rep_2_24_orbit_bfs
from mmgroup.clifford12 import affine_rep_2_24_orbit_word


def vecmat(v, m):
    r = 0
    for i in range(24):
        if (v >> i) & 1:
            r ^= m[i]
    return r & 0xffffff


def random_generators(n_gen, steps, dim, rng):
    gens = []
    for _ in range(n_gen):
        m = [1 << i for i in range(24)]
        for _ in range(steps):
            i, j = rng.sample(range(dim), 2)
            m[i] ^= m[j]
        gens.append((m, rng.randrange(1 << dim)))
    return gens


def pack(gens, rng):
    # Set garbage in bits above 23; the functions must ignore it
    pM = np.array([r | (rng.randrange(256) << 24) for m, _ in gens
                   for r in m], dtype=np.uint32)
    pd = np.array([d | (1 << 30) for _, d in gens], dtype=np.uint32)
    return pM, pd


def reference_orbit(v0, gens):
    seen = {v0}
    queue = [v0]
    for v in queue:
        for m, d in gens:
            u = vecmat(v, m) ^ d
            if u not in seen:
                seen.add(u)
                queue.append(u)
    return seen


@pytest.mark.xsp2co1
@pytest.mark.parametrize("n_gen, steps, dim", [
    (1, 30, 12), (2, 40, 12), (3, 60, 11), (5, 100, 12), (2, 10, 12),
])
def test_affine_orbit(n_gen, steps, dim):
    rng = random.Random(1000 * n_gen + steps)
    for _ in range(3):
        gens = random_generators(n_gen, steps, dim, rng)
        pM, pd = pack(gens, rng)
        v0 = rng.randrange(1 << dim)
        orbit = reference_orbit(v0, gens)
        # whole orbit
        tab = np.zeros(1 << 24, dtype=np.uint8)
        nv = np.zeros(1, dtype=np.uint32)
        res = affine_rep_2_24_orbit_bfs(pM, pd, n_gen, v0, 0xffffffff,
                                        tab, nv)
        assert res == 0
        assert nv[0] == len(orbit)
        assert set(np.nonzero(tab)[0].tolist()) == orbit
        pw = np.zeros(1 << 14, dtype=np.uint8)
        for w in rng.sample(sorted(orbit), min(20, len(orbit))):
            k = affine_rep_2_24_orbit_word(pM, pd, n_gen, v0, w, tab,
                                           pw, len(pw))
            assert k >= 0
            v = v0
            for j in pw[:k]:
                v = vecmat(v, gens[j][0]) ^ gens[j][1]
            assert v == w
            if k > 0:
                assert affine_rep_2_24_orbit_word(
                    pM, pd, n_gen, v0, w, tab, pw, k - 1) == -4
        # vector not in the orbit
        out = 1 << 20
        assert out not in orbit
        assert affine_rep_2_24_orbit_word(pM, pd, n_gen, v0, out, tab,
                                          pw, len(pw)) == -3
        # search stops early
        w = rng.choice(sorted(orbit))
        tab2 = np.zeros(1 << 24, dtype=np.uint8)
        assert affine_rep_2_24_orbit_bfs(pM, pd, n_gen, v0, w, tab2, nv) == 1
        assert tab2[w] != 0 and nv[0] <= len(orbit)
        tab3 = np.zeros(1 << 24, dtype=np.uint8)
        assert affine_rep_2_24_orbit_bfs(pM, pd, n_gen, v0, out, tab3, nv) == 0


@pytest.mark.xsp2co1
def test_affine_orbit_errors():
    tab = np.zeros(1 << 24, dtype=np.uint8)
    nv = np.zeros(1, dtype=np.uint32)
    pM = np.array([1 << i for i in range(24)], dtype=np.uint32)
    pd = np.zeros(1, dtype=np.uint32)
    assert affine_rep_2_24_orbit_bfs(pM, pd, 1, 1 << 24, 0, tab, nv) == -1
    assert affine_rep_2_24_orbit_bfs(pM, pd, 0, 0, 0, tab, nv) == -1
    # w == v0
    assert affine_rep_2_24_orbit_bfs(pM, pd, 1, 7, 7, tab, nv) == 1
    pw = np.zeros(4, dtype=np.uint8)
    assert affine_rep_2_24_orbit_word(pM, pd, 1, 7, 7, tab, pw, 4) == 0
    pM[3] = pM[2]                      # singular matrix
    assert affine_rep_2_24_orbit_bfs(pM, pd, 1, 0, 5, tab, nv) == -2
