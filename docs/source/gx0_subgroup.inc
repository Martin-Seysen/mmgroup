.. comment

   This is the content of the following section in the API reference,
   chapter "Computations in general groups":
   Subgroups of the group G_x0 and straight-line programs.
   It is meant to be included in file api.rst with the line
   ``.. include:: gx0_subgroup.inc``
   directly after the documentation of class ``Random_Subgroup``.


.. _gx0_subgroup_label:

Subgroups of :math:`G_{x0}` given by generators
-----------------------------------------------

Class ``Gx0Subgroup`` models a subgroup :math:`H` of the group
:math:`G_{x0}` of structure :math:`2^{1+24}.\mbox{Co}_1`. The group
:math:`H` is given by a list of generators, which are elements of
class ``Xsp2_Co1``. The class supports

 * finding an element of :math:`H` that conjugates a given element
   :math:`a` of :math:`G_{x0}` into another given element :math:`b`
   (method ``conjugate``),
 * a constructive membership test (methods ``contains`` and
   ``membership_slp``),
 * the generation of random elements (method ``rand``),
 * the computation of the order of :math:`H` (method ``order``),
 * the computation of the centralizer of an element in :math:`H`
   (method ``centralizer``).

A constructive membership test returns not only the information that an
element :math:`g` is in :math:`H`; it also returns a *straight-line
program* that computes :math:`g` from the generators of :math:`H`.
Straight-line programs are modelled by the independent class
``StraightLineProgram``, see section :ref:`slp_label`.

Example:

.. code-block:: python

    from mmgroup import Xsp2_Co1
    from mmgroup.general import Gx0Subgroup

    H = Gx0Subgroup([Xsp2_Co1('r', 'G_x0') for _ in range(3)])
    a = Xsp2_Co1('r', 'G_x0')            # a random element of G_x0
    h = H.rand()                         # a random element of H
    b = h**-1 * a * h
    c = H.conjugate(a, b)                # an element c of H with
    assert c**-1 * a * c == b            # c**-1 * a * c == b
    slp = H.membership_slp(c)            # c as a straight-line program
    assert slp.evaluate(H.generators) == c
    C = H.centralizer(a)                 # centralizer of a in H
    print(H.order(), C.order())


Mathematical background
.......................

*The action on the Leech lattice mod 2.*
Let :math:`Q = Q_{x0} = 2^{1+24}` be the normal subgroup of
:math:`G_{x0}` that is an extraspecial 2-group, and let
:math:`Z(Q) = \{\pm 1\}` be its centre. Then
:math:`V = Q / Z(Q) \cong \Lambda / 2 \Lambda \cong \mbox{GF}_2^{24}`,
where :math:`\Lambda` is the Leech lattice. Conjugation with an element
of :math:`G_{x0}` acts on :math:`V` from the right as a linear map
:math:`v \mapsto v \cdot \rho(g)`. The map :math:`\rho` is a
homomorphism from :math:`G_{x0}` onto :math:`\mbox{Co}_1` with kernel
:math:`Q`. A vector in :math:`V` is encoded as an integer, and
:math:`\rho(g)` is encoded as a list of 24 integers, as in class
``Orbit_Lin2``. An element of :math:`Q` is given by a vector in
:math:`V` and a sign. The subgroup :math:`K = H \cap Q` is the kernel
of the action of :math:`H` on :math:`V`.

*Stabilizer chains.*
Let :math:`v_0, \ldots, v_{k-1}` be vectors in :math:`V` (the
*base*). Put :math:`H_0 = H`, and let :math:`H_{i+1}` be the stabilizer
of :math:`v_i` in :math:`H_i`. We choose the base so that
:math:`H_k` acts trivially on :math:`V`, i.e. :math:`H_k = K`. Let
:math:`\Delta_i = v_i \cdot H_i` be the orbit of :math:`v_i`
under :math:`H_i`. The orbits are computed with class ``Orbit_Lin2``;
this class also provides, for every :math:`w \in \Delta_i`, a word
in the generators of :math:`H_i` that maps :math:`w` to :math:`v_i`
(*Schreier vector*). Generators of :math:`H_{i+1}` are obtained as
random Schreier generators, see :cite:`HE05`, Section 4.1: for a random
element :math:`g` of :math:`H_i` let :math:`m` be the word that maps
:math:`v_i \cdot g` back to :math:`v_i`; then :math:`g m` lies in
:math:`H_{i+1}`. Random elements of :math:`H_i` are produced by the
product replacement algorithm, see class ``Random_Subgroup``. Any
sufficient number of such elements generates :math:`H_{i+1}` with
overwhelming probability.

*Order of the group.*
The order of :math:`H` is
:math:`|H| = |K| \cdot \prod_{i=0}^{k-1} |\Delta_i|`.
The group :math:`K` is a subgroup of the extraspecial group
:math:`Q`. Let :math:`b_1, \ldots, b_m` be elements of :math:`K` whose
vectors in :math:`V` are linearly independent and span the
vector parts of all generators of :math:`K`. Then every element of
:math:`K` is a product :math:`\epsilon \cdot b_1^{e_1} \cdots b_m^{e_m}`
with :math:`e_i \in \{0, 1\}` and :math:`\epsilon = \pm 1`. We have
:math:`-1 \in K` if and only if some :math:`b_i^2`, some commutator
:math:`[b_i, b_j]`, or some generator times the inverse of the product
of the :math:`b_i` with the same vector part is equal to :math:`-1`.
So :math:`|K| = 2^m` or :math:`|K| = 2^{m+1}`.

*Constructive membership test (sifting).*
Let :math:`g \in G_{x0}`. Put :math:`g_0 = g`. For :math:`i = 0,
\ldots, k-1` compute :math:`w = v_i \cdot \rho(g_i)`. If :math:`w` is not
in :math:`\Delta_i` then :math:`g \notin H`. Otherwise let :math:`m_i`
be the word in the generators of :math:`H_i` that maps :math:`w` to
:math:`v_i`, and put :math:`g_{i+1} = g_i m_i`. For :math:`g \in H` the
elements :math:`g_i` are in :math:`H_i`. Finally, :math:`g_k` must act
trivially on :math:`V`, so it lies in :math:`Q`. Its vector part is
decomposed with respect to :math:`b_1, \ldots, b_m`, which gives an
element :math:`t` of :math:`K` with :math:`g_k = \pm t`. Then
:math:`g \in H` if and only if the sign is :math:`+1`, or the sign is
:math:`-1` and :math:`-1 \in K`. We obtain

.. math::

    g = \epsilon \cdot t \cdot m_{k-1}^{-1} \cdots m_0^{-1} ,
    \qquad \epsilon \in \{1, -1\} .

Every generator of every :math:`H_i` is stored together with a
straight-line program that expresses it in the generators of
:math:`H`. By substituting these programs into the equation above we
obtain a straight-line program for :math:`g` in the generators of
:math:`H`. This is what ``membership_slp`` returns. A word in the
generators of :math:`H` that is obtained by expanding such a program
may have a length of more than :math:`10^{12}`, but the program itself
has about 1700 lines for :math:`H = G_{x0}`.

*Checking the chain.*
Since generators of the stabilizers are chosen at random, the chain may
be too small. So the chain is checked with 25 random elements of
:math:`H`, which must all sift through the chain. If this check fails
then the number of random Schreier generators is doubled, up to three
times. A positive answer of ``contains`` is always correct, since it is
backed by a verified program. A negative answer is correct up to a
small probability, as explained in the section on randomization below.
The returned order is exact if the chain is complete.

*Conjugating elements.*
Let :math:`a, b \in G_{x0}`. We want :math:`h \in H` with
:math:`h^{-1} a h = b`. This is done in two parts.

First we look for an element :math:`h` of :math:`H` such that
:math:`\rho(h)` conjugates :math:`\rho(a)` into :math:`\rho(b)`. For this
purpose we compute a stabilizer chain of :math:`H` whose base
vectors :math:`v_i` are chosen in small subspaces of :math:`V` that
are invariant under :math:`\rho(a)`, namely the kernels of polynomials
in :math:`\rho(a)`. Suppose that :math:`t` conjugates :math:`a` into
:math:`b_i` and fixes :math:`v_0, \ldots, v_{i-1}`. Then :math:`t` maps
:math:`v_l \cdot \rho(a)^j` to :math:`v_l \cdot \rho(b_i)^j`, so the
image :math:`w` of :math:`v_i` satisfies linear equations that
are determined by the linear relations between the vectors
:math:`v_l \cdot \rho(a)^j`, :math:`l < i`. The candidates for
:math:`w` are the solutions of these equations that lie in the orbit
:math:`\Delta_i`. They are filtered further by necessary conditions:
the orbit under :math:`H` of :math:`v_i \rho(a)^j` and of
:math:`w \rho(b_i)^j` must be the same; :math:`v_i` and :math:`w` must
lie in the kernel and in the image of the same powers of irreducible
factors of the minimal polynomial of :math:`\rho(a)`, respectively
:math:`\rho(b_i)`; and the *order fingerprints* of :math:`v_i` and
:math:`w` must be equal. For a vector :math:`u \in V` and an element
:math:`g` of :math:`G_{x0}` let :math:`\hat u` be a lift of :math:`u` to
:math:`Q`. The order fingerprint of :math:`u` with respect to :math:`g`
is the unordered pair of the tuples of the orders of
:math:`\hat u g^e` and :math:`-\hat u g^e`, for small exponents
:math:`e`. If :math:`h` conjugates :math:`g` into :math:`g'` then
:math:`u` and :math:`u \cdot \rho(h)` have the same fingerprint with
respect to :math:`g` and :math:`g'`. This idea is taken from
Dietrich, Lee, Pisani and Rizzoli, *Finding 59:29 in the Monster*,
`arXiv:2607.28900 <https://arxiv.org/abs/2607.28900>`_, Lemma 16. It
reduces the number of nodes in the search tree considerably for
elements with a large fixed space on :math:`V`.

Second, let :math:`g_1` be a conjugator found in the first part, and
:math:`a_1 = g_1 b g_1^{-1}`. Then :math:`\rho(a_1) = \rho(a)`, so
:math:`a^{-1} a_1` is an element :math:`r` of :math:`Q`, and we need
:math:`c \in H` with :math:`c^{-1} a c = a_1`, where
:math:`\rho(c)` centralizes :math:`\rho(a)`. If :math:`c` lies in
:math:`K` then the vector part of :math:`a^{-1} c^{-1} a c` is linear in
the vector part of :math:`c`, and the sign is a quadratic function of
the coordinates of :math:`c` with respect to the basis
:math:`b_1, \ldots, b_m`. A quadratic function over :math:`\mbox{GF}_2`
has a zero if and only if it has a zero of weight at most 2, so
it suffices to test a few candidates. In general, :math:`c` is searched
in the group :math:`\tilde C` of the elements of :math:`H` whose image
in :math:`\mbox{Co}_1` centralizes :math:`\rho(a)`. Conjugation with
:math:`c \in \tilde C` maps :math:`a q`, :math:`q \in Q`, to
:math:`a q'` and acts on the vector part of :math:`q` as the affine map
:math:`v \mapsto v \cdot \rho(c) + \mbox{vec}([a, c])`. So we find the
vector part of :math:`c` by an orbit computation with class
``Orbit_Lin2`` for affine maps. The remaining sign is corrected with
random elements of the stabilizer of that vector in :math:`\tilde C`.
Generators of :math:`\tilde C` are obtained from quotients of different
conjugators found in randomized runs of the first part, and from
generators of :math:`K`.

Every result of method ``conjugate`` is verified, i.e.
:math:`h^{-1} a h = b` is checked in :math:`G_{x0}`.

*Centralizer.*
For :math:`a \in G_{x0}` the centralizer of :math:`a` in :math:`H` is
the stabilizer of :math:`a` under the conjugation action of :math:`H`.
Let :math:`h \in H` be random, and let :math:`t \in H` be an element
that conjugates :math:`a` into :math:`h^{-1} a h`, as returned by
method ``conjugate``. Then :math:`z = t h^{-1}` satisfies
:math:`z^{-1} a z = a`. These elements :math:`z` are Schreier generators
of the stabilizer of :math:`a` with respect to the orbit of :math:`a`
under conjugation, so a sufficient number of them generates the
centralizer :math:`C_H(a)` with overwhelming probability. If :math:`a` is
in :math:`H` then :math:`a` is added to the generators.

*Randomization.*
The following parts of the computation use random choices: the
random Schreier generators of the stabilizers, the choice of the base
vectors, the generators of the centralizer, and the order in which
candidates are tried in the search for conjugators. The result of every
positive answer is verified exactly. A negative answer (``None`` or
``False``) is only correct with high probability, since a stabilizer
may have been replaced by a proper subgroup. This probability is
reduced by increasing parameter ``n_stab_gen`` of the constructor.
The order of :math:`H` and the generators of a centralizer are subject
to the same probabilistic caveat.

*Parallel execution.*
Methods ``conjugate`` and ``centralizer`` have a keyword argument
``n_processes``. The default ``None`` means the global setting
made with function ``set_n_processes`` (default: one process, in which
case python's module ``multiprocessing`` is not imported at all). The
functions silently fall back to serial execution if processes cannot
be started. The following was found by profiling the code; the
timings are from a computer with two cores.

 * The time for building a stabilizer chain is almost completely spent
   in method ``_finalize`` of class ``Orbit_Lin2`` (a union-find
   computation in C over :math:`2^{24}` vectors, about 1 to 2 seconds
   per orbit). Level :math:`i+1` of a chain needs the result of level
   :math:`i`, so the levels are computed one after another. Therefore
   ``order``, ``contains``, ``membership_slp`` and the construction of
   the search structure in ``conjugate`` cannot be sped up with
   processes. The same holds for the benchmark of ``_finalize``.
 * For ``conjugate``, running time varies strongly with the random
   choices made in the search, for a few conjugacy classes. For one
   hard element of order 4 we observed 39, 71 and more than 170 seconds
   for the same input with different random choices. With
   ``n_processes = p`` the :math:`p` processes run the complete search
   independently with different random choices, the first definite
   answer is used, and the other processes are terminated. A naive
   split of the search tree into :math:`p` parts was tried first; it
   was slower, since the dead ends of the tree are very unevenly
   distributed. For easy elements parallel execution is slower than
   serial execution, since each process builds its own search
   structure: use it only for hard cases.
 * For ``centralizer``, the ``n_gen`` conjugations are distributed over
   the processes, while the calling process tests whether :math:`a` is
   in :math:`H`. Since the construction of the search structure is
   repeated in each process, this gains little, and only if there are
   more cores than processes.

The orbit of :math:`H` on :math:`V` (the first and most expensive
orbit of every chain) is computed once in the calling process, while
the worker processes start up. Its table is a numpy array of 128 MB. It
is copied once into a block of shared memory (module
``multiprocessing.shared_memory``), and every worker maps that block
and uses it directly. So the workers neither repeat the computation
(0.6 to 2 seconds) nor receive a copy of the table, and the memory used
is 128 MB in total instead of 128 MB per worker. The workers only read
the table; this has been checked for all queries used here (the C code
requires a writable buffer, so the block is mapped as writable). If
shared memory is not available, or if the file system holding it (on Linux
``/dev/shm``, often small in containers) has too little free space, then the table is sent to every worker by
pickling. The blocks are released when the method returns. The calling
process keeps the orbit, which also speeds up later calls.

On operating systems that start new processes by spawning (e.g.
Windows), a script that uses several processes must be protected with
``if __name__ == "__main__":``.

.. autofunction:: mmgroup.general.set_n_processes

.. autofunction:: mmgroup.general.get_n_processes

*Running times.*
The following timings have been measured with one core of a Linux
virtual machine. For :math:`H = G_{x0}` generated by three random
elements the order :math:`2^{25} \cdot |\mbox{Co}_1|` is obtained in
about 4 seconds. Finding a conjugator takes about 3 to 40 seconds,
depending on the element; the centralizer of an element of order 23
takes about 7 seconds. For small subgroups such as cyclic groups or
subgroups of :math:`Q` all methods take less than a few seconds.

.. note::

   The code of class ``Gx0Subgroup`` and class ``StraightLineProgram``,
   and of the tests and of this documentation, has been generated by
   Claude Sonnet 5.5 (model ID ``claude-sonnet-5-5``) of Anthropic, in
   an interactive session with the author of this package, and has been
   tested in that session. It has been checked against the following
   independent data: the order :math:`2^{25} \cdot |\mbox{Co}_1|` of
   :math:`G_{x0}`; the order 184 of the centralizer of an element of
   order 23 in :math:`G_{x0}`; the order of the centralizer of an
   element of :math:`Q_{x0}` corresponding to a type-4 vector of
   :math:`\Lambda / 2 \Lambda`; and exact verification of every
   conjugating element and of every straight-line program that
   has been returned.


Reference for class ``Gx0Subgroup``
...................................

.. autoclass:: mmgroup.general.Gx0Subgroup
   :members: generators, conjugate, contains, membership_slp,
             rand, order, centralizer, clear_cache

.. autoexception:: mmgroup.general.gx0_subgroup.SearchLimitExceeded


.. _slp_label:

Straight-line programs
----------------------

A straight-line program (SLP) describes how to compute elements of a
group from a list of generators, using a sequence of multiplications,
inversions and powers. Every line of the program is computed from
generators or from earlier lines. Since intermediate results are shared,
an SLP may be exponentially shorter than the corresponding word in the
generators. For example, the :math:`2^{40}`-th power of a generator is
computed by an SLP with 41 lines.

Class ``StraightLineProgram`` is independent of any particular group. A
group element only has to support multiplication, inversion
``g ** -1``, and powers ``g ** n`` for integers ``n``, where the
exponent 0 gives the neutral element. The same program can be
evaluated with different lists of generators, for example with the
generators of a group and with their images in a representation.

The lines of a program have one of the following forms:

.. table:: Lines of a straight-line program
  :widths: 25 75

  =====================  ==========================================
  Line                   Meaning
  =====================  ==========================================
  ``('gen', i)``         the generator number ``i``
  ``('one',)``           the neutral element
  ``('mul', a, b)``      the product of the lines ``a`` and ``b``
  ``('inv', a)``         the inverse of line ``a``
  ``('pow', a, n)``      the power ``n`` of line ``a``, ``n`` an
                         integer
  =====================  ==========================================

An index ``a`` or ``b`` must be less than the index of the line that
refers to it. The program also has a list of *outputs*, which are indices
of lines. By default, the last line is the only output. Programs may
be combined with the operators ``*`` and ``**``, and with method
``compose``. Method ``reduced`` removes the lines that are not
needed for the outputs.

Example:

.. code-block:: python

    from mmgroup.general import StraightLineProgram as SLP

    x, y = SLP.generators(2)      # programs for the two generators
    s = (x * y**-1) ** 3 * x      # an SLP for  (g0 * g1**-1)**3 * g0
    print(len(s), s.word_length())
    # s.evaluate([g0, g1]) works for any group elements g0, g1

.. autoclass:: mmgroup.general.StraightLineProgram
   :members: gen, one, mul, inv, pow, conj, comm, set_outputs,
             generators, evaluate, word_length, to_word, reduced,
             copy, compose, inverse, to_data, from_data
