r"""Straight-line programs for arbitrary groups

A *straight-line program* (SLP) describes how to compute elements of a
group from a list of *generators*, using a sequence of group operations.
Every line of the program is computed from generators or from earlier
lines, so intermediate results are shared. Hence an SLP may be
exponentially shorter than the corresponding word in the generators.

Class ``StraightLineProgram`` in this module is independent of any
particular group. A group element only has to support multiplication
``a * b``, inversion ``a ** -1``, and powers ``a ** n`` for integers
``n`` (the exponent 0 must return the neutral element). An SLP is
evaluated with a list of such generators; the same SLP may be evaluated
with different generators, e.g. with the generators of a group and with
their images in a representation.

Lines of an SLP
...............

Line :math:`k` of an SLP is a tuple, and it has one of the forms

 * ``('gen', i)``: the :math:`i`-th generator;
 * ``('one',)``: the neutral element;
 * ``('mul', a, b)``: the product of lines ``a`` and ``b``;
 * ``('inv', a)``: the inverse of line ``a``;
 * ``('pow', a, n)``: the power of line ``a`` with integer exponent ``n``.

Indices ``a`` and ``b`` must be smaller than the index of the line itself.
An SLP also has a list of *outputs*, which are indices of lines. By
default, the last line is the only output.

Operators
.........

Let ``x = StraightLineProgram.generators(n)`` be the list of the SLPs
that output the generators ``0, ..., n-1``. Then the products, inverses
and powers of these SLPs are again SLPs. So we may write e.g.
``x[0] * x[1] ** -1`` to obtain an SLP for the element
``g[0] * g[1] ** -1``. Operators work for SLPs with exactly one output.
"""

from numbers import Integral


class StraightLineProgram:
    r"""A straight-line program over an arbitrary group

    :param n_gen: number of generators the program refers to.
    :param lines: optional list of lines, see the module documentation.
    :param outputs: optional list of indices of the output lines.
        Default is the last line.

    Lines can also be added with the methods ``gen``, ``one``, ``mul``,
    ``inv``, ``pow``, ``conj`` and ``comm``; each of them returns the
    index of the line that has been created. Identical lines are
    created only once.
    """
    OPS = {'gen': 1, 'one': 0, 'mul': 2, 'inv': 1, 'pow': 2}

    def __init__(self, n_gen, lines = (), outputs = None):
        if not isinstance(n_gen, Integral) or n_gen < 0:
            raise ValueError("Number of generators must be an integer >= 0")
        self.n_gen = int(n_gen)
        self.lines = []
        self._index = {}
        self.outputs = None
        for line in lines:
            self._append(tuple(line), dedupe = False)
        if outputs is not None:
            self.set_outputs(outputs)
        elif self.lines:
            self.outputs = [len(self.lines) - 1]
        else:
            self.outputs = []

    # ------------------------------------------------------------
    # Construction of lines
    # ------------------------------------------------------------

    def _check_line(self, line):
        k = len(self.lines)
        if not line or line[0] not in self.OPS:
            raise ValueError("Illegal line in straight-line program: %s"
                % (line,))
        op = line[0]
        if len(line) != 1 + self.OPS[op]:
            raise ValueError("Wrong number of operands in line %d" % k)
        if op == 'gen':
            if not (isinstance(line[1], Integral)
                    and 0 <= line[1] < self.n_gen):
                raise ValueError("Bad generator index in line %d" % k)
        elif op == 'pow':
            if not isinstance(line[2], Integral):
                raise ValueError("Exponent in line %d is not an integer" % k)
            refs = (line[1],)
        elif op in ('mul', 'inv'):
            refs = line[1:]
        if op in ('mul', 'inv', 'pow'):
            for a in refs:
                if not (isinstance(a, Integral) and 0 <= a < k):
                    raise ValueError("Line %d refers to a line that is "
                        "not an earlier line" % k)

    def _append(self, line, dedupe = True):
        line = tuple(int(x) if isinstance(x, Integral) else x
                     for x in line)
        old = self._index.get(line)
        if dedupe and old is not None:
            return old
        self._check_line(line)
        self.lines.append(line)
        self._index.setdefault(line, len(self.lines) - 1)
        return len(self.lines) - 1

    def gen(self, i):
        r"""Add the generator ``i``; return the index of the line"""
        return self._append(('gen', i))

    def one(self):
        r"""Add the neutral element; return the index of the line"""
        return self._append(('one',))

    def mul(self, a, b):
        r"""Add the product of lines ``a`` and ``b``"""
        return self._append(('mul', a, b))

    def inv(self, a):
        r"""Add the inverse of line ``a``"""
        return self._append(('inv', a))

    def pow(self, a, n):
        r"""Add the power ``n`` of line ``a``; ``n`` is any integer"""
        return self._append(('pow', a, n))

    def conj(self, a, b):
        r"""Add the conjugate ``b**-1 * a * b``; return its line"""
        return self.mul(self.mul(self.inv(b), a), b)

    def comm(self, a, b):
        r"""Add the commutator ``a**-1 * b**-1 * a * b``"""
        return self.mul(self.mul(self.inv(a), self.inv(b)),
                        self.mul(a, b))

    def set_outputs(self, outputs):
        r"""Set the list of the indices of the output lines"""
        outputs = [int(o) for o in outputs]
        for o in outputs:
            if not 0 <= o < len(self.lines):
                raise ValueError("Output index %d out of range" % o)
        self.outputs = outputs

    @classmethod
    def generators(cls, n_gen):
        r"""Return the list of the SLPs of the ``n_gen`` generators"""
        res = []
        for i in range(n_gen):
            s = cls(n_gen)
            s.gen(i)
            s.outputs = [0]
            res.append(s)
        return res

    # ------------------------------------------------------------
    # Evaluation
    # ------------------------------------------------------------

    def __len__(self):
        return len(self.lines)

    def evaluate(self, generators, identity = None):
        r"""Evaluate the program

        :param generators: list of group elements, one for each
            generator of the program.
        :param identity: neutral element of the group. This is only
            needed if the program contains a ``'one'`` line and there
            is no generator to derive it from. Otherwise, it is
            computed as ``generators[0] ** 0``.

        The function returns the value of the output line; or the list
        of the values of the output lines if there is not exactly
        one output.
        """
        gens = list(generators)
        if len(gens) != self.n_gen:
            raise ValueError("Program needs %d generators, got %d"
                % (self.n_gen, len(gens)))
        val = []
        for line in self.lines:
            op = line[0]
            if op == 'gen':
                v = gens[line[1]]
            elif op == 'one':
                if identity is not None:
                    v = identity
                elif gens:
                    v = gens[0] ** 0
                else:
                    raise ValueError("Cannot compute neutral element")
            elif op == 'mul':
                v = val[line[1]] * val[line[2]]
            elif op == 'inv':
                v = val[line[1]] ** -1
            else:
                v = val[line[1]] ** line[2]
            val.append(v)
        if len(self.outputs) == 1:
            return val[self.outputs[0]]
        return [val[o] for o in self.outputs]

    __call__ = evaluate

    # ------------------------------------------------------------
    # Word length and expansion
    # ------------------------------------------------------------

    def word_length(self):
        r"""Return the lengths of the expanded words of the outputs

        The expanded word of an output is the product of generators and
        their inverses that arises when all shared lines are expanded;
        its length counts the generators, with multiplicity. Neutral
        elements count as 0. The result is a list of integers, one for
        each output.
        """
        n = []
        for line in self.lines:
            op = line[0]
            if op == 'gen':
                n.append(1)
            elif op == 'one':
                n.append(0)
            elif op == 'mul':
                n.append(n[line[1]] + n[line[2]])
            elif op == 'inv':
                n.append(n[line[1]])
            else:
                n.append(n[line[1]] * abs(line[2]))
        return [n[o] for o in self.outputs]

    def to_word(self, max_length = 1000000):
        r"""Expand the program into words in the generators

        For each output we return a list of pairs ``(i, e)``, meaning
        the generator ``i`` with exponent ``e = 1`` or ``e = -1``. The
        words are not reduced. A ``ValueError`` is raised if a word
        would be longer than ``max_length``. The function returns a
        single word if there is exactly one output; otherwise it
        returns a list of words.
        """
        if max(self.word_length(), default = 0) > max_length:
            raise ValueError("Expanded word is longer than max_length")
        words = []
        for line in self.lines:
            op = line[0]
            if op == 'gen':
                w = [(line[1], 1)]
            elif op == 'one':
                w = []
            elif op == 'mul':
                w = words[line[1]] + words[line[2]]
            elif op == 'inv':
                w = [(i, -e) for i, e in reversed(words[line[1]])]
            else:
                base, n = words[line[1]], line[2]
                if n < 0:
                    base = [(i, -e) for i, e in reversed(base)]
                w = base * abs(n)
            words.append(w)
        res = [words[o] for o in self.outputs]
        return res[0] if len(res) == 1 else res

    # ------------------------------------------------------------
    # Combination of programs
    # ------------------------------------------------------------

    def copy(self):
        return StraightLineProgram(self.n_gen, self.lines, self.outputs)

    def reduced(self, outputs = None):
        r"""Return a copy that contains only the lines needed for the outputs

        If ``outputs`` is given then it is a list of line indices of
        this program that become the outputs of the returned program;
        otherwise the current outputs are kept. Lines that are not
        needed for computing the outputs are dropped, and the
        remaining lines are renumbered.
        """
        outs = list(self.outputs if outputs is None else outputs)
        needed = set(outs)
        for k in range(len(self.lines) - 1, -1, -1):
            if k in needed:
                line = self.lines[k]
                if line[0] == 'mul':
                    needed.update(line[1:3])
                elif line[0] in ('inv', 'pow'):
                    needed.add(line[1])
        res = StraightLineProgram(self.n_gen)
        new = {}
        for k, line in enumerate(self.lines):
            if k not in needed:
                continue
            op = line[0]
            if op == 'mul':
                line = ('mul', new[line[1]], new[line[2]])
            elif op == 'inv':
                line = ('inv', new[line[1]])
            elif op == 'pow':
                line = ('pow', new[line[1]], line[2])
            new[k] = res._append(line)
        res.set_outputs([new[o] for o in outs])
        return res

    def _merge(self, other):
        r"""Append the lines of ``other`` to ``self``

        Return the list of the new indices of the outputs of ``other``.
        Both programs must refer to the same generators.
        """
        if other.n_gen != self.n_gen:
            raise ValueError("Programs refer to different numbers of "
                "generators")
        new = []
        for line in other.lines:
            op = line[0]
            if op == 'mul':
                line = ('mul', new[line[1]], new[line[2]])
            elif op == 'inv':
                line = ('inv', new[line[1]])
            elif op == 'pow':
                line = ('pow', new[line[1]], line[2])
            new.append(self._append(line))
        return [new[o] for o in other.outputs]

    def _single(self):
        if len(self.outputs) != 1:
            raise ValueError("Operation needs a program with one output")
        return self.outputs[0]

    def __mul__(self, other):
        if not isinstance(other, StraightLineProgram):
            return NotImplemented
        res = self.copy()
        a = res._single()
        b = res._merge(other)
        if len(b) != 1:
            raise ValueError("Operation needs a program with one output")
        res.set_outputs([res.mul(a, b[0])])
        return res

    def __pow__(self, n):
        if not isinstance(n, Integral):
            return NotImplemented
        res = self.copy()
        a = res._single()
        if n == -1:
            res.set_outputs([res.inv(a)])
        elif n == 1:
            pass
        else:
            res.set_outputs([res.pow(a, int(n))])
        return res

    def inverse(self):
        r"""Return the program for the inverse of the output"""
        return self ** -1

    def compose(self, programs):
        r"""Substitute programs for the generators of this program

        Here ``programs`` is a list of programs with one output each,
        one for each generator of this program. All of these programs
        must refer to the same generators. The function returns the
        program that computes the outputs of this program with
        its generators replaced by the outputs of ``programs``.
        """
        programs = list(programs)
        if len(programs) != self.n_gen:
            raise ValueError("Need one program for each generator")
        if not programs:
            return self.copy()
        res = StraightLineProgram(programs[0].n_gen)
        images = [res._merge(p) for p in programs]
        if any(len(im) != 1 for im in images):
            raise ValueError("Substituted programs need one output")
        new = []
        for line in self.lines:
            op = line[0]
            if op == 'gen':
                new.append(images[line[1]][0])
                continue
            if op == 'mul':
                new.append(res.mul(new[line[1]], new[line[2]]))
            elif op == 'inv':
                new.append(res.inv(new[line[1]]))
            elif op == 'pow':
                new.append(res.pow(new[line[1]], line[2]))
            else:
                new.append(res.one())
        res.set_outputs([new[o] for o in self.outputs])
        return res

    # ------------------------------------------------------------
    # Storage and comparison
    # ------------------------------------------------------------

    def to_data(self):
        r"""Return the program as a structure of lists and integers

        The result consists of lists, tuples, strings and integers only.
        It can be stored e.g. with ``json`` or ``pickle`` and converted
        back with method ``from_data``.
        """
        return {'n_gen': self.n_gen,
                'lines': [list(l) for l in self.lines],
                'outputs': list(self.outputs)}

    @classmethod
    def from_data(cls, data):
        r"""Recreate a program from the output of ``to_data``"""
        return cls(data['n_gen'], data['lines'], data['outputs'])

    def __eq__(self, other):
        return (isinstance(other, StraightLineProgram)
            and self.n_gen == other.n_gen
            and self.lines == other.lines
            and self.outputs == other.outputs)

    __hash__ = None

    def __repr__(self):
        return ("<StraightLineProgram: %d generators, %d lines, "
            "outputs %s>" % (self.n_gen, len(self.lines), self.outputs))

    def __str__(self):
        out = []
        for k, line in enumerate(self.lines):
            op = line[0]
            if op == 'gen':
                s = "g%d" % line[1]
            elif op == 'one':
                s = "1"
            elif op == 'mul':
                s = "x%d * x%d" % line[1:]
            elif op == 'inv':
                s = "x%d ** -1" % line[1]
            else:
                s = "x%d ** %d" % line[1:]
            out.append("x%d = %s" % (k, s))
        out.append("output: " + ", ".join("x%d" % o for o in self.outputs))
        return "\n".join(out)
