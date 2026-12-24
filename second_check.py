#!/usr/bin/env python3
"""Second check of "Line percolation and maximal arcs in finite projective planes". Shares no code with verify.py.

The planes come from perfect difference sets: the points are 0, ..., q^2 + q and the lines are the shifts of one set. The
infection goes line by line, in changing order, which gives the same final set as the rounds.

  1. q = 2, 3: Lemma 2.1 for every set of points and every r, and the numbers M_r.
  2. q = 4: the smallest sets B of Lemma 2.1 for r = 4 and r = 3 among all 2^21 sets.
  3. q = 5, r = 5: every set with at most 9 points that has a second point on every line through one of its points. None of them
     is without tangents, so M_5 = 21.
  4. The arithmetic in the proof of Proposition 3.3.
  5. sets.json: for every row of Table 1 a set as in Lemma 2.1. The lines are found from pairs of points with determinants. The
     sets with 12 and 22 points are compared with the descriptions in the proof of Proposition 3.3.
  6. Corollary 3.2 for q = 2, 4, ..., 64: for which r is q + 2 - r a divisor of q.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import collections
import itertools
import json
import pathlib

DIFFERENCE_SETS = {2: [0, 1, 3], 3: [0, 1, 3, 9], 4: [0, 1, 4, 14, 16], 5: [0, 1, 3, 8, 12, 18]}


def stop(text):
    raise SystemExit('ERROR: ' + text)


def lines_of(q):
    d, size = DIFFERENCE_SETS[q], q * q + q + 1
    differences = sorted((a - b) % size for a, b in itertools.permutations(d, 2))
    if differences != list(range(1, size)):
        stop('not a perfect difference set')
    return [frozenset((a + i) % size for a in d) for i in range(size)]


def infect(start, lines, r, turn):
    """Infect one line after the other until nothing changes. turn changes the order in which the lines are looked at."""
    sick = set(start)
    waiting = collections.deque(lines[turn:] + lines[:turn])
    idle = 0
    while idle < len(waiting):
        line = waiting.popleft()
        waiting.append(line)
        idle += 1
        if len(line & sick) >= r and not line <= sick:
            sick |= line
            idle = 0
    return sick


def small_planes():
    for q in (2, 3):
        lines = lines_of(q)
        size = len(lines)
        for r in range(2, q + 2):
            n = q + 2 - r
            largest, smallest = 0, size
            for k in range(size):
                for a in itertools.combinations(range(size), k):
                    end = infect(a, lines, r, sum(a) % size)
                    b = set(range(size)) - set(a)
                    good = all(len(line & b) == 0 or len(line & b) >= n for line in lines)
                    if (len(end) == k) != good:
                        stop('Lemma 2.1')
                    if len(end) < size:
                        largest = max(largest, k)
                    if good:
                        smallest = min(smallest, len(b))
            if largest != size - smallest:
                stop('M_r and the smallest set B')
            if (largest == (q + 1) * (r - 1)) != (q % n == 0):       # q = 2, 3: the only degrees that divide q are 1 and q
                stop('Theorem 1.3')
            print('q=%d r=%d: Lemma 2.1 for all sets, M_r = %d' % (q, r, largest))


def order_four():
    masks = [sum(1 << x for x in line) for line in lines_of(4)]
    ones = bytes(bin(x).count('1') for x in range(1 << 11))
    for n, least, number in ((2, 6, 168), (3, 12, 210)):
        sizes = collections.Counter()
        for b in range(1, 1 << 21):
            for m in masks:
                c = b & m
                if c and ones[c & 2047] + ones[c >> 11] < n:
                    break
            else:
                sizes[bin(b).count('1')] += 1
        if min(sizes) != least or sizes[least] != number:
            stop('order 4')
        print('q=4 r=%d: all sets, the smallest sets B have %d points, there are %d, M_r = %d' % (6 - n, least, number, 21 - least))


def order_five():
    lines = lines_of(5)
    through = [sorted(line - {0}) for line in lines if 0 in line]
    others = [sum(1 << x for x in line) for line in lines if 0 not in line]
    # B may be shifted so that it contains 0. Every line through 0 needs another point of B.
    options = [[(k, sum(1 << x for x in c)) for k in range(1, 6) for c in itertools.combinations(line, k)] for line in through]
    level = [(1, 1)]
    for i, option in enumerate(options):
        left = len(options) - 1 - i
        level = [(s + k, b | c) for s, b in level for k, c in option if s + k + left <= 9]
    for s, b in level:
        for m in others:
            c = b & m
            if c and not c & (c - 1):            # a line with exactly one point
                break
        else:
            stop('a set without tangents that has %d points' % s)
    two = (lines[0] | lines[1]) - (lines[0] & lines[1])
    rest = set(range(31)) - two
    if len(two) != 10 or infect(rest, lines, 5, 0) != rest:
        stop('two lines without their common point')
    print('q=5 r=5: %d sets with at most 9 points, all have tangents, M_5 = %d' % (len(level), len(rest)))


def counting():
    """No set B as in Lemma 2.1 has 1 + (q + 1)(n - 1) + e points if this is less than the number least."""
    for q, n, least in ((5, 2, 10), (7, 3, 21), (7, 2, 12), (8, 3, 22)):
        points, base = q * q + q + 1, 1 + (q + 1) * (n - 1)
        if q % n == 0:
            stop('e = 0')
        for e in range(1, least - base):
            size = base + e
            total = [x for x in range(e * size // (n + 1) + 1) if e > 1 or (n + 1) * x == size]                     # (i) and (ii)
            total = [x for x in total if (q + 1) * x - e * size >= size % n * (points - size)]                       # (iii)
            if total and (q, n, e) == (8, 3, 2):
                k = [k for k in range(size // 5 + 1) if (size - 5 * k) % 2 == 0 and (8 * 5 * k + 7 * (size - 5 * k)) % 3 == 0]
                if k == [3] and 2 * (size - 5 * 3) // 4 == 3 and size - 5 * 3 < 4 + 3 + 2:
                    total = []
            if total:
                stop('q=%d n=%d e=%d is not excluded' % (q, n, e))
        print('q=%d r=%d: a set B has at least %d points, so M_r <= %d' % (q, q + 2 - n, least, points - least))


class Field:
    """The fields of sets.json. Elements are tuples (a_0, a_1, ...) that stand for a_0 + a_1 x + ... ."""

    def __init__(self, q):
        self.p, self.h, self.tail = {4: (2, 2, (1, 1)), 5: (5, 1, (0,)), 7: (7, 1, (0,)), 8: (2, 3, (1, 1, 0)), 9: (3, 2, (1, 0))}[q]
        self.zero = (0,) * self.h                # x^h = -(tail[0] + tail[1] x + ...)
        self.elements = [self.element(k) for k in range(q)]
        self.one = self.elements[1]
        for a in self.elements[1:]:
            if len({self.times(a, b) for b in self.elements}) != q:
                stop('not a field')

    def element(self, k):
        """The element that sets.json writes as the number k."""
        return tuple(k // self.p ** i % self.p for i in range(self.h))

    def plus(self, a, b, sign=1):
        return tuple((x + sign * y) % self.p for x, y in zip(a, b))

    def times(self, a, b):
        result = self.zero
        for c in reversed(b):                    # Horner's rule: result * x + c * a
            top = result[-1]
            result = tuple((s - top * t + c * x) % self.p for s, t, x in zip((0,) + result[:-1], self.tail, a))
        return result


def sets_from_file():
    data = json.loads(pathlib.Path(__file__).resolve().with_name('sets.json').read_text(encoding='utf-8'))
    found = {}
    for entry in data['sets']:
        q, r = entry['q'], entry['r']
        n, f = q + 2 - r, Field(q)
        b = [tuple(map(f.element, v)) for v in entry['complement']]
        if any(next(c for c in v if c != f.zero) != f.one for v in b) or len(set(b)) != len(b):
            stop('a point is not normalized or occurs twice')

        def determinant(u, v, w):
            total = f.zero
            for i, j, k, sign in ((0, 1, 2, 1), (1, 2, 0, 1), (2, 0, 1, 1), (0, 2, 1, -1), (1, 0, 2, -1), (2, 1, 0, -1)):
                total = f.plus(total, f.times(f.times(u[i], v[j]), w[k]), sign)
            return total

        numbers = set()
        for u in b:
            on_line = []                         # the other points of B, sorted by the line through u
            for w in b:
                if w != u:
                    for group in on_line:
                        if determinant(u, group[0], w) == f.zero:
                            group.append(w)
                            break
                    else:
                        on_line.append([w])
            if n > 1 and len(on_line) != q + 1 or min(map(len, on_line)) < n - 1:
                stop('a line with fewer than %d points of B' % n)
            numbers.update(len(group) + 1 for group in on_line)
        size = q * q + q + 1 - len(b)
        if size != entry['size'] or (numbers == {n}) != (size == (q + 1) * (r - 1)):
            stop('size of a set in sets.json')
        found[q, r] = size
        if (q, r) == (7, 7):                     # xy = 1 or xy = -1
            minus = f.plus(f.zero, f.one, -1)
            if set(b) != {(f.one, x, y) for x in f.elements for y in f.elements if f.times(x, y) in (f.one, minus)}:
                stop('the set with 12 points')
        if (q, r) == (8, 7):
            t = [x for x in f.elements if f.plus(f.plus(x, f.times(x, x)), f.times(f.times(x, x), f.times(x, x))) == f.zero]
            if len(t) != 4 or set(b) != {(f.one, x, y) for x in t for y in t} | {(f.zero, f.one, m) for m in f.elements[2:]}:
                stop('the set with 22 points')
        print('q=%d r=%d: %d points, every line has 0 or at least %d of them, %d infected points do not percolate' % (q, r, len(b), n, size))
    if found != {(4, 4): 15, (5, 5): 21, (7, 6): 36, (7, 7): 45, (8, 6): 45, (8, 7): 51, (8, 8): 63, (9, 9): 76}:
        stop('Table 1')


def divisors():
    for h in range(1, 7):
        q = 2 ** h
        good = [r for r in range(2, q + 2) if q % (q + 2 - r) == 0]
        if good != sorted(q + 2 - 2 ** m for m in range(h + 1)):
            stop('powers of 2')
        if len([r for r in good if 2 * r >= q + 4]) != h or len([r for r in range(2, q + 2) if 2 * r >= q + 4]) != q // 2:
            stop('number of values of r')
    print('q = 2, 4, ..., 64: the conjecture holds in PG(2,q) for log_2(q) of the q/2 values of r')


if __name__ == '__main__':
    small_planes()
    order_four()
    order_five()
    counting()
    sets_from_file()
    divisors()
    print('CONFIRMED')
