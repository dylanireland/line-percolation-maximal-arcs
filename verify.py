#!/usr/bin/env python3
"""Checks the statements of "Line percolation and maximal arcs in finite projective planes" on small planes.

The planes PG(2,q) are built from coordinates, and the infection is run as it is defined: in every round all points of
all lines with at least r infected points become infected.

  1. q = 2, 3: all sets of points and all r from 2 to q + 1. Theorem 1.3 is compared with a list of all maximal arcs.
  2. q = 4: for every r all sets with M_r and with M_r + 1 points, again compared with the maximal arcs.
  3. q = 5 and 7, r = q: a complete search for the smallest sets B that no line meets in exactly one point.
  4. sets.json: for every row of Table 1 a set with M_r points that does not percolate.
  5. The maximal arcs of Denniston for q = 4, 8, 16: lines, infection from the complement, dual arc.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import json
import os
import sys
from itertools import combinations

popcount = getattr(int, 'bit_count', None) or (lambda x: bin(x).count('1'))
# q: (p, coefficients of 1, x, x^2, ... of the polynomial that defines the field). Elements are numbers in base p.
FIELDS = {4: (2, (1, 1, 1)), 8: (2, (1, 1, 0, 1)), 9: (3, (1, 0, 1)), 16: (2, (1, 1, 0, 0, 1))}
# (q, r): M_r. The rows of Table 1, and PG(2,9) with r = 9
TABLE = {(4, 4): 15, (5, 5): 21, (7, 6): 36, (7, 7): 45, (8, 6): 45, (8, 7): 51, (8, 8): 63, (9, 9): 76}


def need(ok, text):
    if not ok:
        print('ERROR:', text)
        sys.exit(1)


def field(q):
    """Tables of addition and multiplication."""
    if q not in FIELDS:
        return [[(a + b) % q for b in range(q)] for a in range(q)], [[a * b % q for b in range(q)] for a in range(q)]
    p, f = FIELDS[q]
    h = len(f) - 1

    def digits(a):
        return [a // p ** i % p for i in range(h)]

    def number(d):
        return sum(c * p ** i for i, c in enumerate(d))

    def times(a, b):
        z = [0] * (2 * h)
        for i, u in enumerate(digits(a)):
            for j, v in enumerate(digits(b)):
                z[i + j] += u * v
        for k in range(2 * h - 1, h - 1, -1):
            c, z[k] = z[k], 0
            for i in range(h):
                z[k - h + i] -= c * f[i]
        return number([c % p for c in z[:h]])

    add = [[number([(u + v) % p for u, v in zip(digits(a), digits(b))]) for b in range(q)] for a in range(q)]
    return add, [[times(a, b) for b in range(q)] for a in range(q)]


class Plane:
    """PG(2,q). A set of points is a whole number whose binary digits belong to the points."""

    def __init__(self, q):
        self.q, (self.add, self.mul) = q, field(q)
        need(all(sorted(self.mul[a]) == list(range(q)) for a in range(1, q)), 'not a field')
        self.points = [(1, x, y) for x in range(q) for y in range(q)] + [(0, 1, y) for y in range(q)] + [(0, 0, 1)]
        self.index = {v: i for i, v in enumerate(self.points)}
        self.size = len(self.points)
        self.full = (1 << self.size) - 1
        self.lines = [sum(1 << i for i, v in enumerate(self.points) if self.form(u, v) == 0) for u in self.points]
        self.through = [[k for k, l in enumerate(self.lines) if l >> i & 1] for i in range(self.size)]
        need(self.size == q * q + q + 1 and all(popcount(l) == q + 1 for l in self.lines), 'wrong number of points')
        need(all(popcount(l & m) == 1 for l, m in combinations(self.lines, 2)), 'two lines that do not meet in one point')

    def form(self, u, v):
        s = 0
        for a, b in zip(u, v):
            s = self.add[s][self.mul[a][b]]
        return s

    def set_of(self, points):
        return sum(1 << i for i in {self.index[tuple(v)] for v in points})

    def closure(self, a, r):
        """The infected points at the end if the points of a are infected at the beginning."""
        while True:
            c = a
            for l in self.lines:
                if popcount(l & a) >= r:
                    c |= l
            if c == a:
                return a
            a = c

    def is_arc(self, b, n):
        """Is b a maximal arc of degree n, that is, not empty and every line has 0 or n points of b?"""
        return b != 0 and all(popcount(l & b) in (0, n) for l in self.lines)


def all_sets(q):
    p = Plane(q)
    for r in range(2, q + 2):
        n = q + 2 - r
        top = (q + 1) * (r - 1)
        stuck = [a for a in range(p.full + 1) if p.closure(a, r) != p.full]
        largest = max(map(popcount, stuck))
        arcs = {b for b in range(p.full + 1) if p.is_arc(b, n)}
        need(q * (r - 1) + 1 <= largest <= top, 'the bounds of Theorem 1.1')
        need({a for a in stuck if popcount(a) == top} == {p.full ^ b for b in arcs}, 'Theorem 1.3')
        need((largest == top) == (len(arcs) > 0) and (not arcs or q % n == 0), 'Theorem 1.3')
        print('q=%d r=%d: all sets, M_r = %d, upper bound %d, maximal arcs of degree %d: %d' % (q, r, largest, top, n, len(arcs)))


def order_four():
    q, p = 4, Plane(4)
    single = [1 << i for i in range(p.size)]
    for r, largest, number in ((2, 5, 21), (3, 9, 210), (4, 15, 168), (5, 20, 21)):
        n = q + 2 - r
        top = (q + 1) * (r - 1)
        # all subsets of a set that does not percolate do not percolate either, so it is enough to look at one size
        need(all(p.closure(sum(c), r) == p.full for c in combinations(single, largest + 1)), 'a larger set that does not percolate')
        stuck = {a for a in map(sum, combinations(single, largest)) if p.closure(a, r) != p.full}
        need(len(stuck) == number, 'number of largest sets')
        need(largest <= top and (largest == top) == (q % n == 0), 'Theorem 1.3')
        if largest == top:
            need({p.full ^ a for a in stuck} == {b for b in map(sum, combinations(single, p.size - top)) if p.is_arc(b, n)}, 'Theorem 1.3')
        print('q=4 r=%d: all sets with %d and with %d points, M_r = %d, upper bound %d, largest sets: %d' % (r, largest, largest + 1, largest, top, number))


def small_sets(p, n, start, limit):
    """All sets B that contain start, have at most limit points and meet every line in 0 or at least n points. Sets that
    contain a smaller one of this kind may be missing, so the list is complete if all its members have limit points."""
    found = []

    def go(chosen, free):
        while True:
            size = popcount(chosen)
            count = [popcount(l & chosen) for l in p.lines]
            rest = chosen
            while rest:                          # the lines through a point have no other point in common
                i = (rest & -rest).bit_length() - 1
                rest &= rest - 1
                if size + sum(n - count[k] for k in p.through[i] if count[k] < n) > limit:
                    return
            pick, width, forced = 0, None, 0
            for l, c in zip(p.lines, count):
                if 0 < c < n:
                    w = popcount(l & free)
                    if c + w < n:
                        return
                    if c + w == n:
                        forced |= l & free
                    elif width is None or w < width:
                        pick, width = l & free, w
            if not forced:
                break
            chosen |= forced
            free &= ~forced
        if width is None:
            found.append(chosen)
            return
        while pick:
            x = pick & -pick
            pick ^= x
            free ^= x
            go(chosen | x, free)

    go(start, p.full & ~start)
    return found


def sets_without_tangents():
    # Test of the search: the numbers of all smallest sets are known from the first two parts, 78, 168 and 210. A smallest set
    # with k points contains a given point for k of the q^2 + q + 1 points, on average, and the plane looks the same at all points.
    for q, n, size, number in ((3, 2, 6, 78), (4, 2, 6, 168), (4, 3, 12, 210)):
        p = Plane(q)
        b = small_sets(p, n, 1, size)
        need({popcount(x) for x in b} == {size} and len(set(b)) == len(b) == number * size // p.size, 'test of the search')
    # q = 5: 465 pairs of lines without the common point and the interior points of 3100 conics (Van de Voorde), 10 points each
    p = Plane(5)
    b = small_sets(p, 2, 1, 10)
    need({popcount(x) for x in b} == {10} and len(set(b)) == (465 + 3100) * 10 // 31, 'smallest sets without tangents, q = 5')
    need(all(p.closure(p.full ^ x, 5) == p.full ^ x for x in b) and p.size - 10 == TABLE[5, 5], 'q = 5')
    print('q=5 r=5: complete search, the %d smallest sets B with a given point have 10 points, M_r = 21, upper bound 24' % len(b))
    # q = 7: B may be moved so that it contains four given points. B is not contained in a line, because another line through
    # one of its points would be a tangent. So there are P1, P2, P3 in B that are not on a line. If B has a point on none
    # of the lines P1P2, P1P3, P2P3, this is a fourth point such that no three of the four are on a line. If B has points
    # X on P1P2 and Y on P1P3 other than P1, P2, P3, then X, Y, P2, P3 are such four points. Otherwise, up to the names, B
    # consists of P3 and of points on P1P2, and a line through P1 without P2 and P3 is a tangent. Finally, PG(2,7) has a
    # collineation that moves any four points of this kind to the four points of frame.
    p = Plane(7)
    frame = p.set_of([(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)])
    b = small_sets(p, 2, frame, 12)
    need({popcount(x) for x in b} == {12} and p.size - 12 == TABLE[7, 7], 'smallest sets without tangents, q = 7')
    need(all(p.closure(p.full ^ x, 7) == p.full ^ x for x in b), 'q = 7')
    print('q=7 r=7: complete search, the %d smallest sets B with four given points have 12 points, M_r = 45, upper bound 48' % len(b))


def sets_from_file():
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'sets.json'), encoding='utf-8') as h:
        sets = json.load(h)['sets']
    need(sorted((s['q'], s['r']) for s in sets) == sorted(TABLE), 'rows of sets.json')
    for s in sets:
        q, r, size = s['q'], s['r'], s['size']
        p, low, top = Plane(q), q * (r - 1) + 1, (q + 1) * (r - 1)
        b = p.set_of(s['complement'])
        a = p.full ^ b
        need(popcount(a) == size == TABLE[q, r] and low <= size <= top, 'size of a set in sets.json')
        need(p.closure(a, r) == a, 'a set in sets.json percolates')
        need((size == top) == p.is_arc(b, q + 2 - r), 'Theorem 1.3')
        print('q=%d r=%d: a set with %d points that does not percolate, bounds of Theorem 1.1: %d and %d' % (q, r, size, low, top))


def denniston():
    for q in (4, 8, 16):
        p = Plane(q)

        def value(d, x, y):                      # x^2 + xy + dy^2
            return p.add[p.add[p.mul[x][x]][p.mul[x][y]]][p.mul[d][p.mul[y][y]]]

        d = next(d for d in range(1, q) if all(value(d, x, y) for x in range(q) for y in range(q) if (x, y) != (0, 0)))
        n = 2
        while n < q:                             # the numbers below n form an additive subgroup with n elements
            b = p.set_of((1, x, y) for x in range(q) for y in range(q) if value(d, x, y) < n)
            r = q + 2 - n
            a = p.full ^ b
            need(p.is_arc(b, n) and popcount(b) == q * n - q + n, 'the set of Denniston is not a maximal arc')
            need(p.closure(a, r) == a and popcount(a) == (q + 1) * (r - 1), 'the complement of a maximal arc')
            outside = {k for k, l in enumerate(p.lines) if l & b == 0}
            need(all(len(outside.intersection(t)) in (0, q // n) for t in p.through), 'dual arc')
            print('q=%d r=%d: maximal arc of degree %d with %d points, M_r = %d, dual arc of degree %d with %d lines' % (
                q, r, n, popcount(b), popcount(a), q // n, len(outside)))
            n *= 2


if __name__ == '__main__':
    all_sets(2)
    all_sets(3)
    order_four()
    sets_without_tangents()
    sets_from_file()
    denniston()
    print('CONFIRMED')
