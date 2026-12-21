"""Threshold certificate. Entries in the table are in units of 1/24."""
from fractions import Fraction as Q
from itertools import product
from math import comb

FACTOR = Q(487, 198)
SCALE = 24
LABELS = tuple(product(range(3), range(2)))
TYPES = "dmpquveo"
WEIGHTS = (1, 3, 6, 6, 6, 6, 4, 4)
# Multiplicity, first endpoint, second endpoint. See the table in the paper.
SEGMENTS = (
    ( 5, (0, 0, 8, 8, 4, 4, 6, 6), (3, 3, 7, 7, 5, 5, 6, 6)),
    (12, (0, 0, 8, 8, 4, 4, 6, 6), (6, 1, 9, 5, 3, 0, 8, 7)),
    ( 1, (6, 6, 6, 6, 6, 6, 6, 6), (6, 5, 7, 5, 5, 5, 7, 5)),
    ( 2, (6, 0, 10, 4, 2, 2, 9, 3), (6, 5, 9, 1, 3, 3, 10, 2)),
    ( 4, (6, 0, 9, 6, 2, 1, 8, 6), (6, 1, 10, 3, 1, 2, 10, 2)),
    ( 5, (6, 1, 9, 5, 3, 1, 8, 6), (6, 0, 10, 4, 2, 2, 9, 3)),
    ( 2, (3, 1, 8, 7, 1, 0, 8, 8), (6, 0, 9, 6, 3, 1, 7, 7)),
    ( 2, (6, 1, 9, 5, 3, 0, 8, 7), (6, 0, 10, 4, 2, 2, 9, 3)),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def omit(row, i):
    return row[:i] + row[i+1:]


def kind(triple):
    """Classify a triple of (colour, bit) labels, allowing repeated labels."""
    cols, bits = zip(*triple)
    n = len(set(cols))
    if n == 1:
        return 0 if len(set(bits)) == 1 else 1
    if n == 3:
        return 6 + (sum(bits) % 2)
    single = next(i for i in range(3) if cols.count(cols[i]) == 1)
    pair = omit(triple, single)
    plus = (cols[single] - pair[0][0]) % 3 == 1
    agree = pair[0][1] == pair[1][1]
    if plus:
        return 3 if agree else 2
    return 4 if agree else 5


def cdf_piece(a, b, t, left=False):
    """Distribution of a uniform interpolation in grid units. Keep atoms."""
    if a == b:
        return Q(a < t if left else a <= t)
    lo, hi = sorted((a, b))
    return max(0, min(1, Q(t-lo, hi-lo)))


def cdf(t, segments=SEGMENTS, left=False):
    return sum(w*n*cdf_piece(i, j, t, left)
               for w, a, b in segments
               for n, i, j in zip(WEIGHTS, a, b)) / Q(36*33)


def marked(bits):
    """At the first nonconstant coordinate choose the better parity, even on ties."""
    m = len(bits)
    w = sum(bits)
    require(0 < w < m, "constant coordinate")
    even, odd = (sum(comb(m, i) for i in range(2+p, m-1, 2)) for p in (0, 1))
    return 2 <= w <= m-2 and (w % 2 == (odd > even))

# k: probability of A-mark, probability of B-mark, mixing weight of B, factor
MIX = {
    5: (Q(3, 7), Q(1, 4), Q(6, 55), Q(65, 22)),
    6: (Q(3, 7), Q(1, 4), Q(4, 11), Q(42, 11)),
    7: (Q(15, 31), Q(10, 31), Q(129, 175), Q(689, 155)),
}


def diamond(f, signs):
    """Probability of a diamond given a partial orientation of four sorted points."""
    a, b, c, d = f
    products = [t*signs[u]*signs[v]
                for u, v, t in (((a, b), (c, d), 1),
                                ((a, c), (b, d), -1),
                                ((a, d), (b, c), 1))
                if u in signs and v in signs]
    if not products:
        return Q(1, 4)
    if len(set(products)) > 1:
        return Q(0)
    return Q(1, 2**(3-len(products)))
