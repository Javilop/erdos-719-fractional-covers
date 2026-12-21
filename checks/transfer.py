"""Exhaustive local checks of the certificate and exact checks at every knot."""
from collections import Counter
from itertools import product, combinations
from math import comb

from basics import (Q, SCALE, FACTOR, WEIGHTS, SEGMENTS, LABELS, TYPES,
                    cdf, kind, marked, omit, require, cdf_piece, diamond)

# In the order of the knots 0,1,...,10, after multiplication by 17820.
NUMERATORS = (0, 1813, 3641, 5379, 7157, 9055, 10950, 12750, 14610, 16410, 17820)


def structure(segments):
    require(all(w > 0 and isinstance(w, int) for w, a, b in segments)
            and sum(w for w, a, b in segments) == 33, "weights")
    require(all(len(t) == 8 and all(isinstance(z, int) and 0 <= z <= 10 for z in t)
                for w, a, b in segments for t in (a, b)), "coordinates")


def audit_labels(segments=SEGMENTS):
    structure(segments)
    counts = Counter(kind(t) for t in product(LABELS, repeat=3))
    require(tuple(counts[i] for i in range(8)) == tuple(w*6 for w in WEIGHTS), "types")
    rows = Counter()
    checks = 0
    for u in product(LABELS, repeat=4):
        profile = tuple(sorted(kind(omit(u, j)) for j in range(4)))
        rows[profile] += 1
        for w, a, b in segments:
            for v in (a, b):
                require(sum(v[i] for i in profile) <= SCALE, "row exceeds one")
                checks += 1
    require(len(rows) == 14 and sum(rows.values()) == 1296, "profiles")
    return checks, tuple("".join(TYPES[i] for i in p) for p in sorted(rows))


def audit_cost(segments=SEGMENTS, factor=FACTOR, table=NUMERATORS):
    structure(segments)
    ratios = []
    for w, a, b in segments:
        for i, j, weight in zip(a, b, WEIGHTS):
            require(i == j or (15*w*weight) % abs(j-i) == 0, "denominators")
    for i in range(11):
        value, left = cdf(i, segments), cdf(i, segments, left=True)
        require(0 <= left <= value <= 1, "distribution")
        require(value <= factor*Q(i, SCALE), "marginal bound")
        require(value == Q(table[i], 17820), "cost table")
        if i:
            ratios.append((value*SCALE/i, i))
            # The right value at i-1 and the left limit at i delimit this open piece.
            x = Q(2*i-1, 2)
            require(2*cdf(x, segments) == cdf(i-1, segments)+left, "affine piece")
    require(cdf(10, segments) == 1 and cdf(0, segments) == 0, "outer intervals")
    require(max(ratios) == (factor, 8), "maximum")
    return max(ratios)


def binary(k, decision=marked):
    m = k-1
    sequences = {t: decision(t) for t in product(range(2), repeat=m)
                 if 0 < sum(t) < m}
    count = 0
    worst = 0
    for u in product(range(2), repeat=k):
        if sum(u) in (0, k):
            continue
        count += 1
        # A constant face may be marked at a later coordinate.
        capacity = sum(sequences.get(omit(u, i), True) for i in range(k))
        require(capacity <= k-2, "binary row")
        worst = max(worst, capacity)
    p = Q(sum(sequences.values()), len(sequences))
    require(p >= Q(2, k), "binary lower bound")
    require(sum(sequences.values()) == max(sum(comb(m, i) for i in range(2+j, m-1, 2))
                                           for j in range(2)), "best parity")
    if k <= 6:
        require(p == {5: Q(3, 7), 6: Q(1, 3)}[k], "small ranks")
        t = k-2
        require(worst == t, "small caps")
        # Inspect the affine functions of the common parameter at both ends.
        for z in (0, 1):
            low = Q(z, k)
            high = (1-(k-t)*low)/t
            require(0 <= low <= high, "threshold order")
            for h in range(worst+1):
                require(h*high+(k-h)*low <= 1, "threshold sum")
        # At x=1/k the probability of purchase is 1-p.
        require(1-p <= Q(t, k), "probability kink")
    else:
        require(p >= Q(1, 2)-Q(m, 2**m-2) >= Q(2, k), "parity bound")
    return count, worst, p


def parity(k, width=max):
    # The two possible omissions give affine functions of the same parameter.
    m = k-1

    def threshold(i, u):
        return Q(u if i % 2 == 0 else 1-u, width(i+1, k-i))

    for t in range(k+1):
        for u in (0, 1):
            total = 0
            if t < k:
                total += (k-t)*threshold(t, u)
            if t > 0:
                total += t*threshold(t-1, u)
            require(total <= 1, "parity endpoints")
    value = sum(Q(comb(m, i)*width(i+1, k-i), 2**m) for i in range(k))
    centered = value - Q(k+1, 2)
    require(0 <= centered and centered**2 <= Q(m, 4), "second moment")
    require(centered == Q(m*comb(m-1, (m-1)//2), 2**m), "central coefficient")
    if k >= 7:
        require(value < k-2, "large ranks")
    return value


def tournaments(sign_test=diamond):
    points = tuple(range(5))
    pairs = list(combinations(points, 2))
    hits = Counter()
    for bits in product((-1, 1), repeat=10):
        signs = dict(zip(pairs, bits))
        rows = [omit(points, i) for i in points]
        h = sum(sign_test(face, signs) for face in rows)
        require(h in (0, 2), "tournament cap")
        hits[h] += 1
    require(hits == {0: 384, 2: 640}, "tournament distribution")
    u = points[:4]
    pairs = list(combinations(u, 2))
    cases = 0
    for status in product((-1, 0, 1), repeat=6):
        fixed = {e: s for e, s in zip(pairs, status) if s}
        free = [e for e in pairs if e not in fixed]
        hits = 0
        for bits in product((-1, 1), repeat=len(free)):
            signs = dict(fixed)
            signs.update(zip(free, bits))
            # Independent check: a source or a sink with a cyclic complement.
            deg = [sum(1 for (i, j), s in signs.items()
                       if (i if s == 1 else j) == v) for v in u]
            hits += sorted(deg) in ([1, 1, 1, 3], [0, 2, 2, 2])
        require(sign_test(u, fixed) == Q(hits, 2**len(free)), "conditional sign")
        cases += 1
    return cases


def mixed(k, params):
    a, b, weight, c = params
    require(0 < weight < 1 and 0 < b < a < 1, "mixing data")
    for rule, p in enumerate((a, b)):
        cap = k-2-rule
        if rule == 1 and k in (5, 6):
            require(p == Q(1, 4) and 2+k-5 == cap, "tournament lift")
        else:
            m = 6 if k == 7 else 4
            allowed = (3,) if rule else ((2, 4) if k == 7 else (2,))
            types = {f: int(sum(f) in allowed)
                     for f in product((0, 1), repeat=m) if 0 < sum(f) < m}
            require(Q(sum(types.values()), len(types)) == p, "binary mix")
            for row in product((0, 1), repeat=m+1):
                if 0 < sum(row) <= m:
                    # An omission outside the last m+1 points is charged in full.
                    n = k-m-1+sum(types.get(omit(row, i), 1) for i in range(m+1))
                    require(n <= cap, "mix cap")
        for z in (0, 1):
            lo = Q(z, k)
            hi = (1-(k-cap)*lo)/cap
            require(0 <= lo <= hi and (k-cap)*lo+cap*hi == 1, "mix row")

    def cdf_at(t, p, cap):
        return ((1-p)*cdf_piece(Q(0), Q(1, k), t)
                + p*cdf_piece(Q(1, k), Q(1, cap), t))

    ratios = []
    for t in (Q(1, k), Q(1, k-2), Q(1, k-3)):
        ratios.append(((1-weight)*cdf_at(t, a, k-2) + weight*cdf_at(t, b, k-3))/t)
    require(ratios == [c, c, k-3] and k-3 < c < k-2, "mix cost")
    return c
