"""Deterministic rounding for the weighted face-cover problem.

Input rows and all faces are strictly increasing tuples of integer vertex labels.
Weights and prices are nonnegative integers or fractions.Fraction instances.
The caller supplies a feasible fractional cover, which need not be optimal.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb

from basics import (FACTOR, LABELS, SCALE, SEGMENTS, MIX, diamond, cdf_piece, kind, omit, require)


def choose_interval(segments, faces, x, price):
    best = None
    for theta in segments:
        breaks = {Q(0), Q(1)}
        for f, (a, b) in theta.items():
            if a != b:
                z = (x[f]-a)/(b-a)
                if 0 < z < 1:
                    breaks.add(z)
        grid = sorted(breaks)
        for l, h in zip(grid, grid[1:]):
            z = (l+h)/2
            take = frozenset(f for f in faces if x[f] > 0
                             and theta[f][0]*(1-z)+theta[f][1]*z <= x[f])
            cost = sum(price[f] for f in take)
            if best is None or cost < best[0]:
                best = (cost, take)
    return best[1]


def label(vertices, labels, score):
    fixed = {}
    for vertex in vertices:
        def after(value):
            fixed[vertex] = value
            return score(fixed)
        fixed[vertex] = min(labels, key=after)
    return fixed


def four(vertices, faces, x, price):
    prob = {(t, i): sum(w*cdf_piece(a[i], b[i], SCALE*t)
                        for w, a, b in SEGMENTS)/Q(33)
            for t in set(x.values()) for i in range(8)}

    def score(fixed):
        res = 0
        for f in faces:
            if x[f] == 0:
                continue
            known = tuple(fixed[i] for i in f if i in fixed)
            free = len(f)-len(known)
            res += price[f]*sum(prob[x[f], kind(known+s)] for s in
                                product(LABELS, repeat=free))/Q(6**free)
        return res

    assignment = label(vertices, LABELS, score)
    typ = {f: kind(tuple(assignment[i] for i in f)) for f in faces}
    return [{f: (Q(a[typ[f]], SCALE), Q(b[typ[f]], SCALE)) for f in faces}
            for w, a, b in SEGMENTS]


def alternating(k, vertices, faces, x, price):
    def score(fixed):
        res = 0
        for f in faces:
            fixed_bits = [fixed[i] for i in f if i in fixed]
            h = len(f)-len(fixed_bits)
            for j in range(h+1):
                t = sum(fixed_bits)+j
                res += price[f]*Q(comb(h, j), 2**h)*min(1, max(t+1, k-t)*x[f])
        return res

    assignment = label(vertices, (0, 1), score)
    theta = {}
    for f in faces:
        i = sum(assignment[v] for v in f)
        hi = Q(1, max(i+1, k-i))
        theta[f] = (hi, Q(0)) if i % 2 else (Q(0), hi)
    return [theta]


def tournaments(k, vertices, faces, x, price):
    endpoints = [(Q(0), Q(1, k)), (Q(1, k-3), Q(1, k))]
    cost = {f: tuple(price[f]*cdf_piece(a, b, x[f]) for a, b in endpoints)
            for f in faces if x[f] > 0}
    keys = sorted({pair for f in faces for pair in combinations(f[-4:], 2)})

    def score(fixed):
        return sum((c1-c0)*diamond(f[-4:], fixed) for f, (c0, c1) in cost.items())

    signs = label(keys, (-1, 1), score)
    return [{f: endpoints[int(diamond(f[-4:], signs))] for f in faces}]


def split(k, vertices, faces, x, price, rule):
    m = 6 if k == 7 else 4
    allowed = (3,) if rule else ((2, 4) if k == 7 else (2,))
    t = k-2-rule
    p = MIX[k][rule]
    endpoints = [(Q(0), Q(1, k)), (Q(1, t), Q(1, k))]
    prob = {(f, b): cdf_piece(*endpoints[b], x[f]) for f in faces for b in (0, 1)}
    pending = [(vertices, faces)]
    theta = {}
    while pending:
        block, undecided = pending.pop()
        if not undecided:
            continue
        fixed = {}

        def after(bit):
            fixed[v] = bit
            u = len(block)-len(fixed)
            excluded = int(len(set(fixed.values())) == 1)
            total = 2**u-excluded
            if not total:
                return None
            value = 0
            for f in undecided:
                known = [fixed[i] for i in f[-m:] if i in fixed]
                h = m-len(known)
                ways = 0
                for j in range(h+1):
                    t = j+sum(known)
                    chance = p if t in (0, m) else int(t in allowed)
                    ways += comb(h, j)*chance
                q = Q(ways*2**(u-h)-excluded*p, total)
                require(0 <= q <= 1, "conditional probability")
                value += price[f]*((1-q)*prob[f, 0]+q*prob[f, 1])
            return value

        for v in block:
            candidates = [(after(i), i) for i in (0, 1)]
            fixed[v] = min((z, i) for z, i in candidates if z is not None)[1]
        require(len(set(fixed.values())) == 2, "trivial split")
        children = [[], []]
        for f in undecided:
            ones = sum(fixed[i] for i in f[-m:])
            if ones in (0, m):
                children[int(ones == m)].append(f)
            else:
                theta[f] = endpoints[int(ones in allowed)]
        for i in (0, 1):
            if children[i]:
                pending.append(([v for v in block if fixed[v] == i], children[i]))
    return [theta]


def round_cover(rows, x, price):
    """Return a cover as a frozenset of faces, after checking cost and coverage."""
    rows = tuple(rows)
    if not rows:
        return frozenset()
    k = len(rows[0])
    require(k >= 4 and all(len(u) == k and tuple(sorted(set(u))) == u
                           for u in rows), "invalid rows")
    bounds = [tuple(omit(u, j) for j in range(k)) for u in rows]
    faces = sorted({f for row in bounds for f in row})
    vertices = sorted({v for u in rows for v in u})
    for obj in (x, price):
        require(all(f in obj and isinstance(obj[f], (int, Q)) and obj[f] >= 0
                    for f in faces), "invalid data")
    require(all(sum(x[f] for f in row) >= 1 for row in bounds), "infeasible")
    if k == 4:
        choices = four(vertices, faces, x, price)
        c = FACTOR
    elif k <= 7:
        choices = split(k, vertices, faces, x, price, 0)
        if k == 7:
            choices += split(k, vertices, faces, x, price, 1)
        else:
            choices += tournaments(k, vertices, faces, x, price)
        c = MIX[k][3]
    else:
        choices = alternating(k, vertices, faces, x, price)
        c = sum(Q(comb(k-1, i)*max(i+1, k-i), 2**(k-1)) for i in range(k))
    take = choose_interval(choices, faces, x, price)
    require(all(any(f in take for f in row) for row in bounds), "uncovered row")
    require(sum(price[f] for f in take) <= c*sum(price[f]*x[f] for f in faces),
            "cost exceeds guarantee")
    return take
