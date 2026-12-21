"""Direct examples with ordinary and nonuniform face prices."""
from itertools import combinations, product
from math import comb

from basics import (Q, FACTOR, SCALE, SEGMENTS, LABELS, cdf, kind, omit, require)


def boundary(u):
    return tuple(omit(u, i) for i in range(len(u)))


def complete(n, k):
    rows = tuple(combinations(range(n), k))
    x = {f: Q(1, k) for f in combinations(range(n), k-1)}
    y = {u: Q(1, n-k+1) for u in rows}
    return rows, x, y, dict.fromkeys(x, 1)


def check_pair(rows, x, y, price):
    require(set(y) == set(rows) and all(t >= 0 for t in y.values()), "packing domain")
    faces = {f for u in rows for f in boundary(u)}
    require(set(x) == faces and all(t >= 0 for t in x.values()), "cover domain")
    require(set(price) == faces and min(price.values()) >= 0, "prices")
    load = dict.fromkeys(x, 0)
    for u in rows:
        fs = boundary(u)
        require(sum(x[f] for f in fs) >= 1, "cover constraint")
        for f in fs:
            load[f] += y[u]
    require(all(v <= price[f] for f, v in load.items()), "packing constraint")
    require(sum(x[f]*price[f] for f in x) == sum(y.values()), "values differ")
    return sum(y.values())


def five(w, weighted=True):
    # The five rows each omit one point. View the faces as omitted pairs.
    rows, x, y, price = complete(5, 4)
    other = (1-w)/3
    for f in x:
        d = len({0, 1}.difference(f))
        x[f] = ((1-2*other)/2, other, w)[d]
    if weighted:
        y = {u: Q(i*(i-1), 6) for i, u in enumerate(rows)}
        for f in x:
            price[f] = sum(y[u] for u in rows if f in boundary(u)) + int(x[f] == 0)
    return rows, x, y, price


def costs():
    checks = 0
    for w in (Q(0), Q(1, 24), Q(1, 6), Q(1, 4), Q(1, 3), Q(5, 12), Q(1, 2), Q(1)):
        for weighted in (False, True):
            rows, x, y, price = five(w, weighted)
            opt = check_pair(rows, x, y, price)
            expectation = sum(price[f]*cdf(z*SCALE) for f, z in x.items() if z > 0)
            require(expectation <= FACTOR*opt, "five-set cost")
            checks += 1
    return checks


def covers():
    # Directly apply each segment at its midpoint to a complete five-point instance.
    rows, x, y, price = five(Q(0))
    check_pair(rows, x, y, price)
    index = {f: sum(1 << i for i, u in enumerate(rows) if f in boundary(u)) for f in x}
    require(all(i.bit_count() == 2 for i in index.values()), "pair incidence")
    require(any(a | b | c == 31 for a, b, c in combinations(index.values(), 3)),
            "integer three-cover")
    require(all(len(set(p) & set(q)) == 3 for p, q in combinations(rows, 2)),
            "integer packing")
    lookup = {t: kind(t) for t in product(LABELS, repeat=3)}
    n = 0
    for _, a, b in SEGMENTS:
        buy = [(f, [index[f] if x[f] > 0 and 2*SCALE*x[f] >= i+j else 0
                    for i, j in zip(a, b)]) for f in x]
        for labels in product(LABELS, repeat=5):
            n += 1
            hit = 0
            for (u, v, s), masks in buy:
                hit |= masks[lookup[labels[u], labels[v], labels[s]]]
            require(hit == 31, "five-set cover")
    return n


def examples():
    count = 0
    for k in range(4, 13):
        for n in range(k+1, k+4):
            value = check_pair(*complete(n, k))
            require(value == Q(comb(n, k-1), k), "balanced value")
            count += 1
    # Additional example with a separate heavy face in rank five.
    rows, x, y, price = complete(7, 5)
    f = (7, 8, 9, 10)
    book = tuple(f+(z,) for z in range(11, 19))
    xx = {s: int(s == f) for u in book for s in boundary(u)}
    yy = dict.fromkeys(book, Q(3, len(book)))
    pp = {s: 3 if s == f else 1 for s in xx}
    opt = check_pair(rows+book, x | xx, y | yy, price | pp)
    keep = tuple(u for u in rows+book if f not in boundary(u))
    require(keep == rows and pp[f] + 3*check_pair(keep, x, y, price) <= 3*opt,
            "heavy deletion")
    return count, len(book)
