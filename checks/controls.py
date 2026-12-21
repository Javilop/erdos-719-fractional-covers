"""Positive and negative controls for the finite computations."""
from fractions import Fraction as Q

from basics import SEGMENTS, FACTOR, require, MIX
from transfer import audit_labels, audit_cost, binary, parity, NUMERATORS, mixed, tournaments
from construct import covers, costs, examples, check_pair, five, complete
from rounding import round_cover


def reject(reason, call, *args):
    try:
        call(*args)
    except ValueError as exc:
        require(str(exc) == reason, "unexpected rejection")
        return 1
    raise RuntimeError("mutation accepted: " + reason)


def negative():
    w, a, b = SEGMENTS[0]
    tail = SEGMENTS[1:]
    n = reject("weights", audit_cost, ((w+1, a, b),)+tail)
    n += reject("coordinates", audit_labels, ((w, a[:-1], b),)+tail)
    n += reject("row exceeds one", audit_labels, ((w, (7,)+a[1:], b),)+tail)
    n += reject("marginal bound", audit_cost, SEGMENTS, FACTOR-Q(1, 10**9))
    n += reject("cost table", audit_cost, SEGMENTS, FACTOR, (1,)+NUMERATORS[1:])
    n += reject("marginal bound", audit_cost, ((w, a, a),)+tail)
    n += reject("binary row", binary, 5, lambda bits: True)
    n += reject("binary lower bound", binary, 6, lambda bits: False)
    n += reject("parity endpoints", parity, 7, min)
    f, x, y, p = five(Q(1, 4), False)
    u, t = next(iter(y)), next(iter(x))
    n += reject("cover constraint", check_pair, f, x | {t: 0}, y, p)
    n += reject("packing constraint", check_pair, f, x, y | {u: 1}, p)
    n += reject("values differ", check_pair, f, x, y | {u: 0}, p)
    n += reject("packing domain", check_pair, f, x, y | {u: -1}, p)
    n += reject("prices", check_pair, f, x, y, p | {t: -1})
    n += reject("packing constraint", check_pair, f, x, y, p | {t: 0})
    n += reject("infeasible", round_cover, f, x | {t: 0}, p)
    n += reject("invalid data", round_cover, f, x, p | {t: -1})
    n += reject("invalid rows", round_cover, [(1, 1, 2, 3)], {}, {})
    a5, b5, w5, cost = MIX[5]
    n += reject("tournament cap", tournaments, lambda f, s: 1)
    n += reject("binary mix", mixed, 5, (a5 + Q(1, 100), b5, w5, cost))
    n += reject("mix cost", mixed, 5, (a5, b5, w5, cost-Q(1, 10**9)))
    n += reject("mix cost", mixed, 5, (a5, b5, w5+Q(1, 1000), cost))
    return n


def round_examples():
    require(not round_cover((), {}, {}), "empty cover")
    n = 0
    for k in range(4, 11):
        for size in (k+1, k+2):
            rows, x, _, price = complete(size, k)
            round_cover(rows, x, price)
            # Unequal costs, a weight at a breakpoint, zeros and slack rows.
            prices = {f: Q((13*i+1) % 17, 7) for i, f in enumerate(x)}
            weights = {f: Q(0) if i == 0 else Q(1+(i % 3 == 2), k-1)
                       for i, f in enumerate(x)}
            round_cover(rows, weights, prices)
            n += 2
    for w in (Q(0), Q(1, 24), Q(1, 3), Q(1)):
        rows, x, _, price = five(w)
        round_cover(rows, x, price)
        n += 1
    return n


def main():
    checks, profiles = audit_labels()
    print("Ordered four-point labelings: 1296. Endpoint checks:", checks)
    print("Type profiles:", *profiles)
    cost, knot = audit_cost()
    print("Right distribution numerators over 17820:", *NUMERATORS)
    print("Maximum marginal ratio:", cost, "at knot", knot)
    print("Sufficient integer/fractional packing ratio:", cost/3)
    counts = [binary(k) for k in range(5, 15)]
    print("Binary rows k=5..14:", sum(v[0] for v in counts))
    require(counts[2][1] == 5, "seven-set boundary")
    print("Binary mark probabilities:", *(v[2] for v in counts))
    print("Five-point tournaments: 1024. Partial orientations:", tournaments())
    print("Mixed constants k=5..7:", *(mixed(k, MIX[k]) for k in (5, 6, 7)))
    b = [parity(k) for k in range(4, 201)]
    print("Parity interpolation k=4..200. Bounds k=7..12:", *b[3:9])
    count, book = examples()
    print("Complete families:", count, "rows in extra book:", book)
    print("Five-point price tests:", costs(), "midpoint covers:", covers())
    print("Derandomized instances:", round_examples())
    print("Mutations rejected:", negative())


if __name__ == "__main__":
    main()
