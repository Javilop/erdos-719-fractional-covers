# Checks for face covers from fractional packings

Run `python3 -B checks/verify.py` from the repository root with Python 3.10 or later. This requires only the standard library. The driver repeats the original tests under two hash seeds and compares both outputs with [counts.txt](counts.txt). It then runs [the separate Appendix A checker](segments.py) once. This reads all 41 rows from [segments.json](segments.json), verifies both endpoints on all four-point configurations, computes the exact bound at the grid points and rejects three altered certificates. All probabilities and costs use exact rational arithmetic.

## Four-sets

[basics.py](basics.py) records the eight segments in units of 1/24. A segment is chosen with probability equal to its multiplicity divided by 33. A single uniform interpolation parameter is shared by all faces. Letters in the certificate use the order d, m, p, q, u, v, e, o in the [article](../paper.pdf).

[transfer.py](transfer.py) enumerates all 216 labelings of a triple and recovers the eight type frequencies. It then generates every ordered labeling of four points, allowing repeated labels, and checks the sum of the four face thresholds at both endpoints of every segment. There are 1,296 labelings and 20,736 endpoint checks. Convexity extends the constraints to the whole segments.

For the cost bound, the program computes the distribution on either side of every grid point from 0 to 10, including any jumps at singletons. It compares all right values to the certificate and checks the linear bound and the maximum ratio. Between consecutive grid points every summand is affine. The program also checks the midpoint of each open piece. From the last grid point on, the distribution equals one.

## Larger sets

For each size 5 to 14 the program inspects every nonconstant binary string. A face still constant when the row first splits is allowed to be marked later. These are baseline checks of the binary rule with the more frequent eligible parity. The separate `mixed` check verifies the bounds and exact costs of both marking rules for each size from 5 to 7, including the lift from size 5 to 6. The tournament checks enumerate all 1,024 orientations on five vertices and compare the sign rule under all 729 partial orientations on four vertices with a direct calculation using outdegrees. For the separate alternating thresholds, the program checks both endpoints of the interpolation for every row weight at sizes 4 through 200. It evaluates the binomial expectation independently by summation and a central binomial coefficient. The paper gives the proof for all sizes.

## Using the deterministic construction

[rounding.py](rounding.py) implements the proof for all sizes at least four. Supply rows as sorted tuples of distinct integers, with every row of the same size. Supply the fractional cover and prices as dictionaries on faces. Entries must be nonnegative integers or exact fractions. The function checks feasibility, coverage and cost. It does not need an LP solver or an optimal input. For example, from the repository root run

```sh
cd checks
python3 -B - <<'PY'
from construct import complete
from rounding import round_cover
rows, x, _, price = complete(5, 4)
chosen = round_cover(rows, x, price)
print(sorted(chosen))
PY
```

At sizes five through seven the algorithm retains the cheapest cover from the two marking rules. On tournament marks it averages over the unknown signs of the three products using their disjoint sets of pairs. For binary marks, splitting a block is conditioned on a nonconstant column. For a nonempty prefix the number of constant completions is one if the prefix is constant and zero otherwise. The method subtracts the contribution of the excluded completion before dividing by the remaining number of completions. All final interval choices use rational midpoints.

## Examples and negative controls

[construct.py](construct.py) checks pairs of optimal fractional covers and packings by feasibility and equality of their objectives, including nonuniform and zero prices. An additional control tests a heavy face in a five-set family. On the five four-sets of five points it takes eight optimal covers under two price schemes. For one of these covers it also applies each segment at its midpoint to every vertex labeling and checks the result directly. With unit prices this example has integer packing number one, minimum integer cover size three and fractional optimum 5/2.

[controls.py](controls.py) deliberately changes segment weights, coordinates, the claimed bound, local rules and primal or dual certificates. A mutation counts as rejected only when it triggers the expected check. The finite computations do not check the external asymptotic theorems or replace the proofs in the article.
