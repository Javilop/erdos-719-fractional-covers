# Face covers from fractional packings

Javi Lopez · December 2026

[Article](paper.pdf) · [LaTeX source](paper.tex) · [Checks](checks/README.md) · [Erdős Problem 719](https://www.erdosproblems.com/719)

Take a finite family of distinct *k*-sets. A face is a subset of size *k* − 1. We want to select as few faces as possible so that each member of the family contains a selected face. Write τ for this minimum. A fractional packing assigns nonnegative weights to the members of the family with total weight at most one at each face. Write ν⁎ for its maximum total weight.

**Theorem 1** allows arbitrary nonnegative costs on the faces. The cost of each face also serves as its packing capacity. We bound the minimum cost of a cover by a constant times the maximum fractional packing weight. For unit costs the inequalities read

| Size *k* | Upper bound on τ |
|---|---|
| 4 | (487/198) ν⁎ |
| 5 | (65/22) ν⁎ |
| 6 | (42/11) ν⁎ |
| 7 | (689/155) ν⁎ |
| ≥ 8 | *b*ₖ ν⁎, with *b*ₖ ≤ (*k* + 1 + √(*k* − 1))/2 |

For *I* binomial with *k* − 1 trials and success probability 1/2, *b*ₖ is the expectation of max(*I* + 1, *k* − *I*). It is strictly less than *k* − 2 for *k* ≥ 7.

For unit costs the supremum of τ/ν⁎ is *j*⁎(*k*, *k* − 1) in the notation of [Basit et al.](https://arxiv.org/abs/2110.10095). Their Theorem 1.10 gives *k* − 1. [Davis and contributors](https://itsdavis.com/solved-conjectures/docs/erdos-sauer-research/) obtain 20/7 at *k* = 4, *k* − 2 from *k* = 5 onwards and stability at every fixed rank ([source snapshot 129cc05](https://raw.githubusercontent.com/1337isnot1337/solved-conjectures/129cc053ea1fee2e2c9db2f75b855c92f4bc2283/docs/erdos-sauer-research.md), accessed December 2026). The new constants are strictly smaller for every *k* ≥ 4. We use their binary marks for one of the two rules at sizes five and seven. All our rounding bounds allow nonnegative face costs.

[Guruswami and Sandeep](https://arxiv.org/abs/2008.07344) give the bound *k*/2 + 2√(*k* ln *k*) for *j*⁎. Alternating thresholds bring the error term down to O(√*k*). The four-set bound of 8/3 in Theorem 1.6 of Basit et al. concerns a fractional cover and an integral packing. [Wang](https://arxiv.org/abs/2609.35836) gives 5/2 for that other ratio on four-sets.

**Appendix A** improves the coefficient for four-sets to 309069183739/126000000000, below 2.453. Its 41 segments and four type tables appear in the article. The exact [additional check](checks/segments.py) reads [integer data](checks/segments.json) and tests the four deletions with multiplicity, the distribution at every breakpoint and three corruptions. The deterministic implementation in Section 11 uses the shorter 487/198 rule.

## How the proof works

For four-sets, a random three-colouring and a bit at each vertex assign one of eight types to each face. We draw thresholds by linear interpolation between two vectors, with the same interpolation parameter for every face. The four thresholds on a row sum to at most one. For any fractional cover, the probability of buying a face of weight *x* is at most (487/198)*x*.

For sizes five through seven we mix two rules allowing at most *k* − 2 and *k* − 3 marked faces respectively. One uses the first nonconstant column of random bit sequences. At size five the second uses [diamonds of a tournament](https://arxiv.org/abs/1802.07621). Both rules lift from five to six by looking at the last four vertices of a face. At size seven the rules count different numbers of ones. The choice of mixing probability balances two breakpoints in the cost estimate.

In general, give each vertex a random bit. The parity of the number of ones on a face determines whether its threshold uses a single uniform random variable or its complement. The two possible counts on a row are consecutive, so these two contributions add to at most one after normalization.

Section 11 gives a deterministic polynomial-time construction for explicitly listed rows and rational costs. It fixes the labels by conditional expectation, including a way to resolve the binary sequences with at most one fewer split than the number of vertices on nonempty inputs.

## Scope for Erdős–Sauer

Let *H* be a simple *r*-uniform hypergraph on *n* vertices, with *r* ≥ 3. Use as rows the vertex sets of all simplices, the complete *r*-graphs on *r* + 1 vertices. Let ν denote the maximum number of edge-disjoint simplices, *T* the maximum size of a simplex-free hypergraph with these parameters, and *c* the factor in the table for *k* = *r* + 1.

The minimum number of pieces in a decomposition into single edges and simplices is φ = |*H*| − *r*ν. **The exact bound φ ≤ *T* follows whenever *r*ν ≥ *c*ν⁎.** This is a partial result on Erdős–Sauer.

Corollary 2 also gives φ ≤ *T* − (*r* − *c*)ν + *o*(*N*), uniformly over 3 ≤ *r* ≤ *n*, where *N* is the number of *r*-sets on *n* vertices. Along any sequence of violations with *n* tending to infinity, deleting *o*(*N*) edges must leave a simplex-free subgraph of size *T* − *o*(*N*). The proof uses the packing theorem of [Rödl, Schacht, Siggers and Tokushige](https://www.math.uni-hamburg.de/home/schacht/2007/frac_packings.pdf) and the covering bound of [Gao, Kuang, Pikhurko and Wang](https://arxiv.org/abs/2608.23967).

## Verification

The [article](paper.pdf) contains the general proofs. [rounding.py](checks/rounding.py) implements the deterministic algorithm given a feasible fractional cover and rational face costs. The checks include 32 instances of this algorithm. From the repository root, run

```sh
shasum -a 256 -c SHA256SUMS
python3 -B checks/verify.py
```

[Testing notes](checks/README.md) · [Expected output](checks/counts.txt) · [File hashes](SHA256SUMS)

## Credit and licensing

The [source notes](THIRD-PARTY-NOTICES.md) and article bibliography record the antecedents. Javi Lopez directed the research with extensive assistance from OpenAI Codex (GPT-6) in discovery, mathematics, programming, checks, drafting and revision.

[MIT license for code](LICENSE) · [CC BY 4.0 for text and data](LICENSE-DATA)
