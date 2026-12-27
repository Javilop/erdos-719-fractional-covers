# Ranks five to seven by hand

Here $k$ is the row size and a face omits one point. We derive the three binary caps and marginals in [§9](paper.tex#L256-L288), then the constants in [Theorem 1](paper.tex#L77-L91). The calculations require no enumeration program.

## The three binary rules

Give each vertex an independent sequence of fair bits. Mark a face if the number of ones in its first nonconstant column belongs to $J$. On a face of size $s=k-1$, each particular nonconstant string has probability
$$
 2^{-s}\sum_{j\ge0}(2/2^s)^j=\frac1{2^s-2}
$$
of being the deciding string. The first nonconstant column exists almost surely.

Now take the first column splitting a **row**, with $u$ ones. If one side is a singleton, only its omission can give a mark. All other faces still have a singleton side, excluded by every $J$ below. Otherwise every face is decided immediately. Omitting a zero leaves $u$ ones in $k-u$ ways. Omitting a one leaves $u-1$ ones in $u$ ways. Count the omissions that land in $J$.

| Rule | $J$ | $u=2$ | $u=3$ | $u=4$ | $u=5$ | Cap | One-face marginal |
|---|---|---:|---:|---:|---:|---:|---|
| $5A$ | $\{2\}$ | 3 | 3 | — | — | **3** | $\binom42/14=3/7$ |
| $7A$ | $\{2,4\}$ | 5 | 3 | 3 | 5 | **5** | $(\binom62+\binom64)/62=15/31$ |
| $7B$ | $\{3\}$ | 0 | 4 | 4 | 0 | **4** | $\binom63/62=10/31$ |

Dashes exclude splits outside $2\le u\le k-2$. For instance, with three ones on seven points, rule A counts the three ways to omit a one and B counts the four ways to omit a zero.

**[The other rules](paper.tex#L291-L311).** For $5B$ give pairs independent fair signs with $s_{ij}=-s_{ji}$. Mark $abxy$ when $s_{ab}s_{xy},-s_{ax}s_{by},s_{ay}s_{bx}$ agree. Adjacent swaps permute and negate all three products. The products use disjoint pairs, so agreement has probability $2/8=1/4$. Three marked faces of a five-set would share a pair $ab$. Equality of the last two products forces $s_{ax}s_{bx}=-s_{ay}s_{by}$ for every pair of the other three points, impossible. The cap is two.

At six use the corresponding five-rule on the last four points of each face in a fixed order. Five omissions give all four-subsets of the last five points. Omitting the first point duplicates one test. Thus the caps are four and three, with the same marginals as at five.

## Mixing the two rules

Choose B with probability $\lambda$, otherwise A, once for the family. For cap $t$ and marginal $p$ use one independent uniform $Z\in[0,1]$. The [two thresholds](paper.tex#L313-L334) are
$$
 \theta_0=Z/k,\qquad \theta_1=Z/k+(1-Z)/t
$$
for unmarked and marked faces. The row sum is at most $k\theta_0+t(\theta_1-\theta_0)=1$. Marginally the intervals of uniformity are $[0,1/k]$ and $[1/k,1/t]$.

Write $F$ for the mixed threshold distribution function. The ratio $F(x)/x$ is monotone or constant on each linear piece for $x>0$. At $1/k$ only unmarked faces contribute. At $1/(k-2)$ the only missing mass is the upper fraction
$$
 \frac{1/(k-3)-1/(k-2)}{1/(k-3)-1/k}=\frac{k}{3(k-2)}
$$
of B's marked faces. At $1/(k-3)$ the ratio is $k-3$ and thereafter decreases. Equating the first two ratios gives the last two columns.

| $k$ | At $1/k$ | At $1/(k-2)$ | $\lambda$ | Common ratio |
|---|---|---|---:|---:|
| 5 | $20/7+25\lambda/28$ | $3-5\lambda/12$ | $6/55$ | $65/22$ |
| 6 | $24/7+15\lambda/14$ | $4-\lambda/2$ | $4/11$ | $42/11$ |
| 7 | $112/31+35\lambda/31$ | $5-70\lambda/93$ | $129/175$ | $689/155$ |

Each common ratio $c_k$ exceeds $k-3$. Buy faces with positive fractional cover weight $x_f\ge\theta_f$. An uncovered row would have weight sum strictly below its threshold sum. Each face costs in expectation at most $w_f c_k x_f$. [LP duality and rounding](paper.tex#L123-L145) give $\tau_w\le c_k\nu_w^*$.

## Two separate checks

**[Derandomisation](paper.tex#L385-L421).** For an undecided relevant face of size $s$ in a tied block of size $b$, let $p$ be its binary marginal. Of the $2^b-2$ nonconstant block strings, $(2^s-2)p\,2^{b-s}$ decide it positively and $2\cdot2^{b-s}-2$ leave it tied. Giving the latter their future probability $p$ yields exactly $p$ after division. Thus requiring a split preserves expected cost. With bits partly fixed count compatible completions, excluding compatible constants, and take a child of positive count with no higher conditional cost. Enumerating at most six face bits suffices. Each split creates another block. Tournament signs use the same averaging with at most six signs per face. For each rule take a cheapest midpoint between successive threshold crossings, including 0 and 1 as endpoints. The cheaper result beats or equals the mixed expectation.

**[Fixed rank](paper.tex#L455-L460).** In [Rödl, Schacht, Siggers and Tokushige, pp. 1–2, Theorem 1.1](https://www.math.uni-hamburg.de/home/schacht/2007/frac_packings.pdf#page=2), use uniformity $r=k-1$, fixed pattern $K_{r+1}^{(r)}$, and every copy in the host. Their edge constraints are precisely our unit face capacities. For each $\eta>0$ the bound $\nu^*-\nu<\eta n^r$ holds beyond a size threshold independent of the host. At fixed $r$, $\binom nr\sim n^r/r!$, giving the required little-oh estimate. Growing ranks are treated [separately](PARITY-bhmeck.md).

The [paper](paper.tex#L273-L295) credits Davis and contributors for the binary A rules and the tournament literature for the diamond rule. OpenAI Codex assisted Javi Lopez with this note.
