# A second route through the higher ranks

This note checks the remaining cases of [Theorem 1](paper.tex#L67-L92), the rounding algorithm and Corollary 2 for the fractional face cover problem. It also gives an elementary alternative to the growing-rank estimate and an explicit uniform remainder for the stability step. All references to the paper use the version at [8ccd21b2](https://github.com/Javilop/erdos-719-fractional-covers/tree/8ccd21b2d3650f25f6e45b554cd493fbd6b94236).

## 1. Parity, including the two end rows

Fix a feasible fractional cover $x$. One bit is sampled independently for each ground vertex. All faces share one independent uniform $Z$ on $[0,1]$. Define $d_i=\max(i+1,k-i)$ on $0\le i<k$ and $U_i=Z$ for even $i$, $1-Z$ otherwise. A face with $i$ ones receives threshold $U_i/d_i$. Purchase it exactly when $x_f>0$ and $x_f\ge U_i/d_i$.

For a row with $0<t<k$ ones, the unscaled counts of the two kinds of faces are $k-t$ and $t$. The two coefficients in its threshold sum obey

$$
 \frac{k-t}{d_t}\le1,\qquad
 \frac{t}{d_{t-1}}\le1.
$$

The row sum is at most $U_t+U_{t-1}=1$. For $t=0$ it is $kU_0/d_0=Z$. For $t=k$ it is $kU_{k-1}/d_{k-1}=U_{k-1}$. In neither case is a threshold outside the specified index range needed. These are simultaneous inequalities, including $Z=0,1$. If a row escapes, at least one of its entries is positive and each positive entry is strictly below threshold. Its fractional sum would be less than one. This also handles zero prices and zero weights.

For a single face, each possible count $i$ gives an exact purchase probability $\min(1,d_i x_f)$, including $x_f=0$. Thus the linear marginal constant for this law is exactly $b_k$ since every $0<x_f\le 1/k$ gives equality in the linear estimate. This sharpness is for the marginal law alone. Linear expectation with nonnegative costs and finite LP duality give the claimed bound in [§10](paper.tex#L336-L362).

For a direct evaluation, put $n=k-1$ and $I\sim\operatorname{Bin}(n,1/2)$. Symmetry about $n/2$ and telescoping give

$$
 \begin{aligned}
 b_k&=(k+1)/2+2^{-n}\sum_{i>n/2}(2i-n){n\choose i}\\
    &=(k+1)/2+2^{-n}n{n-1\choose\lfloor n/2\rfloor}.
 \end{aligned}
$$

Indeed the summand before scaling is $n({n-1\choose i-1}-{n-1\choose i})$. Either middle binomial coefficient works when $n$ is even. This yields $b_7=79/16$ and $b_8=179/32$. The variance bound gives $2b_k\le k+1+\sqrt{k-1}$. At $k=8$ we have $(k-5)^2-(k-1)=2>0$ and this difference increases thereafter. Hence $b_k<k-2$ throughout the parity range.

## 2. The two laws for ranks five through seven

In [§9](paper.tex#L256-L335) the first splitting column of a face of size $s$ is uniform over its $2^s-2$ nonconstant binary strings, by summing a geometric series. The probabilities for rank five rule A and rank seven rules A and B are respectively $6/14$, $30/62$, and $20/62$.

When the first row split has a singleton, only its omission can still be marked. Indeed all other omissions leave a singleton on that side, and the allowed counts exclude both singleton patterns. Each remaining split $t+(k-t)$ permits at most

$$
 (k-t)\,{\bf1}_{t\in J}+t\,{\bf1}_{t-1\in J}
$$

marks, with $J$ the allowed counts. Taking the maximum for $2\le t\le k-2$ gives $3,5,4$ in that order. In the rank-five tournament law the three products use disjoint pairs, hence are independent fair signs and agree with probability $1/4$. Three marked faces would share a pair $a,b$. The mark on $abxy$ requires $s_{ax}s_{bx}=-s_{ay}s_{by}$. The three remaining vertices cannot have three pairwise opposite signs. This gives cap two. For rank six the five omissions other than the least vertex give exactly the five faces on the last five vertices. The extra omission costs at most one mark, giving caps four and three with unchanged marginals.

For cap $t$ and marginal $p$, the unmarked threshold is uniform on $[0,1/k]$, the marked one on $[1/k,1/t]$. Therefore

$$
 F_{t,p}(x)=(1-p)\min(1,kx)+p\max(0,\min(1,kt(x-1/k)/(k-t))).
$$

For $x>0$ the ratio of any affine segment to $x$ is monotone or constant. Substitution of the weights from §9 into $(1-\lambda)F_{k-2,p_A}+\lambda F_{k-3,p_B}$ gives the following three endpoint ratios. Above the last knot the ratio decreases.

| Rank | At $1/k$ | At $1/(k-2)$ | At $1/(k-3)$ |
|---|---:|---:|---:|
| 5 | $65/22$ | $65/22$ | $2$ |
| 6 | $42/11$ | $42/11$ | $3$ |
| 7 | $689/155$ | $689/155$ | $4$ |

The common uniform variable gives row sum exactly one with the full cap and only decreases it with fewer marks.

## 3. Conditional expectations

[Section 11](paper.tex#L364-L420) needs a feasible rational cover as input to rounding. To obtain the optimum from prices, solve the explicitly listed rational LP first. There are at most $k|\mathcal F|$ face variables and one row constraint per row, besides nonnegativity. Capping the variables at one preserves feasibility and cannot increase cost. The empty family has the empty cover.

* For parity, condition on $u$ missing bits on a face and $i$ current ones. Its expected indicator is the binomial average of $\min(1,d_{i+j}x_f)$ with weights $2^{-u}{u\choose j}$. The two child costs average to the parent cost. Tournaments need at most six independent signs per face. For four-sets, at most three vertex labels are needed per face before the choice of a line.
* For binary columns the active block has size $b>1$. Conditional on a block split, all $2^b-2$ permitted strings are equiprobable. The two excluded strings keep all still-undecided faces in that block undecided, with exactly their current expected costs. Thus the split condition preserves the total expectation. A partially fixed string with $a$ unset bits has $2^a$ completions minus the number of compatible constant strings. Ignore branches of count zero. For each face enumerate its at most six unassigned relevant bits and count the remaining completions by this same formula. If the face stays constant use its original future cost. Decided faces never change. The number of blocks strictly increases, giving at most $n-1$ splits on $n>0$ ground vertices.
* Run both marking rules separately. The cheaper result costs at most their weighted average. In each branch choose a cheapest conditional child and then a cheapest open-interval midpoint after cutting at all threshold crossings. Constant thresholds are handled by the actual purchase rule. Isolated crossings have zero measure. There is at least one nonempty interval. These operations need polynomially many rational operations of polynomial bit length. In particular binomial counts use $O(k)$ bits and block completion counts use $O(n)$ bits. Each conditional score is evaluated afresh from the given weights.

The implementation is in [rounding.py](checks/rounding.py). No independence of different faces is used in this argument.

## 4. Uniformity and stability in Corollary 2

Here $r=k-1$, $N={n\choose r}$, and the packing and covering instances consist of **all** simplex copies in $H$. For fixed $r$, [Rödl, Schacht, Siggers and Tokushige, Theorem 1.1](https://www.math.uni-hamburg.de/home/schacht/2007/frac_packings.pdf#page=2) applies with uniformity $r$ and fixed pattern the complete $r$-graph on $r+1$ vertices. It gives $\nu^*-\nu=o(n^r)$ uniformly over the hosts. At fixed $r$ this is $o(N)$ and $c_{r+1}$ is constant. The conclusion concerns ordinary edge-disjoint packings with unit capacities.

For unbounded ranks, [Gao, Kuang, Pikhurko and Wang](https://arxiv.org/abs/2608.23967) give the constant in [§13](paper.tex#L439-L482). The finite density is at most the limiting one by restriction to a uniformly chosen subset. An elementary weaker estimate suffices for every asymptotic conclusion of that section. Colour the ground set independently and uniformly in $\mathbb Z/q\mathbb Z$ for $q=\lfloor\sqrt r\rfloor$. Select an $r$-edge if its colours omit some residue or sum to zero. A simplex missing a colour is covered by every edge. Otherwise omit a vertex whose colour is the sum of the simplex colours. Its opposite edge has sum zero. Thus

$$
 \tau(H)\le |H|\big(1/q+q(1-1/q)^r\big)=o(N)\qquad(r\to\infty).
$$

For $q=1$ the construction selects everything. The estimate uses the union bound and a uniform sum of independent colours. This replaces only the growing-rank step and makes no claim to the sharper finite constant.

Let $\Delta_n$ be the maximum of $(\tau-c_{r+1}\nu)_+/N$ over all $3\le r\le n$ and all hosts. Given $\epsilon>0$, the colour estimate bounds this by $\epsilon$ above one rank cutoff. Below that cutoff take the maximum of the finitely many size thresholds from the fixed-rank argument. Hence $\Delta_n\to0$. Removing a cover and packing simplices give

$$
 |H|-T_r(n)\le\tau,\qquad
 \phi(H)-T_r(n)\le -(r-c_{r+1})\nu+\Delta_nN.
$$

In fact $r-c_{r+1}\ge r/7$ throughout. For $r=3,4,5,6$ substitute the constants of Theorem 1. For $r\ge7$, $5r/7\ge 2+\sqrt r$ by the value at seven and monotonicity of the difference. Apply the variance bound. Thus any violating host has $r\nu<7\Delta_nN$ and $\tau\le8\Delta_nN$. Its edge count is between $T_r(n)$ and $T_r(n)+8\Delta_nN$. Deleting a minimum cover proves the final stability claim in a single uniform estimate.

## Reproducible checks

Run `python3 -B checks/verify.py` for the archived tests. The following independent Python 3.10+ calculation uses the two bit classes directly, compares the expectation with the telescoping expression, checks the singleton branches pessimistically and counts diamonds by their score sequences. The finite loops are regression checks. The arguments above cover all ranks and all admissible prices.

```python
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb

for k in range(7, 513):
    n = k-1
    d = [max(i+1, k-i) for i in range(k)]
    for t in range(k+1):
        for z in (0, 1):
            # Delete each vertex of the row explicitly by its bit class.
            total = Q()
            for omitted, count in ((0,k-t), (1,t)):
                if count:
                    i = t-omitted
                    total += Q(count*((z+i) % 2), d[i])
            assert total <= 1
    s, m = 1, 0
    for i in range(k):
        m += s*d[i]
        s = s*(n-i)//(i+1)
    b = Q(m, 2**n)
    assert b == Q(k+1, 2) + Q(n*comb(n-1,(n-1)//2), 2**n)
    assert b < k-2 and 7*(k-1-b) >= k-1

for k,active in [(5,{2}), (7,{2,4}), (7,{3})]:
    domain = range(1,2**k-1)
    cap = k-(3 if active == {3} else 2)
    for row in domain:
        r = row.bit_count()
        counts = [r-((row>>i)&1) for i in range(k)]
        assert sum(t in active or t in (0,k-1) for t in counts) <= cap

E = list(combinations(range(5), 2))
for signs in product((-1,1), repeat=len(E)):
    s = dict(zip(E, signs))
    marked = 0
    for a,b,c,d in combinations(range(5),4):
        out = sorted(sum(s[i,j] > 0 if i < j else s[j,i] < 0
                         for j in (a,b,c,d) if i != j) for i in (a,b,c,d))
        is_diamond = (out in ([0,2,2,2],[1,1,1,3]))
        assert is_diamond == (s[a,b]*s[c,d] == -s[a,c]*s[b,d] == s[a,d]*s[b,c])
        marked += is_diamond
    assert marked <= 2

for k,p,q,l,c in [(5,Q(3,7),Q(1,4),Q(6,55),Q(65,22)),
                  (6,Q(3,7),Q(1,4),Q(4,11),Q(42,11)),
                  (7,Q(15,31),Q(10,31),Q(129,175),Q(689,155))]:
    def cdf(t,prob,x):
        return ((1-prob)*min(1,k*x)
                + prob*max(0,min(1,Q(k*t,k-t)*(x-Q(1,k)))))
    ratios = [((1-l)*cdf(k-2,p,x)+l*cdf(k-3,q,x))/x
              for x in (Q(1,k),Q(1,k-2),Q(1,k-3))]
    assert ratios==[c,c,k-3] and 7*(k-1-c)>=k-1
print("PASS parity 7..512, mark caps, tournaments and mixtures")
```
