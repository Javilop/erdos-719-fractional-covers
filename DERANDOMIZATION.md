# Derandomizing the weighted face cover

Javi Lopez · Erdős 719 · bhmeck · 28 December 2026

This expands [§3 of the parity note](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/PARITY-bhmeck.md#L59-L67) and [§11 of Javi Lopez, *Face covers from fractional packings*](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L364-L421). The input is an explicit family of $k$-sets, $k\ge4$, with a nonnegative rational price $w_f$ per distinct $(k-1)$-face. A cover hits every row $U\in\mathcal F$ with at least one of its faces. For **any feasible rational fractional cover** $x$ we construct a cover costing at most $c_k\sum_f w_f x_f$, with the [constants of Theorem 1](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L77-L91). These are $487/198,65/22,42/11,689/155$ for $k=4,5,6,7$ respectively and $\mathbb E\max(I+1,k-I)$ for $k\ge8$, with $I\sim\operatorname{Bin}(k-1,1/2)$. We use the paper's one-face probability bounds.

## 1. Starting value and actual purchases

Return the empty cover for an empty family. Otherwise let $n$ count the vertices used and $m$ the distinct faces. Both are at most $k|\mathcal F|$. If only prices are given, minimize $\sum_f w_fx_f$ with $x_f\ge0$ and $\sum_{f\subset U}x_f\ge1$ for every row $U$. Capping at one preserves feasibility and cannot increase cost. This bounded rational program is feasible and solvable exactly in polynomial time by [the LP theorem cited in §11](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L530-L532). Its value equals $\nu_w^*$ by [duality](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L102-L107). The [rounding routine](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L152-L184) starts with $x$ already supplied, checks feasibility and accepts nonoptimal inputs too.

Buy $f$ precisely when $x_f>0$ and $x_f\ge\theta_f$. Every final choice below has nonnegative thresholds with sum at most one on **each** row. An uncovered row would have every positive entry strictly below its threshold and every zero entry at most its threshold. At least one entry is positive by feasibility, giving $1\le\sum x_f<\sum\theta_f\le1$ on that row. This is the [coverage argument](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L123-L145), including equality at the threshold. It holds regardless of prices.

The score is the remaining expected cost, summed **once per distinct face**. Its initial value is at most $c_k\sum_f w_fx_f$ by the marginal bounds and $w_f\ge0$. At each discrete choice the score is a weighted average over possible children. Minimize over positive-probability children, breaking ties in a fixed order. Only one-face conditional probabilities are needed, even for overlapping faces.

## 2. Integrate first and choose the common parameter last

Every final threshold has the form $(1-z)a+zb$ with the **same** uniform $z\in[0,1]$ for all faces. For $x>0$ put $\ell=\min(a,b)$ and $h=\max(a,b)$. Its purchase probability is

$$
 H_x(a,b)=
 \begin{cases}
 \mathbf{1}_{x\ge a} & a=b,\\
 \min(1,\max(0,(x-\ell)/(h-\ell))) & a\ne b .
 \end{cases}
$$

Set $H_0=0$. This integrates both orientations and retains the entire mass of a constant threshold at equality. A face contributes $w_f H_{x_f}(a,b)$ once its endpoints are fixed. Earlier scores average this quantity over the still unknown endpoints.

[Final step](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L14-L31). Include 0 and 1 and every interior root $(x_f-a_f)/(b_f-a_f)$ for $a_f\ne b_f$. Sort and remove duplicates. The cost is constant on each nonempty open interval between successive points, including when some thresholds are constant. The integral is the interval-length weighted average of the midpoint costs. Endpoint events for nonconstant lines have measure zero. A cheapest midpoint therefore suffices, even if there are no interior roots. Use that single rational midpoint for every face. The coverage argument applies to the actual resulting set.

## 3. Four-sets and alternating thresholds

**Four-sets.** In [§§5–8](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L151-L254) each vertex has six equiprobable color-bit labels. Fix one vertex at a time. For each candidate label, average uniformly over the $6^u$ completions of the $u\le3$ unlabelled vertices of each face, with repeated labels allowed. For a resulting type $i$, average $H_{x_f}(X_i/24,Y_i/24)$ over the eight lines with their multiplicities divided by 33. Minimize the summed score, then repeat. When all labels are fixed, choose the line of least integrated cost and use part 2. [The implementation](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L44-L63) supplies all eight lines for a joint minimum over lines and midpoints, which can only improve this cost. The endpoint sums on every labelled row are at most 24 before division, so interpolation preserves coverage.

**$k\ge8$.** Write $d_i=\max(i+1,k-i)$. Given $i$ fixed ones and $u$ missing bits on a face, its [conditional purchase probability](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L66-L83) is

$$
 2^{-u}\sum_{j=0}^u\binom{u}{j}\min(1,d_{i+j}x_f).
$$

Given final count $i+j$, either orientation gives a uniform threshold on $[0,1/d_{i+j}]$. Fix the next vertex bit to minimize the summed score. The two child scores average to the parent. With all bits fixed use $U_i/d_i$, where $U_i=z$ for even $i$ and $1-z$ otherwise. On a row with $0<t<k$ ones the sum is $(k-t)U_t/d_t+tU_{t-1}/d_{t-1}\le U_t+U_{t-1}=1$. At $t=0,k$ the sums are $U_0,U_{k-1}$ respectively. This verifies the [row bound](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L336-L355) without an out-of-range index.

## 4. The two branches for $k=5,6,7$

Use [§9](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L256-L334) with a fixed global vertex order. The relevant set $S_f$ is all of $f$ except at $k=6$, where it consists of the last four vertices of $f$. A binary rule marks when the first nonconstant column on $S_f$ has a number of ones in $J$. The tournament rule is described below.

| $k$ | A | B | Mark probabilities $p_A,p_B$ | Probability of B |
|---|---|---|---|---|
| 5 | $J=\{2\}$ | tournament | $3/7,1/4$ | $6/55$ |
| 6 | $J=\{2\}$ | tournament | $3/7,1/4$ | $4/11$ |
| 7 | $J=\{2,4\}$ | $J=\{3\}$ | $15/31,10/31$ | $129/175$ |

Run A and B separately. With cap $t=k-2$ in A and $t=k-3$ in B, the unmarked and marked endpoints are $(0,1/k)$ and $(1/t,1/k)$. Thus at conditional mark probability $q$ the face score is

$$
 w_f\big[(1-q)H_{x_f}(0,1/k)+qH_{x_f}(1/t,1/k)\big].
$$

For $a\le t$ marks on a row the threshold sum is $z+a(1-z)/t\le1$. Rounding both branches through part 2 gives $C_A\le E_A$ and $C_B\le E_B$ for final costs $C$ and initial scores $E$. With B probability $\lambda$, $\min(C_A,C_B)\le(1-\lambda)E_A+\lambda E_B$. It is the mixture that has the required bound.

**Tournament.** Use one independent fair sign per relevant unordered pair, with $s_{ji}=-s_{ij}$. Mark $abcd$ if $s_{ab}s_{cd},-s_{ac}s_{bd},s_{ad}s_{bc}$ agree. These products use disjoint pairs, so every still unknown product remains independently fair. If none are known then $q=1/4$. If known products disagree then $q=0$. Otherwise with $r\ge1$ products known, $q=2^{-(3-r)}$. This is [the exact sign calculation](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/basics.py#L80-L92). [The code](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L86-L96) drops the additive unmarked cost, independent of the next sign. For each sign choose the cheaper of its two conditional scores. Irrelevant pairs can be filled arbitrarily. Three marks on five vertices would share a pair $ab$. A mark on $abxy$ requires $s_{ax}s_{bx}=-s_{ay}s_{by}$, impossible for all three pairs among the remaining three points. The mark is invariant under reordering since an adjacent swap permutes and negates the three products.

**Binary cap.** In the first split of a row of size $k=5$ or 7, a singleton side allows only its omission to be marked later. Every other omission retains a singleton, excluded by $J$. Otherwise with $j$ ones all faces split immediately, giving $(k-j)\mathbf{1}_{j\in J}+j\mathbf{1}_{j-1\in J}$ marks. For $2\le j\le k-2$ the maxima for $5A,7A,7B$ are $3,5,4$. For **either** rule at six, omitting any point except the least gives exactly the five tests on the last five vertices. Omitting the least repeats one test, adding at most one mark. The two faces inducing that test keep separate weights and prices.

## 5. Binary columns with partly assigned bits

[Algorithm](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L99-L149). Start with all vertices tied in one block. A face is pending exactly while its **relevant set** lies in one block. For $s=|S_f|$ its future mark probability is $p=\sum_{j\in J}\binom{s}{j}/(2^s-2)$ because the first splitting string is uniform among the nonconstant strings. A decided face keeps its mark status forever.

Take a block of size $b$ with a pending face and condition one fresh column on splitting the block. Here $b\ge s\ge4$. For each pending face in the block, a column constant on its relevant set leaves future probability $p$. Define $\psi(0)=\psi(s)=p$ and $\psi(j)=\mathbf{1}_{j\in J}$ otherwise.

Suppose part of this block column has been fixed. Let $u$ count unset block bits, $h$ the unset bits of $S_f$, and $i$ the ones already fixed on $S_f$. Let $c$ count compatible constant **block** strings. It is two for an empty prefix, one for a nonempty constant prefix, zero for a mixed prefix. The number of permitted completions and the face's conditional mark probability are

$$
 D=2^u-c,\qquad
 q_f=\frac{2^{u-h}\sum_{j=0}^h\binom{h}{j} \psi(i+j)-cp}{D}
 \quad(D>0).
$$

Indeed each assignment of the $h$ bits has $2^{u-h}$ completions outside the relevant set. Each excluded block string contributed exactly $p$. At the empty prefix the sum before subtraction is $2^bp$, giving $q_f=p$ and preserving the initial score. This also covers $s=b$. With $h=0$ the formula gives the known mark, or $p$ if the face remains tied.

For the next bit the two child completion sets partition the current set. Writing $N_f$ for the numerator above, we have $D=D_0+D_1$ and $N_f=N_{f,0}+N_{f,1}$. Discard a zero-count child. For example, the last bit cannot complete an all-zero column. At least one child remains, and their scores average to the parent with weights $D_{\rm child}/D$, which need not be equal. Minimize the summed score from part 4. Pending faces in other blocks and already decided faces contribute constants. The [code](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/checks/rounding.py#L114-L137) computes $c$ only **after** trying a bit, so its prefix is nonempty.

At completion $D>0$ forces a genuine split. A relevant set meeting both children is decided now. Otherwise send it to its unique child, where its future score is unchanged. For a common realization, extend this column by zero on every other block. This leaves probability $p$ on pending faces in other blocks and never changes an earlier decision. Thus the first-split cap applies to a single sequence of global columns. Each step increases the number of blocks by one, including children with no pending faces. After at most $n-1$ splits there are no pending faces, since no relevant set fits in a singleton. This also ensures a first split on every tested row, including the last five vertices at rank six. No infinite sequence is needed.

## 6. Bit complexity and scope

There are $O(n^2)$ candidate scores up to constant factors, including at most $n(n-1)$ bit decisions per binary rule or $\binom{n}{2}$ signs. Computing a score scans at most all faces, with $O(k)$ terms per face, using binomial coefficients computable by Pascal's recurrence. Each final line has at most $m+1$ intervals. Sorting the rational roots and scanning the faces at every midpoint takes $O(m^2+m\log m)$ rational operations per line.

The LP has polynomial encoding length. Optimal vertex coordinates have polynomial bit length as well, by the determinant bound for a nonsingular subsystem with entries $0,1,-1$. Binomial counts and completion counts have $O(k+n)$ bits. Each score is computed afresh from the input rationals, these counts and the fixed tables. Each summand has polynomial bit length, and the product of the denominators of polynomially many such terms still has polynomial **bit length**. Roots and midpoints use a constant number of rational operations on numbers of polynomial length. This proves polynomial time even for variable $k$.

The implementation uses $487/198$ at four. The [41-line refinement in Appendix A](https://github.com/Javilop/erdos-719-fractional-covers/blob/c6d126d148fe60b943c86ff8c608cade9361a10d/paper.tex#L551-L602) also admits deterministic rounding. Run the four-set procedure separately for each line, using its own alphabet, type map and denominator 120, then take the cheapest result. The minimum is at most the weighted average with the appendix probabilities. This order accommodates the different alphabets and yields $309069183739/126000000000$ using the appendix marginal certificate.

This note follows Javi Lopez's construction with assistance from OpenAI Codex.
