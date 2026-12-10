# When the triangular-board knight count becomes polynomial

Yusuke Saito · 10 December 2026 · AI-assisted with OpenAI Codex · Unrefereed research note

[OEIS A194492](https://oeis.org/A194492) · [Paper](paper/main.pdf) · [LaTeX source](paper/main.tex) · [Verification program](verify.py) · [Collection](https://github.com/retortpasta/integer-sequence-proofs)

**日本語要約**　$k\ge2$ 個のナイトの配置数は $n=3k-4$ から次数 $2k$ の多項式になる。直前の誤差は $(-2)^{k-1}$ 。

## Problem and result

[OEIS A194492](https://oeis.org/A194492) records an empirical degree, leading coefficient and starting point for the number $T(n,k)$ of placements of $k$ indistinguishable nonattacking knights on the lower triangle of an $n\times n$ board, including the main diagonal. Reflecting one coordinate gives the equivalent board

$$
B_n=\{(x,y)\in\mathbb Z_{\ge 0}^2:x+y\le n-1\}.
$$

**Theorem.** For each $k\ge2$ there is a polynomial $P_k$ of degree $2k$ with leading coefficient $1/(2^k k!)$ such that

$$
T(n,k)=P_k(n)\quad (n\ge 3k-4),\qquad
P_k(3k-5)-T(3k-5,k)=(-2)^{k-1}.
$$

Thus the proposed threshold is sharp. For $k=0,1$ the counts are $1$ and $n(n+1)/2$ for every $n\ge1$. For instance, at $k=4$ the polynomial starts at $n=8$. Substituting $7$ gives $8677$, eight below the true count $8685$.

## Proof

Label the pieces temporarily. Let $M$ consist of the eight knight moves and $(0,0)$, the latter excluding collisions. For each pair of labels $i<j$ and each $v\in M$, impose the bad event $p_j-p_i=v$. Expand inclusion–exclusion over the finite collection of events, giving a set of $e$ imposed equations weight $(-1)^e$. Inconsistent systems contribute zero.

In a consistent system, each connected component of the graph of imposed equations fixes a set of relative positions $p_i=(x_i,y_i)$ up to translation. Allow repeated positions and include isolated labels. Distinct components translate independently because unselected equations impose no restriction in an inclusion–exclusion summand.

For one component set

$$
d=\max_i(x_i+y_i)-\min_i x_i-\min_i y_i.
$$

After translating the two minima to zero, an admissible translation $(u,v)$ has nonnegative coordinates with $u+v\le n-1-d$. The number of translations is $H(n-d)$ if $n\ge d$ and zero otherwise, where $H(t)=t(t+1)/2$. As $H(-1)=0$, the polynomial still gives the correct answer at $n=d-1$.

**Bound on the span.** Root a spanning tree at a vertex maximizing $x_i+y_i$. Add vertices in any parent-first order. The maximum stays fixed. On adding a child with displacement $(s,t)$, the sum of the decreases of the two coordinate minima is at most

$$
\max(0,-s)+\max(0,-t)\le3.
$$

Consequently $d\le3(m-1)$ for a component of $m$ labels. Replace every translation count by its polynomial, multiply over components, sum with the inclusion–exclusion signs, and divide by $k!$. This defines $P_k$. All replacements are exact when $n\ge3(k-1)-1$. The empty event set gives $H(n)^k/k!$. Every other consistent term has at most $k-1$ components and degree at most $2k-2$. This proves the degree and leading coefficient.

**First failure.** At $n=3k-5$ a discrepancy requires a component with $d=3(k-1)$, thus a single component using all labels. Every addition to its rooted spanning tree must decrease the sum of minima by three. Its parent must realize both current minima and its step must be $(-1,-2)$ or $(-2,-1)$. Each child becomes the unique simultaneous minimum, so the tree is a path in its traversal order. Nonconsecutive vertices differ in coordinate sum by at least six and cannot support an extra event. Each such path therefore has exactly $k-1$ edges.

Conversely every ordering of the labels and every choice of those $k-1$ steps gives such a system. The endpoint of greatest coordinate sum uniquely determines its orientation, so there are $k!\,2^{k-1}$ distinct systems. For each, the true translation count is zero while $H(-2)=1$. Including signs and dividing by $k!$ proves the claimed difference. This difference also rules out an earlier polynomial tail, since a polynomial agreeing on an infinite tail is unique. $\square$

**Extension.** With moves $(\pm a,\pm b)$ and $(\pm b,\pm a)$ for integers $1\le a<b$, the same argument gives the sharp threshold $(a+b)(k-1)-1$ and the same first difference. Each maximal decrease is $a+b$ and there are again two negative steps attaining it.

## Reproducible check of the individual polynomials

Run `python3 -I -B verify.py` with Python 3.9 or newer. The script stores integer coefficients of $2^k k!P_k$ in descending order for $2\le k\le6$. It checks each polynomial at $2k+1$ distinct points on its tail, sufficient by the degree theorem, and checks the first failure separately. It also counts by direct placement on all boards through $n=6$.

Here is why the second counting algorithm in the script is exact. For a finite set $S$ of squares let $I_S(z)$ be its independence polynomial under knight attacks. For $j\ge1$ put

$$
b_j(S)=[z^j]\,zI'_S(z)/I_S(z),\qquad
w_j(S)=\sum_{U\subseteq S}(-1)^{|S|-|U|}b_j(U).
$$

By subset inversion, $b_j(B_n)$ is the sum of $w_j(S)$ over subsets of the board. Disconnected $S$ contribute zero because $I$ factors over components, making the logarithmic derivative additive. Sets larger than $j$ also contribute zero. Indeed, expand $\log I=\sum_{r\ge1}(-1)^{r+1}(I-1)^r/r$. Each degree-$j$ contribution uses at most $j$ vertices, and subset inversion cancels all terms that omit a vertex of $S$.

Growing connected sets one neighbor at a time therefore suffices. Removing a leaf of any spanning tree shows completeness of this generation. The script identifies translates by shifting both coordinate minima to zero and counts their board embeddings by the triangular formula above. The numbers of translation classes for sizes one through six are $1,4,28,234,2162,20972$. Finally $j[z^j]I=\sum_{i=1}^j b_i[z^{j-i}]I$ recovers the desired counts.

## Sources and scope

- R. H. Hardin, [A194492](https://oeis.org/A194492) and the 2011 columns [A194487](https://oeis.org/A194487), [A194488](https://oeis.org/A194488), [A194489](https://oeis.org/A194489), [A194490](https://oeis.org/A194490). The empirical polynomial assertions are treated as one problem.
- T. Bogart and K. Woods, [Counting with two-level polynomials](https://arxiv.org/abs/2507.05473), Section 8, 2026, develop the related finite-move method on square boards. The triangular translation count and the classification of the exceptional paths give the specific cutoff and signed error here.

Searches by sequence number, triangular-board wording, finite-move pieces and polynomial thresholds on 10 December 2026 found no prior proof of this exact triangular-board result. Search coverage is incomplete and no priority claim is made.
