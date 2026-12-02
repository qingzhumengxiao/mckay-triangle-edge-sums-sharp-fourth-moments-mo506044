# Sharp fourth moments of triangle sums for every complete graph

For a real weighting \(w\) of the edges of \(K_v\), write \(y_T=\sum_{e\subseteq T}w_e\) for each three-vertex set \(T\). Let \(Y=\sum_T y_T^2\), \(Z=\sum_T y_T^4\), and \(c(3,v)=\max_{Y>0} Z/Y^2\). We prove the two-class extremizer assertion of Brendan McKay's question for every triangle problem, determine all its sharp constants, and transfer the result to subsets of size \(v-3\).

**Theorem.** For every \(v\ge3\), there is a maximizer whose edge weights are constant within a distinguished set, between the two sets, and within its complement. With the weight inside the distinguished set normalized to one, a maximizing example and the sharp value are as follows. The displayed decimals are rounded. For \(7\le v\le12\) the *exact* sharp value is the largest real root of the corresponding integer polynomial in [the polynomial table](triangle-constant-polynomials.json). In every one of those six cases the distinguished set has three vertices.

| \(v\) | \(c(3,v)\) | Crossing weight | Outside weight |
|---|---:|---:|---:|
| 3, 4, 5 | \(1\) | \(-1/2\) | \(1\) |
| 6 | \(71/124\) | \(-r/[2(r+1)]\) | \((r-1)/(r+1)\), \(r=2\sqrt{11}/3\) |
| 7 | 0.3654777203 | −0.2476907650 | 0.1682061567 |
| 8 | 0.2572409452 | −0.1919674251 | 0.0959837125 |
| 9 | 0.1928265518 | −0.1545301279 | 0.0614760998 |
| 10 | 0.1512206088 | −0.1276642586 | 0.0422674539 |
| 11 | 0.1226802796 | −0.1075716843 | 0.0305305642 |
| 12 | 0.1021711743 | −0.0920850052 | 0.0228817421 |
| All \(v\ge13\) | \(1/(v-2)\) | 0 | 0 |

The distinguished set has size 3 for \(v\le12\) and size 2 for \(v\ge13\). At \(v=6\) and \(v\ge13\) all maximizers are known up to scaling and vertex permutations. For \(7\le v\le12\) the assertion here is the sharp value and a maximizing weighting in each case.

## Proof for seven through twelve vertices

Fix \(v\) in this range. For a three-set \(A\), let \(w(A)\) have weights \(1,\alpha,\beta\) inside \(A\), across, and outside, respectively. On triples with respectively \(0,1,2,3\) vertices in \(A\), its scores are \(3\beta,\ 2\alpha+\beta,\ 1+2\alpha,\ 3\). Their multiplicities are \(\binom3j\binom{v-3}{3-j}\). Let \(s>0\) be the inverse of the ratio attained by these weights.

For each \(v\) we specify \(\alpha,\beta,s\) as explicit rational polynomials in a real number \(t\). The certificate contains a monic polynomial \(p(t)\) and a rational isolating interval. Opposite endpoint signs and a derivative of constant strict sign prove that this interval contains exactly one root. All identities below are checked by polynomial arithmetic modulo \(p\), so they hold at the specified real root. Irreducibility of \(p\) is unnecessary. Direct substitution verifies \(sZ(w(A))=Y(w(A))^2\), with \(Z(w(A))>0\). The checker also verifies that \(1/s\) is a root of the stated integer polynomial. At a rational lower bound for \(1/s\), every derivative of positive order of that polynomial is positive. Its Taylor expansion there proves that \(1/s\) is the largest real root.

It remains to bound every edge weighting, with no symmetry assumption. Write \(z(w)_{\{e,f\}}=w_e w_f\), including pairs where \(e=f\). We construct an invariant real symmetric matrix \(Q\), satisfying
\[
 Y(w)^2-sZ(w)=z(w)^\mathsf{T}Qz(w),\qquad Qz(w(A))=0\quad\text{for every }|A|=3.
\]
A pair of edges has three types: one edge repeated, two adjacent edges, or two disjoint edges. Encode them by the endpoints of the edge, by (center, leaf, leaf), or by the endpoints consecutive for each edge, respectively. The orbit key for an entry of \(Q\) is the lexicographically least overlap pattern of its two encodings, allowing interchange of the encodings and every reordering preserving each edge pair. The [threshold proof](triple-threshold-en.md) gives the full key specification; for an edge repeated, either endpoint order is allowed. There are 39 keys at \(v=7\) and 40 at \(v=8,\ldots,12\). Each certificate assigns them polynomials in \(t\).

For the first identity, expand both sides in the edge variables. Four edge occurrences use at most eight vertices, so all coefficients are tested on \(\min(v,8)\) vertex labels. For the second, fix \(A=\{0,1,2\}\). The entry at each row of \(Qz(w(A))\) is a linear combination of the certificate entries times one of \(1,\alpha,\beta,\alpha^2,\alpha\beta,\beta^2\). The subgroup preserving \(A\) has 14 row orbits. The checker verifies the required zero in each orbit. Full permutation invariance gives the identity for every \(A\).

Set
\[
     L=Q+\sum_{|A|=3} z(w(A))z(w(A))^\mathsf{T}.
\]
We certify \(L\succ0\). Indeed, fix four vertices pointwise and permute the others. The orbit indicators \(\mathbf1_I\) for this subgroup give 81 basis elements at \(v=7\) and 82 otherwise. For representatives \(p\in I\), the compressed matrix is
\[
 B_{IJ}=|I|\sum_{q\in J}Q_{pq}
 +\sum_{|A|=3}\left(\sum_{p\in I}z(w(A))_p\right)
                 \left(\sum_{q\in J}z(w(A))_q\right).
\]
The program bounds every entry by rational interval arithmetic, starting from root bisection. It rounds the interval for \(2^{72}B_{IJ}\) outwards to integer endpoints and takes an integer midpoint \(M_{IJ}\). Let \(\delta_i\) be the sum of the resulting error bounds in row \(i\). The symmetric error matrix \(2^{72}B-M+\operatorname{diag}(\delta_i)\) has nonnegative diagonal and is diagonally dominant, hence positive semidefinite. Bareiss integer elimination verifies that every leading minor of \(M-\operatorname{diag}(\delta_i)\) is strictly positive. Thus \(B\succ0\).

An invariant symmetric matrix that is positive definite on this fixed subspace is positive definite on all coordinates. In fact, if its nonpositive eigenspace were nontrivial then the orthogonal projection of some coordinate vector on it would be nonzero. Permute that coordinate's at most four vertices among the four fixed vertices. Projection commutes with the group, giving a nonzero fixed vector with nonpositive quadratic form, a contradiction. This proves \(L\succ0\).

Now \(Q\) is zero on the span of all \(z(w(A))\). On the orthogonal complement of that span \(Q\) agrees with \(L\). Consequently \(Q\succeq0\), which proves \(Y(w)^2\ge sZ(w)\) for every real weighting. The prescribed \(w(A)\) attains equality.

## Boundary cases, the single-edge branch, and duality

For \(v=3,4,5\), \(\sum_T y_T^4\le(\sum_T y_T^2)^2\). With \(|A|=3,\alpha=-1/2,\beta=1\), only \(T=A\) has nonzero score: an available triple different from \(A\) has one or two vertices in \(A\). For \(v=6\), [the six-point proof](proof-en.md) gives the sharp value and all maximizers. For \(v\ge13\), the [integer certificate and propagation proof](triple-threshold-en.md) shows precisely one edge is nonzero at equality.

Taking set complements identifies the score spaces for subset sizes \(k\) and \(v-k\). This duality, including normalized two-class existence, was previously recorded by bobjones523 in public note 914258; balacccpbule-ux reported a Lean verification of the score transfer in note 951456. Explicitly, for a score on \(k\)-sets from edges \(w\), set \(\ell=v-k\), \(d_i=\sum_{j\ne i}w_{ij}\), \(t=\sum_e w_e\), and use the weights
\[
 u_{ij}=w_{ij}-\frac{d_i+d_j}{\ell-1}+\frac{t}{\binom{\ell}{2}}.
\]
Their score on any \(\ell\)-set equals the original score on its complement. The formula preserves two-class weights. At \(7\le v\le12\) the verifier checks that at least one of the two internal transformed weights is nonzero, allowing the normalization to one. At \(v\ge13\) the transformed weights outside the two distinguished vertices equal \(1/\binom{v-3}2>0\). The \(v=6\) case is self-dual, and \(v=5\) reduces to single-edge weights on pairs. This proves the two-class assertion and the same exact constants for \(k=v-3\ge2\).

## Reproduction and relationship to the general question

Run standard Python 3 with assertions enabled in the directory containing [the checker](verify_small_triples.py), [the polynomial table](triangle-constant-polynomials.json), and the six certificates for [7](triple-small-7-certificate.json), [8](triple-small-8-certificate.json), [9](triple-small-9-certificate.json), [10](triple-small-10-certificate.json), [11](triple-small-11-certificate.json), and [12](triple-small-12-certificate.json) vertices.

~~~sh
python verify_small_triples.py
python verify_triple_threshold.py
~~~

The [small-case verification log](small-triples-check.log) records the number of coefficient tests and leading minors for every \(v\). The finite checks use integer arithmetic and rational interval bounds. The six-vertex result has a separate Lean verification. On the public research board survexman reported the small-case patterns numerically; Jianxiang21 obtained the large-\(v\) range \(v\ge1000\) for triangles; holoiii previously proved the six-point constant. The original question for unrestricted \(k,v\) remains open. [McKay's question](https://mathoverflow.net/questions/506044) · [Public research notes](https://lefttosolve.com/api/desk/board?problem=mo-506044)

