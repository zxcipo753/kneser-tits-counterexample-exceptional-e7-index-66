# A Kneser–Tits counterexample of index $E_{7,1}^{66}$ in characteristic zero

Qian Peng (corresponding author, qianpeng@student.unimelb.edu.au) and Peiwei Wu  
December 29, 2026; expanded December 31, 2026

[Manuscript source](main.tex) · [Finite checks](verify.py) · [Citation](CITATION.cff)

## Result

Theorem A constructs a simply connected group $G$ of index $E_{7,1}^{66}$ with split Tits algebras over $K'=\mathbb C(a,b,c,d,t)$. The derived Levi is the spin group of

$$
q=\langle 1,-t\rangle\otimes\langle a,b,ab,c,d,cd\rangle.
$$

For $k=\mathbb C((a))((b))((c))((d))$, $K=k(t)$ and $v=0,\infty$, extension of scalars induces isomorphisms

$$
W(G,K')\ \xrightarrow{\ \sim\ }\ W(G,K)\ \xrightarrow{\ \sim\ }\ W(G,K_v)\ \simeq\ \mathbb Z/2.
$$

The normalized product $(abcd)^{-1}e_1e_2e_3e_4e_5e_6$ generates each group. In the product over the closed points of $\mathbb P^1_k$, the closure of $G(K)$ has index two. Membership is equivalent to equality of the classes at zero and infinity.

## Change of curve

Let $X$ be a smooth projective geometrically integral curve over $k_2=\mathbb C((a))((b))$. Put $F=k(X)$ and substitute a nonconstant function $f\in k_2(X)$ for $t$. Let $D_f$ consist of the closed points of $X$ at which both the degree over $k_2$ and the order of $f$ are odd.

Theorem C determines the nontrivial local quotients over $X_k$ and the image of global points in their product. They are copies of $\mathbb Z/2$ indexed by $D_f$, and the image is diagonal. If $D_f$ has $n>0$ points the closure of $G(F)$ has index $2^{n-1}$. If $D_f$ is empty weak approximation holds. On the projective line, Corollary 10.5 shows that $W(G,F)$ is nontrivial exactly when $D_f$ is nonempty. The closure formula does not require a computation of the kernel of localization.

## Reading the proof

- Sections 2–4 define the six paired signs and identify the double cover of the proper similitude group in the Levi. Lemma 4.2 and the Clifford calculation following it identify the lifting orientation. In Example 4.3 a product of four plane isometries reverses all six signs between zero and infinity. It admits spin lifts over $K_0$ and $K_\infty$. Four simple zeros of its spinor norm representative obstruct a lift over $K$.
- Sections 5–7 interpolate lattice modifications. At a pole, a vector of maximal pole order gives an isotropic line after rescaling and reduction. The line's contribution to the comparison of signs depends only on the prime. For a maximal isotropic graph, the prime varies with the multiplier of its defining map.
- Theorem B compares the two signs for rational Levi points. A second proof uses quadratic norms to remove the multiplier. Proposition 7.1 also determines which graphs lift and constructs paths for them. Corollary 8.1 excludes elementary generation of the Clifford product by simultaneous approximation.
- Proposition 9.1 reduces the quotient to a six-dimensional spin group. Lemma 9.2 computes the image in fourth cohomology by residues. Corollary 9.3 gives a rank criterion for monomial embeddings and is followed by a counterexample for general embeddings.
- Theorem C in Section 10 computes the closure over curves. Lemma 10.1 interchanges two reductions by removing poles on a formal surface. Lemmas 10.2 and 10.3 determine the local groups and give global spin representatives when $D_f$ is nonempty. Lemma 10.4 recovers all the local classes on $D_f$ from one binary determinant.
- Appendix A compares five vanishing results, including the two outer rank-one indices of $E_6$ and its inner rank-two index with superscript 28.

## Related results

The [first release](https://doi.org/10.5281/zenodo.25724583) (December 29, 2026) computed the quotient over $K$ and $K_0$ and proved that the displayed class has order two over $K'$. The expansion of December 30, 2026 computed the whole quotient over $K'$, determined the lifting orientation, and established the monomial criterion and the closure formula on curves. The manuscript of December 31, 2026 adds a second proof of the multiplier step in Theorem B via quadratic norms and an explicit example of an isotropic graph with nonsquare multiplier.

The [companion paper on type $E_8$](https://doi.org/10.5281/zenodo.25724517) proves two rank-one counterexamples and vanishing for $E_{7,1}^{66}$ in characteristic different from two when $\operatorname{cd}_2\le 3$. Its Theorem B includes the unitary case recalled in Appendix A.

Theorem C of the [subsequent paper on characteristic two and minimal transcendence degrees](https://doi.org/10.5281/zenodo.25727676) gives a general comparison with the reduced Whitehead group of a division biquaternion algebra. Combined with [Hazrat and Wadsworth, Corollary 3.6(ii) and Theorem 5.7](https://doi.org/10.1007/s11856-011-0045-1), that comparison also gives the order over $K'$. The proof here proceeds independently through the two-place identity and residues.

## Reproduction

Run the following commands in the source directory to check the finite calculations and build the manuscript. Python 3.8 or later suffices with its standard library. Tectonic may download TeX resources on first use.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
OMP_NUM_THREADS=1 tectonic main.tex
~~~

| Calculation | Scope |
| --- | --- |
| Root datum | 126 roots, the grading at vertex 1, the highest coroot paired with the simple roots, and the values $(1,-1,-1)$ of $\omega_2,\omega_3,\omega_7$ on $\zeta(-1)$ |
| Valuation parities | Six value classes, their translation stabilizer, Clifford invariant parity, all 31 nonzero differences and 4,096 diagonal sign patterns |
| Lattice interpolation | Polynomial Gram identities over $\mathbb F_{1009}[t]$ in degrees 1 through 4 for 16 graph and 8 line matrices |
| Reductions and spinor norms | Eight square endpoint comparisons with equation (7.3), eight line reductions at infinity and 400 specialized spinor-norm comparisons |
| Separate test for $p=t-11$ | One more line matrix and two graph matrices over $\mathbb F_{1009}[t]$. At $t=1$ the line and the graph ratio have the character of $p(1)/p(0)$, opposite to that of $p(1)$. The relative spinor norm of the line at infinity is nonsquare. |
| Reflection products | The 30 ordered pairs in Example 4.3 and the four factors whose product lifts at zero and infinity |

Section 3 proves the identification of the central involution with $j(-I_6)$ and the Clifford descent. The finite field examples test polynomial identities. They do not reproduce the anisotropy of the Laurent series forms. The proofs of interpolation in arbitrary degree, specialization in a moving family, the two-place identity, the quotient calculation and weak approximation are in the manuscript.

## Formalization in Lean 4

The companion archive `kneser-tits-e7-index66-lean4-v112.tar.gz` formalizes Lemma 6.1 together with conditional subclaims and auxiliary algebraic lemmas for nineteen other numbered results in the paper. Theorems A through C and the remaining full results remain proved in the manuscript.

Because the archive uses a flat directory layout containing its own `README.md` and `SCOPE.md`, unpack it into a dedicated subdirectory to avoid overwriting files in this repository:

~~~sh
mkdir -p lean4 && tar -xzf kneser-tits-e7-index66-lean4-v112.tar.gz -C lean4 && (cd lean4 && shasum -a 256 -c SHA256SUMS && python3 -W error -IB audit.py && python3 -W error -IBO audit.py)
~~~
