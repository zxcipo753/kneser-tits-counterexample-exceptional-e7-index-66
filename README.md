# A Kneser–Tits counterexample of index $E_{7,1}^{66}$ in characteristic zero

Qian Peng (corresponding author, qianpeng@student.unimelb.edu.au) and Peiwei Wu  
December 28, 2026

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

Theorem C determines the nontrivial local quotients over $X_k$ and the image of global points in their product. They are copies of $\mathbb Z/2$ indexed by $D_f$, and the image is diagonal. If $D_f$ has $n>0$ points the closure of $G(F)$ has index $2^{n-1}$. If $D_f$ is empty weak approximation holds. On the projective line, Corollary 10.2 shows that $W(G,F)$ is nontrivial exactly when $D_f$ is nonempty. The closure formula does not require a computation of the kernel of localization.

## Reading the proof

- Sections 2–4 define the six signs and identify the double cover of the proper similitude group in the Levi. Lemma 4.2 determines the lifting choice. Example 4.3 exhibits a jump without lifting.
- Sections 5–7 interpolate lattice modifications. To deform a maximal isotropic graph, one varies both the graph and the prime defined by its multiplier.
- Theorem B compares the two signs for rational Levi points. Corollary 8.1 excludes elementary generation of the Clifford product by simultaneous approximation.
- Proposition 9.1 reduces the quotient to a six-dimensional spin group. Lemma 9.2 computes the image in fourth cohomology by residues. Corollary 9.3 gives a rank criterion for monomial embeddings and is followed by a counterexample for general embeddings.
- Theorem C in Section 10 computes the closure over curves. Lemma 10.1 interchanges two reductions by removing poles on a formal surface. The generic reductions in $d$ and $c$ leave a binary isometry whose determinant gives all the local classes.
- Section 11 compares five vanishing results, including the two outer rank-one indices of $E_6$ and its inner rank-two index with superscript 28.

## Versions and related results

The [first release](https://doi.org/10.5281/zenodo.25724583) computed the quotient over $K$ and $K_0$ and proved that the displayed class has order two over $K'$. The source revision 1.1.0 determines the whole quotient over $K'$ and adds the orientation calculation, the substitution criterion and the closure formula on curves. The PDF in the first release covers the original results only. Build this revision from the source below.

The [companion paper on type $E_8$](https://doi.org/10.5281/zenodo.25723419) proves two rank-one counterexamples and vanishing for $E_{7,1}^{66}$ in characteristic different from two when $\operatorname{cd}_2\le 3$. Its Theorem B includes the unitary case recalled in Section 11.

Theorem C of the [subsequent paper on characteristic two and minimal transcendence degrees](https://doi.org/10.5281/zenodo.25727676) gives a general comparison with the reduced Whitehead group of a division biquaternion algebra. Combined with [Hazrat and Wadsworth, Corollary 3.6(ii) and Theorem 5.7](https://doi.org/10.1007/s11856-011-0045-1), that comparison also gives the order over $K'$. The proof here proceeds independently through the two-place identity and residues.

## Reproduction

Run the following commands in the source directory to check the finite calculations and build the manuscript. Python 3.8 or later suffices with its standard library. Tectonic may download TeX resources on first use.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
OMP_NUM_THREADS=1 tectonic main.tex
~~~

| Calculation | Scope |
| --- | --- |
| Root datum | 126 roots, the grading at vertex 1 and the central involution |
| Valuation parities | Six value classes, their translation stabilizer, Clifford invariant parity, all 31 nonzero differences and 4,096 diagonal sign patterns |
| Lattice interpolation | Polynomial Gram identities over $\mathbb F_{1009}[t]$ in degrees 1 through 4 for 16 graph and 8 line matrices |
| Reductions and spinor norms | Eight square endpoint comparisons with equation (7.3), eight line reductions at infinity and 400 specialized spinor-norm comparisons |
| Negative controls | The 30 ordered pairs in Example 4.3 and the four-factor product that lifts at both places |

The finite field examples test polynomial identities. They do not reproduce the anisotropy of the Laurent series forms. The proofs of interpolation in arbitrary degree, specialization in a moving family, the two-place identity, the quotient calculation and weak approximation are in the manuscript.
