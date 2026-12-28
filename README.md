# A Kneser–Tits counterexample of index $E_{7,1}^{66}$ in characteristic zero

Qian Peng (corresponding author, qianpeng@student.unimelb.edu.au) and Peiwei Wu  
December 29, 2026

[Read the manuscript](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Result

Let $k=\mathbb C((a))((b))((c))((d))$. Theorem A constructs a simply connected group $G$ of relative rank one with split Tits algebras and derived Levi $\operatorname{Spin}(q)$, where

$$
q=\langle 1,-t\rangle\otimes\langle a,b,ab,c,d,cd\rangle.
$$

Extension of scalars induces an isomorphism

$$
W(G,k(t))\ \xrightarrow{\ \sim\ }\ W(G,k((t)))\ \simeq\ \mathbb Z/2.
$$

The normalized Clifford product $(abcd)^{-1}e_1e_2e_3e_4e_5e_6$ generates both groups. Its class already has order two over $\mathbb C(a,b,c,d,t)$. The order of the entire Whitehead group over that smaller field is left open.

## Reading the proof

- Sections 2–4 construct six residue signs and identify the double cover of the proper similitude group that occurs in the Levi. Example 4.2 shows why the lifting condition is necessary.
- Sections 5–7 construct matrices for modifications at a single prime. In the maximal isotropic case, exactly one of two graph choices lifts. The deformation varies the prime together with the graph.
- Theorem B in Section 8 compares the signs at zero and infinity. Corollary 8.1 rules out elementary generation of the displayed element by simultaneous approximation.
- Section 9 proves the upper bound by reducing rational equivalence classes to constant blocks. Section 10 gives the vanishing results for $E_{8,2}^{66}$, $F_{4,1}^{21}$, both outer rank-one indices of $E_6$ and the inner rank-two index with superscript 28.

The companion preprint by Q. Peng and P. Wu, [*Counterexamples to the Kneser–Tits conjecture in type E8 and vanishing of exceptional Whitehead groups*](https://doi.org/10.5281/zenodo.25723419) (2026), gives the two rank-one $E_8$ counterexamples and proves vanishing for $E_{7,1}^{66}$ in characteristic different from two when $\operatorname{cd}_2\le 3$. Its Theorem B includes the unitary index of $E_6$. Section 10 recalls that deduction from published results. The present counterexample is proved independently.

## Reproduction

Run these commands in the directory containing the manuscript. The verifier uses the Python 3.8 or later standard library and requires no network access. Tectonic may download TeX resources on first use.

~~~sh
OMP_NUM_THREADS=1 python3 -I -B verify.py
tectonic main.tex
~~~

The program exits with status zero on success. It checks the following finite calculations.

| Calculation | Scope |
| --- | --- |
| Root datum | 126 roots, the grading at vertex 1 and the central involution |
| Valuation parities | Six value classes, their translation stabilizer, Clifford invariant parity, and all 4,096 diagonal sign patterns in dimension twelve |
| Lattice interpolation | Polynomial Gram identities over $\mathbb F_{1009}[t]$ in degrees 1 through 4 for 16 graph and 8 line matrices |
| Reductions and spinor norms | Eight square endpoint comparisons with equation (7.3), eight line reductions at infinity and 400 specialized spinor-norm comparisons |
| Negative controls | The 30 ordered pairs of distinct coordinates in Example 4.2 |

The finite field examples test matrix identities. They do not reproduce the anisotropy of the iterated Laurent series form. The interpolation argument in arbitrary degree, specialization in a moving family, the two-place identity and the calculation of the Whitehead groups are proved in the manuscript. The program does not certify those proofs.

