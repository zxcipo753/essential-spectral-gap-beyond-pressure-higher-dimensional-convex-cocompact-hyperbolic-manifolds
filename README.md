# Essential spectral gaps beyond the pressure line on convex cocompact real hyperbolic manifolds

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 29, 2026

[Revised source](main.tex) · [Exact arithmetic checks](verify.py) · [Published version 1.0.1](https://doi.org/10.5281/zenodo.25736469)

**Version note.** The source and citation files describe the proposed revision 1.1.0. The first-release date is unchanged. The existing `main.pdf` in the working copy is the published 1.0.1 paper. The source archive omits that PDF. Build the revised paper from `main.tex` in a fresh directory.

## A common gain on finite covers

Let $M=\Gamma\backslash\mathbb H^{n+1}$ be non-elementary and convex cocompact, with $n\ge2$ and critical exponent $0<\delta<n$. Theorems 1.1 and 1.3 give a common gain on every finite cover of $M$,

$$
\varepsilon_M\ge c_n\,\frac{\delta\,a^{\delta+2}}
{A^2\log(\mathrm e n/\delta)\log(\mathrm e/a)}.
$$

The constant $c_n>0$ depends only on $n$. Center the ball model in the convex hull of the limit set $\Lambda$. The normalized Patterson–Sullivan mass of a chordal ball of radius $0<r\le1$ centered on $\Lambda$ lies between $A^{-1}r^\delta$ and $Ar^\delta$. For every sufficiently small such ball and each unit direction tangent at its center to the smallest round sphere containing $\Lambda$, some chord from the center to a limit point in the ball has absolute projection at least $ar$. Here $A\ge1$ and $0<a\le1$.

Each resolvent has only finitely many poles in the indicated region. The exceptional sets and frequency thresholds may depend on the cover.

| Resolvent | Region |
| --- | --- |
| Scattering $(\Delta-s(n-s))^{-1}$ | $\operatorname{Re}s\ge\delta-\varepsilon_M$ |
| Scalar geodesic flow $(X+z)^{-1}$ | $\operatorname{Re}z\ge\delta-n-\varepsilon_M$ |

For $s=n/2-i\lambda$ and $z=s-n$, the pressure line is $\operatorname{Im}\lambda=\delta-n/2$. When $\delta>n/2$ the gain need not reach below the real frequency axis. Section 4 also gives a high-frequency cutoff resolvent bound. Section 6 constructs Zariski-dense classical Schottky groups with $\delta\to0$ for which every admissible gain for either family is at most $\delta+\delta^2$. The optimal dependence on the geometry remains undetermined.

## What changed in the source

- **Quantitative estimate.** Version 1.0.1 gave $c_n a^{4\delta+4}/[A^8(1+\log(A/a))]$. Proposition 3.1 now uses an input mass bound outside thin slabs and an upper ball bound on the output. Counting splits of the squared output by entropy saves a second directional test. When the output has matching covering and mass exponents, the argument works at neighborhood radii $C_1 h^\rho$ for every $1/2<\rho\le1$. Corollary 3.5 allows different input paths to miss different scales and quantifies the cost of exceptional inputs.
- **Comparison of poles.** Put $F(s)=(X+s-n)^{-1}$. For $\operatorname{Re}s_0>\delta-1$ and $s_0\ne0$, Theorem 1.2 gives $o_R(s_0)=\max(o_F(s_0)-\kappa,0)$, where $\kappa=1$ on $n/2-\{1,2,\ldots\}$ and zero elsewhere. Orders are taken in $s$, with order zero at regular points. Proposition 5.3 compares spaces of principal parts. At $s=0$ when $\delta<1$, Proposition 5.5 uses constant and linear fiber harmonics and gives a separate four-kernel formula.
- **Residue rank on covers.** For $0<\delta<1$ in every dimension considered here, Theorem 1.4 gives a flow residue at $z=-n$ of rank at least $b_1(M')=1+N(b_1(M)-1)$ on every connected degree $N$ cover $M'$. On linear fiber inputs from smooth compactly supported divergence-free fields, the restricted family has a simple pole with residue rank exactly $b_1(M')$. If the output test also comes from a divergence-free field, we prove the rank equality and positivity on real first homology for the long Schottky examples (Proposition 6.1) and whenever $m\le2$ (Proposition 6.2). The proof uses [Pankka–Souto](https://doi.org/10.1515/crelle-2016-0005) for freeness in the oriented case. It reads the generators from endpoint differences and recovers real characters from boundary periods in dimension three.
- **Earlier work.** Sections 1.2–1.4 explain the qualitative deductions from [Dyatlov–Jin](https://doi.org/10.2140/apde.2018.11.1457), [Backus–Leng–Tao](https://doi.org/10.2140/apde.2025.18.1769) and [Hadfield](https://doi.org/10.1093/imrn/rny066), including the lift from an invariant subspace. They compare the quantitative hypotheses with [Baker–Khalil–Sahlsten](https://arxiv.org/abs/2407.16699) and discuss finite-cover precedents. The obstruction uses the Schottky estimate of [Guillarmou–Naud](https://doi.org/10.1007/s00220-008-0706-z).

## Reproduction

The bibliography is embedded in the source. Use Tectonic for the article and Python 3.8 or newer for the independent finite checks.

```sh
tectonic main.tex
python3 verify.py
```

The script uses the Python standard library and exact integers and fractions. It tests sample reflections, conditional averages and Gram matrices, contraction and scale choices, weighted splits, the entropy chain rule on finite trees, variable strides and block averages, sample exponents, radial coefficients, principal part shifts, zero-parameter identities, mixed angular coefficients through bidegree $(6,6)$, reduced boost words of length at most four in dimensions three through five, small covering graphs, and strip conversions. The estimates at all scales, continuation and conclusions about poles are analytic. The script computes no spectrum.

## Citation and license

[CITATION.cff](CITATION.cff) includes the preferred article citation. The manuscript and accompanying material are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
