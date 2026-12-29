# Essential spectral gaps beyond the pressure line on convex cocompact real hyperbolic manifolds

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 29, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact arithmetic checks](verify.py)

## Quantitative pressure gain

Let $M=\Gamma\backslash\mathbb H^{n+1}$ be non-elementary and convex cocompact, with $n\ge 2$ and critical exponent $0<\delta<n$. Center the ball model in the convex hull of the limit set $\Lambda$. Theorem 1.3 gives a common gain for the two resolvents on every finite cover of $M$,

$$
\varepsilon_M \ge c_n\,\frac{a^{4\delta+4}}{A^8(1+\log(A/a))}.
$$

Here $A\ge1$ bounds the normalized Patterson–Sullivan mass of a ball centered on $\Lambda$ between $A^{-1}r^\delta$ and $Ar^\delta$ for $0<r\le1$. For every sufficiently small such ball and each unit tangent direction to the smallest round sphere containing $\Lambda$, some chord from the center to a limit point in the ball has absolute projection at least $ar$ in that direction. The constant $c_n>0$ depends only on $n$. No optimality of the powers is claimed.

Theorem 1.1 gives finitely many poles in each of the following regions. The exceptional sets and frequency thresholds may vary with the cover.

| Operator | Region |
| --- | --- |
| Scattering resolvent $(\Delta-s(n-s))^{-1}$ | $\operatorname{Re}s\ge\delta-\varepsilon_M$ |
| Scalar geodesic flow resolvent $(X+z)^{-1}$ | $\operatorname{Re}z\ge\delta-n-\varepsilon_M$ |

With $s=n/2-i\lambda$ and $z=s-n$, all but finitely many poles of either family satisfy $\operatorname{Im}\lambda<\delta-n/2-\varepsilon_M$. For $\delta>n/2$, improving the pressure line need not give a strip below the real frequency axis.

## Relation to earlier results

Sections 1.2–1.3 explain how to recover the qualitative assertions from prior work, including the case of a proper invariant sphere with arbitrary orthogonal normal holonomy.

- [Backus–Leng–Tao](https://doi.org/10.2140/apde.2025.18.1769) give a quantitative four-point criterion and a Zariski-dense scattering theorem. Sections 2–4 pair scales on the full ambient neighborhood and compare descendant and parent masses directly to obtain the displayed powers of $a$ and $A$.
- [Baker–Khalil–Sahlsten](https://arxiv.org/abs/2407.16699) give a Zariski-dense gap for $\delta\le n/2$ using affine nonconcentration of the measure without a separate doubling constant. [Li–Naud–Pan](https://doi.org/10.1215/00127094-2020-0058) discuss a common essential gap on every finite cover for Zariski-dense Schottky groups in dimension three.
- [Hadfield’s Jordan filtration](https://doi.org/10.1093/imrn/rny066) and absolute convergence imply Theorem 1.2. Section 5 gives an elementary alternative by differentiating a single scalar orbit kernel. The pole orders agree at nonreal $s$ with $\operatorname{Re}s>\delta-1$. The comparison excludes the left edge and real parameters and makes no claim about algebraic multiplicities.
- Section 6 uses [Guillarmou–Naud](https://doi.org/10.1007/s00220-008-0706-z) on orientation-preserving examples. A nonreal subsequence inside the open width-one region transfers the obstruction to the flow. Neither family admits a positive gain uniform over all manifolds of a fixed dimension.

## Reproduction

From this directory, run the following commands with Tectonic and Python 3.8 or newer.

```sh
tectonic main.tex
python3 verify.py
```

The bibliography is embedded in the source. The script uses only the Python standard library and exact integer and rational arithmetic. It checks sample reflections, conditional averaging and Gram matrices, contraction constants, level schedules, exponent conversions, radial coefficients, mixed angular coefficients through bidegree $(6,6)$, and reduced boost words up to length four in dimensions three through five. A failed check raises an exception.

The uniform geometric and operator estimates, meromorphic continuation and conclusions about poles are analytic. The script neither computes a spectrum nor certifies those arguments.

## Citation and license

[CITATION.cff](CITATION.cff) gives the citation metadata for release `1.0.1`. The manuscript and accompanying material are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
