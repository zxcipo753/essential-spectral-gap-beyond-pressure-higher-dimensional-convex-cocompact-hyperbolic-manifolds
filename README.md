# Essential spectral gaps beyond the pressure line on convex cocompact real hyperbolic manifolds

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 29, 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact arithmetic checks](verify.py)

## The two spectral parameters

Let $M=\Gamma\backslash\mathbb H^{n+1}$ be non-elementary and convex cocompact, with $n\ge 2$ and critical exponent $0<\delta<n$. Take the nonnegative Laplacian and the unit-speed geodesic vector field $X$. Theorem 1.1 gives a common $\varepsilon_M>0$ for which each of the following regions contains only finitely many poles of the indicated operator.

| Operator | Region |
| --- | --- |
| Scattering resolvent $(\Delta-s(n-s))^{-1}$ | $\operatorname{Re}s\ge\delta-\varepsilon_M$ |
| Scalar flow resolvent $(X+z)^{-1}$ | $\operatorname{Re}z\ge\delta-n-\varepsilon_M$ |

In the coordinate $s=n/2-i\lambda$, $z=s-n$, all but finitely many poles of either family satisfy

$$
\operatorname{Im}\lambda < \delta-\frac n2-\varepsilon_M.
$$

The reference line is the topological pressure $\delta-n/2$. When $\delta>n/2$, this estimate alone need not give a strip below the real frequency axis. The theorem includes $\delta=n/2$ and limit sets contained in proper round spheres.

## Guide to the proof

- Sections 2–4 derive cancellation from directional spread in the smallest round sphere. The ambient dimension still determines the volume of the thickened limit set. The resulting bound depends only on boundary data shared by every finite cover.
- Section 5 compares the pole orders at nonreal $s$ with $\operatorname{Re}s>\delta-1$ by differentiating an orbit kernel. The comparison covers velocity-dependent observables and makes no assertion about algebraic multiplicity.
- Section 6 constructs Zariski-dense examples showing why the gain must depend on the manifold.

For the Zariski-dense case, [Backus, Leng and Tao](https://doi.org/10.2140/apde.2025.18.1769) give a scattering gap and a cutoff estimate. The [Sarkar and Winter](https://doi.org/10.1112/S0010437X21007600) matrix coefficient estimate gives the corresponding scalar flow strip. Section 1 discusses the overlap and distinguishes these bounds from gaps measured below the real axis.

## Reproduction

From this directory, run the following commands with Tectonic and Python 3.8 or newer.

```sh
tectonic main.tex
python3 verify.py
```

The bibliography is embedded in the source. The script uses only the Python standard library and exact integer and rational arithmetic. It checks sample reflections, conditional averaging and Gram matrices, contraction constants, level schedules, exponent conversions, radial coefficients, mixed angular coefficients through bidegree $(6,6)$, and reduced boost words up to length four in dimensions three through five. A failed check raises an exception.

The uniform geometric and operator estimates, meromorphic continuation and conclusions about poles are analytic. The script neither computes a spectrum nor certifies those arguments.

## Citation and license

Citation metadata are in [CITATION.cff](CITATION.cff). The manuscript and accompanying material are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
