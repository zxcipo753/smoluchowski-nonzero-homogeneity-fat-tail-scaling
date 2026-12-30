# Dynamical Scaling at Nonzero Homogeneity and the Brownian Fat-Tail Threshold for Smoluchowski's Coagulation Equation

**Qian Peng and Peiwei Wu**

Version 1.0.1 | December 30, 2026 | [Repository](https://github.com/zxcipo753/smoluchowski-nonzero-homogeneity-fat-tail-scaling)

[Read the manuscript source](main.tex) | [Exact checks](verify.py) | [Citation](CITATION.cff) | [Zenodo metadata](.zenodo.json)

## Results

**Theorem A.** A single unit-mass datum with mass tail $1/\log R$ for $R\ge e$
works for all kernels $x y^{\lambda-1}+y x^{\lambda-1}$ with $-1<\lambda<1$.
Every mass-conserving solution from that datum satisfies a quantitative
occupation bound, and no spatial dilation keeps its mass laws
tight at late times. The separate smooth dyadic example in Section 2 excludes
narrow convergence along every continuous scale tending to infinity.

**Theorem B.** For $K=x^\lambda+y^\lambda$ with $0<|\lambda|\le1/2$, every
mass-conserving weak solution converges after rescaling to the unique unit-mass
profile. Sections 3-5 also treat the addition of $\eta(x^a y^b+x^b y^a)$ when
$-1/3\le a\le b\le1/3$, $\lambda=a+b$, $0<|\lambda|\le1/3$ and $0\le\eta<1$.
The stationary characterization requires both absolute collision integrability
and the weak identity for every smooth compactly supported test on $(0,\infty)$.

**Theorem C.** For the Brownian kernel, fix $1/3<\theta<1$. Convergence of the
rescaled number measures with number factor $T$ to the normalized profile of index
$\theta$ is equivalent to regular variation of $n_0((R,\infty))$ with index
$-\theta$. The scale is determined up to asymptotic equivalence by

$$
T\Phi(1/S(T))=1,\qquad \Phi(k)=\int (1-e^{-kx})\,n_0(dx).
$$

Section 9 recovers the known pointwise density asymptotic
$\theta x^{-1-\theta}/\Gamma(1-\theta)$ for the dynamically selected profile.
Section 10 proves necessity for any solution and any positive scale yielding
the specified normalized limit. The condition concerns the cumulative number
tail even when the density is not regularly varying.
For $2\kappa+(x/y)^p+(y/x)^p$ with $\kappa\ge1$
and $0<p\le1/3$, the corresponding interval is $p<\theta<1$.

For a regularly varying initial number density of index $-\rho$, one has
$\theta=\rho-1$. In the two critical examples below the density vanishes below
$e$ and equals the displayed expression above $e$.

| Brownian initial number density | Outcome |
| --- | --- |
| $1<\rho<4/3$ | No solution in the stated weak class |
| $x^{-4/3}$ | No solution because the collision moment diverges |
| $x^{-4/3}(\log x)^{-2}$ | Global existence and $TN(T)\to0$ on every spatial scale |
| $4/3<\rho<2$ | Attraction to the unique normalized profile |

Section 11 explains why these arguments leave open general strictly positive
two-power kernels with $\max(a,b)<1$ without the additive $x^\lambda+y^\lambda$
term, the sum kernel for $1/2<|\lambda|<1$, and the extension of the attraction
theorem to $1/3<p<1$ or $\kappa<1$.

## Reproducing the checks

Run the following command from the release directory with Python 3 and assertions
enabled. The script uses only the standard library.

~~~sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

A successful run exits with status 0 and prints six `PASS` lines followed by
`All exact finite certificates passed.`

| Group | What the program checks |
| --- | --- |
| 1 | Collision identities, critical excess and dyadic mass balance |
| 2 | Variable rates, primitive squares and the series comparison for symbolic $n\ge2$ |
| 3 | Polarization and all three energy derivatives |
| 4 | Finite-mass endpoint powers for the sum and mixed kernels |
| 5 | Tail iteration, interpolation, contraction and both frequency endpoints |
| 6 | The converse scale equation and integrability at the initial time |

The program uses rational polynomial arithmetic and exact vertices of parameter
polygons. All proofs are self-contained in [the manuscript](main.tex), including
the construction of solutions, compactness, the integral comparison, and the
limiting arguments. No proof assumes an unrefereed preprint.

## Version history

- **v1.0.1** clarifies the stationary test class in Theorem B and the converse
  in Theorem C, makes the continuous size cutoffs explicit, and gives precise
  credit for earlier profile results and the comparison method. The verification
  program is unchanged.
- **v1.0.0** was the original release, archived at
  [10.5281/zenodo.25785701](https://doi.org/10.5281/zenodo.25785701).

## Citation and license

Use the preferred article citation in [CITATION.cff](CITATION.cff) for the paper.
For the verification program, cite version 1.0.1 of the [repository](https://github.com/zxcipo753/smoluchowski-nonzero-homogeneity-fat-tail-scaling).
The concept DOI [10.5281/zenodo.25785700](https://doi.org/10.5281/zenodo.25785700)
identifies all versions.
The release is licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, and manuscript drafting.
