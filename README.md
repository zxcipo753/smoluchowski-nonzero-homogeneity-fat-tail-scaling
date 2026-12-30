# Dynamical Scaling at Nonzero Homogeneity and the Brownian Fat-Tail Threshold for Smoluchowski's Coagulation Equation

**Qian Peng and Peiwei Wu**  
December 30, 2026  
Correspondence to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [Manuscript source](main.tex) · [Exact checks](verify.py) · [Checksums](SHA256SUMS.txt)

[Zenodo concept DOI](https://doi.org/10.5281/zenodo.25785700) links the successive deposits of this preprint.

## Results

**Theorem A.** The same unit-mass datum with mass tail $1/\log R$ for $R\ge e$
works for every $-1<\lambda<1$ and $K=xy^{\lambda-1}+yx^{\lambda-1}$.
A global mass-conserving solution exists. Every such solution satisfies
a logarithmic occupation bound, and no spatial dilation keeps the mass
laws tight at late times. Corollary 2.6 shows that tightness for any
unit-mass datum would require a finite initial moment of some order
strictly above one. A separate smooth dyadic example excludes narrow
convergence on every continuous scale tending to infinity.

**Theorem B.** For $K=x^\lambda+y^\lambda$ with $0<|\lambda|\le1/2$,
every datum of finite positive mass admits a mass-conserving solution.
Every such solution converges after normalization to the same unit-mass
profile. This also holds after adding $\eta(x^a y^b+x^b y^a)$ for
$-1/3\le a\le b\le1/3$, $\lambda=a+b$, $0<|\lambda|\le1/3$ and $0\le\eta<1$.
The stationary characterization requires absolute collision integrability
and the weak identity for every smooth compactly supported test on $(0,\infty)$.
Corollaries 11.2 and 11.3 extend the sum result through
$v_{\mathrm{s}}$ and give a sufficient condition for finite mixtures.
Proposition 11.1 bounds the sharp threshold for the power weights
$1\le k\le 2-|\lambda|$ by $0.613\le v_{\mathrm{s}}<0.614$.
Its counterexamples concern the comparison on pairs of measures.
The range of dynamical attraction could be larger.

**Theorems C and D.** For $K=2\kappa+(x/y)^p+(y/x)^p$ take $0<p\le1/3$
and $\kappa\ge1$. Assume $n_0\ne0$ and $\int(1\wedge x)\,dn_0<\infty$.
A solution with a nonzero narrow limit of the rescaled number measures
$t(D_{1/b(t)})_\# n_t$ exists exactly when the initial transform
$\Phi(q)=\int(1-e^{-qx})\,dn_0$ varies regularly at zero with
$p<\theta\le1$. Define $S(t)$ by $t\Phi(1/S(t))=1$ for large $t$.
For every solution the admissible scales are exactly those with
$b(t)/S(t)\to a\in(0,\infty)$. The limit is the dilation by $1/a$
of the unique profile with transform asymptotic to $q^\theta$ at zero.

For $\theta<1$ the condition is regular variation of the cumulative
number tail with index $-\theta$. Section 9 recovers the known density
asymptotic $\theta x^{-1-\theta}/\Gamma(1-\theta)$ of the selected profile.
At $\theta=1$ the condition is slow variation of truncated mass.
This includes both finite mass and the density $x^{-2}$ on $[1,\infty)$,
for which $S(t)\sim t\log t$.

For Brownian coagulation, $p=1/3$ and $\kappa=1$. A regularly varying
number density of index $-\rho$ with $1<\rho<2$ has cumulative tail
index $1-\rho$. The two critical examples below vanish below $e$.

| Initial number density | Outcome in the stated weak class |
| --- | --- |
| Regular variation with $1<\rho<4/3$ | No solution |
| $x^{-4/3}$ | No solution |
| $x^{-4/3}(\log x)^{-2}$ | Global existence and $tN(t)\to0$ on every spatial scale |
| Regular variation with $4/3<\rho<2$ | Attraction to the normalized profile |

Corollary 11.4 gives the full classification for $0<p\le p_*$,
$\kappa\ge p/(2-3p)$, with $p_*>17/50$. The existence criterion,
critical collapse and necessity for a nonzero limit hold for all
$0<p<1$, $\kappa\ge0$. The sufficient bounds on the comparison
in Section 11 do not assert optimality.

## Reading and checking the paper

The [PDF](main.pdf) is compiled from [main.tex](main.tex). To reproduce it with Tectonic and the cached TeX bundle, run
```sh
SOURCE_DATE_EPOCH=0 tectonic --only-cached -Z deterministic-mode main.tex
shasum -a 256 -c SHA256SUMS.txt
```

From this directory run the following command with Python 3 and
assertions enabled. Only the standard library is needed.

~~~sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

A successful run prints six PASS lines and ends with
“All exact finite certificates passed.”

| Group | Checks |
| --- | --- |
| 1 | Collision identities, critical excess and dyadic balances |
| 2 | Variable rates, primitive squares, series comparison and rational bounds for the power weights |
| 3 | Polarization, energy derivatives and damping identities |
| 4 | Finite-mass endpoint powers for the sum and mixed kernels |
| 5 | Tail iteration, interpolation, contraction and endpoint powers including index one |
| 6 | The scale equation, moment defect and estimates down to time zero |

The program checks finite algebraic statements over the rationals.
The construction of solutions, compactness, infinite series,
quadratic forms and limit arguments are proved analytically in the paper.
No proof assumes a result from an unrefereed preprint.

## Lean 4 formalization

The archive Smoluchowski-lean4-stage1-v111.tar.gz contains a partial Lean 4 formalization. Under the measure and Borel measurability conventions in SCOPE.md, it proves Lemmas 3.2, 4.2 and 6.1 and Corollary 6.7. It covers parts of Theorem C, Lemmas 5.1, 7.4 and 8.1, Propositions 6.2, 6.6 and 10.4 and Corollary 11.4. Some of these deductions assume analytic estimates or evolution equations. The other 36 numbered results have no formal proof here. The proofs of Theorems A–D remain analytic, and none of the four is fully formalized.

### Checking the release asset

Compare the archive's SHA-256 with the digest supplied with the release. From the repository root, extract the asset into a fresh directory and run the following checks with Python 3.8 or later and XZ Utils.

```sh
shasum -a 256 Smoluchowski-lean4-stage1-v111.tar.gz
mkdir stage1
tar -xzf Smoluchowski-lean4-stage1-v111.tar.gz -C stage1
cd stage1/Smoluchowski
shasum -a 256 -c SHA256SUMS
xz -t Smoluchowski.ndjson.xz
OMP_NUM_THREADS=1 python3 -IB -W error check_scope.py --source ../../main.tex
```

The checker compares the export, both sets of recorded logs and the numbered statements. It does not run a kernel or decide mathematical equivalence. See `SCOPE.md` for the hypotheses of each deduction and `verification.json` for the inventory.

## Citation and license

[CITATION.cff](CITATION.cff) identifies the preprint and the companion software. The [deposit metadata](.zenodo.json) links to the [repository](https://github.com/zxcipo753/smoluchowski-nonzero-homogeneity-fat-tail-scaling). The license is [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

## Author contributions and AI disclosure

Qian Peng and Peiwei Wu conceived the research program, shaped the mathematical framework and proof strategy, reviewed and revised the manuscript and the Lean 4 formalization scope, and take responsibility for the content of the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, Lean 4 formalization, verification scripting, and manuscript drafting.
