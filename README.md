# The Bollobás–Eldridge–Catlin conjecture for large degree bounds

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Results

Two graphs pack if a bijection between their vertex sets maps every edge of the first to a nonedge of the second.

**Theorem 1.1.** There is an absolute constant $D_0$ such that simple graphs $A,B$ of order $n$ with $\Delta(A)\le a$, $\Delta(B)\le b$ and $\min(a,b)\ge D_0$ pack whenever
$$
(a+1)(b+1)\le n+1.
$$
The proof includes equality and allows arbitrary ratios of the two degree bounds. The short-clique example at $n=(a+1)(b+1)-2$ shows that a uniform improvement by one vertex is impossible.

**Corollary 1.2.** Combining the theorem with [Kim and Liu, Theorem 1.3](https://arxiv.org/abs/2612.10346) or [Lin and Yang, Theorem 1.1](https://arxiv.org/abs/2612.05794) gives the conjecture for every sufficiently large order. Only this corollary needs a bounded-degree theorem. The remaining finite orders and effective values of the thresholds are unresolved here.

**Corollary 1.3.** For all sufficiently small positive $\varepsilon$, the least integer lower bound on both actual maximum degrees ensuring packing at every order under $ab\le(1-\varepsilon)n$ is
$$
\left\lfloor\frac{1-\varepsilon+\sqrt{(1-\varepsilon)(1-2\varepsilon)}}{\varepsilon}\right\rfloor+1.
$$

## Reading the proof

Sections 2 and 3 reduce the problem to dense parts, outside vertices and two constrained colorings. Sections 4–6 construct the colorings, Section 7 places temporary vertices when only one graph has a small remainder, and Section 8 completes the packing. Section 9 explains the paired-block examples. The appendices include the repeated-exclusion argument, integer cuts, absorption, palette splitting and sparse placement.

## Reproduction

Build the single-file manuscript with Tectonic. The bibliography is part of the source.

```sh
tectonic main.tex
```

The verifier uses the Python standard library, exact integers and rational arithmetic. Sampled tests use a fixed seed. Keep assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -I -B -W error verify.py
```

| Check | Scope of the supplied run |
|---|---|
| Explicit identity packings | 52 instances, 2,919,372 vertices. The full multiscale grids use $m=4,5$. |
| Paired blocks | 66 cyclic block graphs, 616,665 nonempty subsets of size at most 10 in the $P=10,d=2$ block, and 4,753 symbolic levels for $4\le m\le100$. |
| Neighborhoods and deletion | 202,013 closed-neighborhood identities, 3,076 stationary kernels and 32 complete deletion distributions. |
| Integer margins | 2,653 mixed profiles and 656 signed-transfer profiles, including 432 with repeated transfers. |
| Elementary probability estimates | 729 proposal profiles on a six-vertex graph and 728 one-color perturbations of the sampling distribution. |
| Algebra | 10 polynomial certificates in the binomial basis and selected exponent comparisons. |

The program checks these identities, examples and inequalities. The existence of the colorings, the simultaneous probability estimates, the asymptotic reduction and the theorem are proved analytically. The script is neither a general packing algorithm nor a formal verification of the theorem.

To check the distributed files before rebuilding, run `shasum -a 256 -c SHA256SUMS.txt`. The manifest covers the seven other files, including the hidden metadata file. PDF build timestamps can change the digest after recompilation.

The [MIT license](LICENSE) applies to this package. Citation details are in [CITATION.cff](CITATION.cff).
