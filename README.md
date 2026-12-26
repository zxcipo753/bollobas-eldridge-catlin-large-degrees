# The Bollobás–Eldridge–Catlin conjecture for all sufficiently large orders

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · Version 2.0.0 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation](CITATION.cff)

## Main result

Two graphs pack if a bijection from the vertices of one graph to those of the other maps each edge to a nonedge.

**Theorem 1.2.** There is an absolute integer $n_0$ such that for every $n\ge n_0$, any two simple graphs $G_1,G_2$ of order $n$ pack whenever
$$
(\Delta(G_1)+1)(\Delta(G_2)+1)\le n+1.
$$

Equality is included. The two degrees may grow at arbitrarily different rates, and either degree may stay bounded. The proof gives no numerical value for $n_0$. The remaining finite orders are outside the conclusion.

## How the two ranges fit together

- **Theorem 1.1** gives an absolute $D_0$ for which the product bound suffices whenever both degree bounds are at least $D_0$. Sections 2–8 prove this using repeated exclusions, dense parts, exact integer capacities and constrained colorings. Section 9 illustrates why several scales of interaction matter.
- **Theorem 10.1** supplies an explicit recursion for an order threshold $n_*(a)$ for each fixed positive degree bound $a$. Section 10 treats matchings and proves the regularity estimates. Section 11 handles graphs covered almost entirely by complete components, including the parity obstruction. Sections 12–13 balance a random assignment to regular pairs, correct the class sizes and complete the embedding. Section 13.5 collects the thresholds.
- **Theorem 1.2** follows on taking $D=\max\{2,\lceil D_0\rceil\}$ and $n_0=\max_{1\le i<D}n_*(i)$. An edgeless graph packs trivially. For smaller positive maximum degree $a<D$ use $n_*(a)$, and for $a\ge D$ use Theorem 1.1.

Appendix C proves the clique tiling and matching lemma shared by the two arguments. Appendix G includes the proofs of equitable coloring, the bipartite matching criterion and the fixed point theorem, as well as the probability estimates.

**Corollary 1.3** determines the least integer lower bound on both actual maximum degrees that guarantees packing at every order subject to $ab\le(1-\varepsilon)n$. For all sufficiently small positive $\varepsilon$ it is
$$
\left\lfloor\frac{1-\varepsilon+\sqrt{(1-\varepsilon)(1-2\varepsilon)}}{\varepsilon}\right\rfloor+1.
$$

## Relation to earlier work

Version 1.0.0 appeared as [*The Bollobás–Eldridge–Catlin conjecture for large degree bounds*](https://doi.org/10.5281/zenodo.25660217). Its Corollary 1.2 deduced the large-order conclusion using a bounded-degree theorem. The present paper includes a proof of that step and retains the numbering of the large-degree theorem.

[Lin and Yang, Theorem 1.1](https://arxiv.org/abs/2612.05794) and [Kim and Liu, Theorem 1.3](https://arxiv.org/abs/2612.10346) already give the qualitative bounded-degree conclusion. Section 1.1 describes the connections between the methods. The proof uses neither preprint as a theorem input. The equitable coloring argument follows [DeBiasio, Section 2](https://arxiv.org/abs/2612.15724) and is proved in full.

## Reproduction

From the directory containing the paper, check the original files before recompiling. The manifest covers the other seven files. A fresh build may change the PDF timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tectonic main.tex
OMP_NUM_THREADS=1 python3 verify.py
~~~

The source includes its bibliography. The program needs only Python 3.8 or later and the standard library. Leave assertions enabled. Calculations use integers and rational numbers. Sampled checks use a fixed seed.

| Checks | Coverage |
|---|---|
| Explicit array packings | 52 instances on 2,919,372 vertices in total. The full multiscale grids use $m=4,5$. |
| Paired blocks | 66 cyclic graphs, 616,665 nonempty subsets of size at most ten for $P=10,d=2$, and 4,753 symbolic levels through $m=100$. |
| Deletion laws | 202,013 closed-neighborhood identities, 3,076 stationary kernels and 32 complete deletion distributions. |
| Large-degree margins | 2,653 mixed profiles and 656 signed-transfer profiles, including 432 with repeated transfers. |
| Coefficient checks | 10 binomial-basis certificates and 24 positivity certificates after clearing powers of $r$. |
| Fixed-degree arithmetic | 49,530 floor and remainder cases, 275,592 integer profiles, 80 multi-affine corners and 54 parity and availability types. |
| Explicit fixed-degree constructions | 1,460 packings, including 99 with equality at the actual degrees. Both sides of the two-class band have their own checked degree bound. |
| Price cuts | 38,203 induced-path and exclusion-union tests in strict price order, including 58 with the first order completely blocked. |
| Small graphs | 304,393 saturated pairs including repeated isomorphism types. The small graphs and fixed-degree constructions together account for 4,372,140 vertex images. |

Section 14 specifies the enumeration limits. The checks concern the stated identities, witnesses and inequalities. The asymptotic reasoning, the simultaneous probabilistic estimates and the existence of the required colorings and embeddings are proved analytically.

The [MIT license](LICENSE) covers the package.
