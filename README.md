# The Bollobás–Eldridge–Catlin conjecture for all sufficiently large orders

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Paper](main.pdf) · [LaTeX source](main.tex) · [Lean bridge](lean-bridge.tar.xz) · [Lean core](lean-core.tar.xz) · [Finite checks](verify.py) · [Citation](CITATION.cff)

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

[Lin and Yang, Theorem 1.1](https://arxiv.org/abs/2612.05794) and [Kim and Liu, Theorem 1.3](https://arxiv.org/abs/2612.10346) already give the qualitative bounded-degree conclusion. Section 1.1 describes the connections between the methods. The proof uses neither preprint as a theorem input. The equitable coloring argument follows [DeBiasio, Section 2](https://arxiv.org/abs/2612.15724) and is proved in full.

## Lean 4 formalization

**The general conclusion of Theorem 1.2 is conditional in Lean.** Section 15 distinguishes the proved cases from the hypotheses used to combine the two degree ranges. Both libraries use bijections taking edges to nonedges, including at equality in the product bound.

| Library | Proved in Lean | Hypotheses for the general conclusion |
|---|---|---|
| [Bridge](lean-bridge.tar.xz) | The cases of smaller maximum degree zero and one, the strict bound $2ab<n$, and the maximum over $1\le i<D$. | `full_large_n` for actual degrees and `stitch_bounds` for upper bounds take `LargeDegree` at $D_0$ and `FixedDegree` at $(i,N(i))$ for $2\le i<D$. The existential statement `absolute_order` assumes a uniform large-degree cutoff and a threshold for every $i\ge2$. |
| [Core](lean-core.tar.xz) | All bridge modules, the product implication whenever either maximum degree is at most two, the case $a\ge1$ with at most $a+1$ vertices outside $K_{a+1}$ components, and the inequalities for the recursion in (13.6). | `assembled` takes $D_0\ge5$, `LargeInput` at $D_0$, and `FixedInput` for **both** branches at each $3\le i<D$. The order test uses $n\ge\max_{1\le i<D}n_*(i)$. |

The core library proves finite extraction estimates and derives a packing from an exchange experiment satisfying the stated bounds. The supplement in the core archive shows that such an experiment exists exactly when there are two distinct packings on the given pair. Two packings already give a family with no bad events. The general construction of the experiment remains analytic.

For one fixed degree, Lean derives Hall's inequalities from bounds on the available images. Both branches assume a suitable partial placement and those bounds for every prepared pair. The count predicate `rowSizes` imposes no restriction below $s=-1$. The actual remainder satisfies $-1\le s\le r-2$. The separate file `supplement/ScopeChecks.lean` checks the two-packing equivalence and the range of the signed counts. Its declarations are outside the library export.

The archives retain the original Lean sources, Lake manifests, kernel exports, axiom inventories and checker logs. Their provenance files identify the [published mathematical text](https://doi.org/10.5281/zenodo.25661699) used for the builds. Its TeX digest predates Section 15. Both projects use the module name `GM013` and extract into separate directories.

## Reproduction

Check the distribution before recompiling. The manifest covers the other nine files. A fresh build may change the PDF timestamp.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
tar -xf lean-bridge.tar.xz
tar -xf lean-core.tar.xz
(cd lean-bridge && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c SOURCE_SHA256SUMS)
(cd lean-core && shasum -a 256 -c SHA256SUMS && shasum -a 256 -c SOURCE_SHA256SUMS)
tectonic -X compile main.tex
OMP_NUM_THREADS=1 python3 verify.py
~~~

Each extracted README gives local build and replay instructions. See `verification/statements.txt` for the theorem statements, `verification/definitions.txt` for the hypotheses and `verification/report.json` for the recorded checks. Both reports set `paper_complete` to `false`. The original Linux builds used Lean 4.35.0 and pinned Mathlib dependencies.

## Python checks

The program needs only Python 3.8 or later and the standard library. Leave assertions enabled. Calculations use integers and rational numbers. Sampled checks use a fixed seed.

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

The [MIT license](LICENSE) covers the authors' code. The core archive includes `NOTICE.md` and the original licenses and notices for the adapted square-path and equitable-coloring proofs.
