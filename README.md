# The Bollobás–Eldridge–Catlin conjecture for all sufficiently large orders

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · Version 2.3.1 · Sole corresponding author [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Lean 4 companion](gm013-bec-deep-lean4-l325.tar.xz) · [Python verifier](verify.py) · [Repository](https://github.com/zxcipo753/bollobas-eldridge-catlin-large-degrees)

[All versions](https://doi.org/10.5281/zenodo.25660216) · [Citation](CITATION.cff) · [File bindings](paper.json)

This update replaces the Lean companion and revises Section 15. The mathematical results and Python manuscript verifier are unchanged from version 2.3.0. The archive’s source hash and line references identify version 2.0.0. See [the file bindings](paper.json) for the current source and the original proof inputs.

## The packing theorem

Two graphs pack if a bijection between their vertex sets takes every edge of the first graph to a nonedge of the second. For graphs $G,B$ of order $n$, put $a=\Delta(G)$ and $b=\Delta(B)$.

**Theorem 1.2.** There is an absolute $n_0$ such that for every $n\ge n_0$ the graphs pack whenever

$$
(a+1)(b+1)\le n+1.
$$

Theorem 1.1 treats large degree bounds without restricting their ratio. Theorem 10.1 gives an order threshold for each fixed positive degree bound. Taking the maximum of the finitely many thresholds needed below the large-degree cutoff gives Theorem 1.2, including equality.

## What Lean proves

**The Lean formalization is partial.** Theorems 1.1, 1.2 and 10.1 remain analytic in full. The deduction of Theorem 1.2 assumes Theorem 1.1 and the fixed cases $3\le i<\max(2,\lceil D_0\rceil)$. For Corollary 1.3, sufficiency assumes Theorem 1.1. The rounding and short-clique lower bound are unconditional. Lean proves a regular partition result with a different bound. The full large-degree construction, general sparse completion, price balancing and spanning procedure remain outside Lean.

The archive contains 64 proof modules and one import module, with **634 explicit declarations including 500 theorems**. The checked export contains **29,066 declarations**, including dependencies and generated auxiliaries.

| Result | Hypotheses and conclusion | Entry point in `GM013/` |
|---|---|---|
| Finite packing | The strict inequality $2ab<n$ suffices. Under the product bound, $\min(a,b)\le2$ suffices at every order. | `Swap.lean`, `DegreeTwo.lean` |
| Vertex covers | Under the product bound, a cover of size at most $\min(a,b)$ in either graph suffices. The proof places the cover in an independent set and derives Hall's inequalities from forbidden rectangles. | `Cover.lean` |
| Degeneracy | If $G$ is $d$-degenerate, $(a+d)b<n$ suffices. Under the product bound, it is enough that $db<a+b$. | `Threshold.lean` |
| Matching and rotation | The finite form of Lemma A.2 uses $\eta m\ge1$. The board conditions give a perfect matching. The rotation argument assumes the safe row minimum and loss bounds for every perfect matching of the board. The sparse corollary derives these tests from stronger degree and row bounds. | `Robust.lean`, `MatchingScale.lean` |
| Center repair | Given a homomorphism and independent centers, each class with surplus $s$ needs at least $s$ eligible centers for each deficit destination. Hall's theorem gives exact loads. With further local degree and size bounds, swaps within classes give a packing. | `Transport.lean`, `Centers.lean` |
| Small embeddings | Under the hypotheses of Lemma 10.3 with the partition and exception bounds supplied, `small_colored` finds a reduced clique and embeds the properly colored guest. | `Reduced.lean`, `Greedy.lean`, `SmallGraph.lean` |
| Stationary deletion | For $D>\Delta(G)$ dividing the size of $S$, one law gives independent sets of size $\lvert S\rvert/D$, exact marginals $1/D$ and the weighted tail in Section 4.1 at positive scale. | `Stationary.lean`, `Deletion.lean`, `DeletionMoment.lean`, `DeletionTail.lean` |
| Prescribed image | With the product bound, a cover of size at most $\min(a,b)$ and the stated strict load budget, a packing realizes the specified image of a cover vertex and all load tests. | `LoadedPacking.lean` |
| Thresholds | The two conditional deductions above use the stated regime hypotheses. The short-clique construction treats $n=(a+1)(b+1)-2$ for $a,b\ge2$. | `Regimes.lean`, `OrderThreshold.lean`, `SlackRoot.lean`, `ExactSlack.lean`, `Sharpness.lean` |
| Finite estimates | Lean proves the union identity for two independent draws, ten polynomial inequalities for integers $d\ge2$, $P\ge16d$, and positivity of 24 Laurent expressions for real $r\ge3$. | `Repeated.lean`, `Certificates.lean`, `Laurent.lean` |

## Reading the scope guide

See `LEAN_BUNDLE/SCOPE.md` for the hypotheses and limits of the formalization.

1. **Cluster adjacency in `Greedy.lean`.** The host $J$ is nonempty and the clusters have common size $N>0$. In `regular_embedding`, `hmap` requires that for every guest edge $xy$, the assigned labels $c(x),c(y)$ are adjacent in `reduced J C d ε`. The labels must be distinct, and their sets must satisfy the regularity inequalities and density threshold. The general embedding step allows overlapping sets. The application in `small_colored` assumes pairwise disjoint classes. With this assignment, $\Delta(G)\le r$, $0<d-\epsilon\le1$, $0<\epsilon\le(d-\epsilon)^r$ and $\lvert V(G)\rvert+r\epsilon N<(d-\epsilon)^rN$ give an injective embedding respecting the clusters. `SmallGraph.lean` proves `hmap` using the proper coloring and the reduced clique.
2. **Two sparse tolerances and 8,127 reduced-clique tests.** For each of the 126 integers $3\le r\le128$, `verify.py` sets $\alpha=1/(100r)$ and $\sigma=\alpha/(100r)$ and checks $r\sigma<\alpha/2$ and $2r\alpha<1/4$. Neither tolerance has a log counter. The `reduced clique bounds` counter records the separate inequality $(k-1)(1/k+6/(100r^2))<1$ for $2\le k\le r$, giving $\sum_{r=3}^{128}(r-1)=8{,}127$ tests.

## Verification and reproduction

Run these checks in a fresh directory containing the release files, using Python 3.9 or later with assertions enabled.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
tar -xf gm013-bec-deep-lean4-l325.tar.xz
python3 -IB LEAN_BUNDLE/verify_bundle.py
python3 -IB LEAN_BUNDLE/examples.py
~~~

The manuscript verifier checks the identities, inequalities and finite constructions described in Section 14, including 1,460 example packings and 304,393 saturated pairs. The companion examples test 994 integral roots and their two-sided perturbations, plus two anchored packings on 16,640 vertices at product equality.

The companion archive has SHA-256 `83bf3cff4e3dcdd56ca149643e4ff7ec92eb7eebbc0a469dbcf857926b411c04`.

The integrity check verifies all 113 files listed in `LEAN_BUNDLE/SHA256SUMS`, hashes the decompressed export and checks the archived results. It performs no proof replay. To rebuild the current paper, run `tectonic main.tex` beside this README after verifying the original files.

The remote build used Lean 4.35.0 and Mathlib commit `56a005855ea17e0b0958f73ec801ae140b0a1679`. Under `LEAN_BUNDLE/logs/`, `report.json` records the build, module replay and acceptance of the same export by the Lean kernel and Nanoda. See `full_types.log` for the exact types and premises, and `targets.tsv` for source positions and axiom dependencies. The only axioms in the export are `propext`, `Classical.choice` and `Quot.sound`.

The [MIT license](LICENSE) covers the authors' code. The archive retains `NOTICE.md`, `LICENSE-OMA` and `NOTICE-OMA` for the adapted square-path proof.

Peiwei Wu and Qian Peng take responsibility for the paper. AI assistants (Antigravity and Codex) contributed to proof exploration, verification scripting, Lean 4 formalization, and manuscript preparation and editing.
