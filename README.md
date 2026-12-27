# The Bollobás–Eldridge–Catlin conjecture for all sufficiently large orders

[Peiwei Wu](https://orcid.org/0009-0008-3096-1669) and [Qian Peng](https://orcid.org/0009-0009-2486-2485)  
December 26, 2026 · [Correspondence](mailto:qianpeng@student.unimelb.edu.au)

[Manuscript](main.pdf) · [LaTeX source](main.tex) · [Lean 4 companion](gm013-bec-deep-lean4-l120.tar.xz) · [Python verifier](verify.py) · [Repository](https://github.com/zxcipo753/bollobas-eldridge-catlin-large-degrees)

[Published version](https://doi.org/10.5281/zenodo.25671716)

The manuscript gives the clique obstruction for each feasible pair of maximum degrees outside the product bound and makes the finite range of Lemma A.2 explicit. The archived formalization and Python verifier are unchanged.

## The packing theorem

Two graphs pack if a bijection between their vertex sets takes every edge of the first graph to a nonedge of the second. For graphs $G,B$ of order $n$, put $a=\Delta(G)$ and $b=\Delta(B)$.

**Theorem 1.2.** There is an absolute $n_0$ such that for every $n\ge n_0$ the graphs pack whenever

$$
(a+1)(b+1)\le n+1.
$$

Theorem 1.1 treats large degree bounds without restricting their ratio. Theorem 10.1 gives an order threshold for each fixed positive degree bound. Taking the maximum of the finitely many thresholds needed below the large-degree cutoff gives Theorem 1.2, including equality.

## What Lean proves

**The formalization is partial** (`paper_complete: false`). The full statements of Theorems 1.1, 1.2 and 10.1 remain analytic. The companion does not establish a general cutoff. The large-degree construction, existence of the regular partition, full sparse completion and parity repair, price balancing and probabilistic spanning embedding remain outside Lean.

The project has **34 modules**. The import module `GM013.lean` brings together 13 unchanged core modules and 20 new modules. The latter add 116 theorems. In total, 493 explicit source declarations include **384 theorems**. The **19,115 exported declarations** also include dependencies and generated auxiliaries.

| Result | Hypotheses and conclusion | Entry point in `GM013/` |
|---|---|---|
| Finite packing | The strict inequality $2ab<n$ suffices. Under the product bound, $\min(a,b)\le2$ suffices at every order. | `Swap.lean`, `DegreeTwo.lean` |
| Vertex covers | Under the product bound, a cover of size at most $\min(a,b)$ in either graph suffices. The proof places the cover in an independent set and derives Hall's inequalities from forbidden rectangles. | `Cover.lean` |
| Degeneracy | If $G$ is $d$-degenerate, $(a+d)b<n$ suffices. Under the product bound, it is enough that $db<a+b$. | `Threshold.lean` |
| Matching and rotation | The finite form of Lemma A.2 uses $\eta m\ge1$. The board conditions give a perfect matching. The rotation argument assumes the safe row minimum and loss bounds for every perfect matching of the board. The sparse corollary derives these tests from stronger degree and row bounds. | `Robust.lean`, `MatchingScale.lean` |
| Center repair | Given a homomorphism and independent centers, each class with surplus $s$ needs at least $s$ eligible centers for each deficit destination. Hall's theorem gives exact loads. With further local degree and size bounds, swaps within classes give a packing. | `Transport.lean`, `Centers.lean` |
| Small embeddings | Under the hypotheses of Lemma 10.3 with the partition and exception bounds supplied, `small_colored` finds a reduced clique and embeds the properly colored guest. | `Reduced.lean`, `Greedy.lean`, `SmallGraph.lean` |
| Stationary deletion | For $D>\Delta(G)$ dividing the size of $S$, the law chooses an independent subset of $S$ of size $\lvert S\rvert/D$ with marginal $1/D$ at every vertex of $S$. | `Stationary.lean`, `Deletion.lean` |
| Finite estimates | Lean proves the union identity for two independent draws, ten polynomial inequalities for integers $d\ge2$, $P\ge16d$, and positivity of 24 Laurent expressions for real $r\ge3$. | `Repeated.lean`, `Certificates.lean`, `Laurent.lean` |

## Three details for reading the archived scope guide

The archive preserves the verified files byte for byte. The following clarifications apply to `LEAN_BUNDLE/SCOPE.md` and agree with Section 15.

1. **Cluster adjacency in `Greedy.lean`.** The host $J$ is nonempty and the clusters have common size $N>0$. In `regular_embedding`, `hmap` requires that for every guest edge $xy$, the assigned labels $c(x),c(y)$ are adjacent in `reduced J C d ε`. The labels must be distinct, and their sets must satisfy the regularity inequalities and density threshold. The general embedding step allows overlapping sets. The application in `small_colored` assumes pairwise disjoint classes. With this assignment, $\Delta(G)\le r$, $0<d-\epsilon\le1$, $0<\epsilon\le(d-\epsilon)^r$ and $\lvert V(G)\rvert+r\epsilon N<(d-\epsilon)^rN$ give an injective embedding respecting the clusters. `SmallGraph.lean` proves `hmap` using the proper coloring and the reduced clique.
2. **Two sparse tolerances and 8,127 reduced-clique tests.** For each of the 126 integers $3\le r\le128$, `verify.py` sets $\alpha=1/(100r)$ and $\sigma=\alpha/(100r)$ and checks $r\sigma<\alpha/2$ and $2r\alpha<1/4$. Neither tolerance has a log counter. The `reduced clique bounds` counter records the separate inequality $(k-1)(1/k+6/(100r^2))<1$ for $2\le k\le r$, giving $\sum_{r=3}^{128}(r-1)=8{,}127$ tests.
3. **The 512-vertex rotation example.** On both copies of $\mathbb Z/512\mathbb Z$, `examples.py` uses the same perfect matching of consecutive pairs $\{2i,2i+1\}$ for $0\le i<256$. Row $x$ excludes only column $x+2$. Both the identity and $x\mapsto x+1$ respect the board. The identity has 256 common undirected edges. The shift has none. These counts depend on the labeling. For any two perfect matchings, composing the first mate map, the placement and the second mate map gives a bijection, so at most one cell is lost per row and column.

## Verification and reproduction

Run the following in the directory containing this README. The checks use only the Python standard library. Use Python 3.8 or later with assertions enabled.

~~~sh
python3 verify.py
tar -xf gm013-bec-deep-lean4-l120.tar.xz
python3 -B LEAN_BUNDLE/verify_bundle.py
python3 -B LEAN_BUNDLE/examples.py
~~~

The manuscript verifier checks the identities, inequalities and finite constructions described in Section 14. Its 1,460 example packings and 304,393 saturated pairs are Python counts. The separate examples exercise three concrete instances. Only the 15-vertex star example has a dedicated Lean theorem, `Sample.endpoint_test`.

The archive has SHA-256 `a90573f9a0776e90234d3855331c10f25b2a697e151a3911e68435a7945dbb7b`.

The integrity check verifies all 76 files listed in `LEAN_BUNDLE/SHA256SUMS`, hashes the decompressed export and checks the recorded results. It performs no proof replay. The archived `paper/` directory holds the original inputs to the formalization. To rebuild the current paper, run `tectonic main.tex` beside this README.

The remote build used Lean 4.35.0 and Mathlib commit `56a005855ea17e0b0958f73ec801ae140b0a1679`. Under `LEAN_BUNDLE/logs/`, `report.json` records the build, module replay and acceptance of the same export by the Lean kernel and Nanoda. See `statements.txt` and `definitions.txt` for the exact types and premises, and `targets.tsv` for source positions and axiom dependencies. The only axioms in the export are `propext`, `Classical.choice` and `Quot.sound`.

The [MIT license](LICENSE) covers the authors' code. The archive retains `NOTICE.md`, `LICENSE-OMA` and `NOTICE-OMA` for the adapted square-path proof.
