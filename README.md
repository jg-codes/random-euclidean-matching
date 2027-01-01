# Random Euclidean matching

Pair an even number of independent uniform points in a unit square or cube. Each point has one partner. How short can the sum of the distances be?

For $n$ points, write $L_n$ for the minimum total length, counting each pair once. We study the limiting constant for $L_n / n^{1-1/d}$ in dimension $d$.

## Lower bounds in this repository

| Version | [Plane · 113a](https://teorth.github.io/optimizationproblems/constants/113a.html) | [Space · 113b](https://teorth.github.io/optimizationproblems/constants/113b.html) | Evidence |
|:--|--:|--:|:--|
| [2 · Ordered Poisson argument](v2/) | **0.281515289158** | **0.299746599955** | [Proof guide](v2/README.md#proof-guide) · [Replay](v2/matching-evidence.zip) |
| [1 · Repeated exclusions](v1/) | 0.277078809465 | 0.296153568564 | [Proof guide](v1/README.md#proof-guide) · [Replay](v1/matching-evidence.zip) |

Both versions are unrefereed. [Catalogue submission #1691](https://github.com/teorth/optimizationproblems/pull/1691) records their history. The [later comparisons](v2/README.md#prior-work-and-comparison) include stronger estimates by other authors.

## Where the extra length comes from

Take three nearby points. At least one must find its partner outside the triple. If the nearest outside point is far away, this forces a long edge. How much of its length can we count?

![The same orange matching edge leaves two disjoint triples. The four remaining points pair inside their own triples.](illustrations/one-edge.svg)

The two triples can share that edge. The [price rule](v2/source/TRIANGLE.md) reserves room for the claim at the other end. The [ordered argument](v2/source/ORDER.md) estimates how often enough room remains after accounting for the points nearby.

## Reproduce the numbers

From a checkout, Python's standard library suffices to add the saved contributions with exact rational arithmetic.

~~~sh
python3 -B v2/verify.py --quick
~~~

Recomputing the inputs takes longer. The [replay guide](v2/README.md#replay) lists the dependencies and the checks each command performs. The two archives also contain a typeset manuscript to open locally.

## Authorship and citation

Johannes Gast set the research direction and requested comparisons and critical checks. OpenAI Codex developed the arguments, wrote the programs, ran the checks and prepared the text. The contributor has not personally verified the mathematics, code or references. Independent mathematical review is pending.

Please cite the [specific version](v2/source/CITATION.cff) you use and its [original commit](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2). The first version has its own [citation](v1/source/CITATION.cff) and [original commit](https://github.com/jg-codes/random-euclidean-matching/tree/9e25e72cd1e68761b2b48afc1b92edb37416e3c7).
