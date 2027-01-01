# Random Euclidean matching

Pair an even number of independent uniform points in a unit square or cube. Each point has one partner. How short can the sum of the distances be?

For $n$ points, write $L_n$ for the minimum total length, counting each pair once. We study the limiting constant for $L_n / n^{1-1/d}$ in dimension $d$.

## Lower bounds in this repository

| Version | [Plane · 113a](https://teorth.github.io/optimizationproblems/constants/113a.html) | [Space · 113b](https://teorth.github.io/optimizationproblems/constants/113b.html) | Evidence |
|:--|--:|--:|:--|
| [3 · Witnesses and exits](v3/) | **0.282688689585** | **0.300257616236** | [Proof guide](v3/README.md#proof-guide) · [Evidence](v3/EVIDENCE.md) |
| [2 · Ordered Poisson argument](v2/) | 0.281515289158 | 0.299746599955 | [Proof guide](v2/README.md#proof-guide) · [Replay](v2/matching-evidence.zip) |
| [1 · Repeated exclusions](v1/) | 0.277078809465 | 0.296153568564 | [Proof guide](v1/README.md#proof-guide) · [Replay](v1/matching-evidence.zip) |

These are conditional, computer-assisted lower bounds. Independent review is pending. [Catalogue submission #1691](https://github.com/teorth/optimizationproblems/pull/1691) records the first two versions. [The new comparison](v3/EVIDENCE.md) gives the previous estimates of Manan Gupta in the plane and Anonymous in space, the exact inputs used here and the remaining assumptions.

## Where the extra length comes from

Take three nearby points. At least one must find its partner outside the triple. If the nearest outside point is far away, this forces a long edge. How much of its length can we count?

![The same orange matching edge leaves two disjoint triples. The four remaining points pair inside their own triples.](illustrations/one-edge.svg)

The two triples can share that edge. The [price rule](v2/source/TRIANGLE.md) reserves room for the claim at the other end. The [ordered argument](v2/source/ORDER.md) estimates how often enough room remains after accounting for the points nearby.

### A point can help twice

Neighbor tests tell us when we may charge more for leaving a triple. On the left, the point $p$ has already found a neighbor. It can still help $q$. On the right, two failed tests describe one unsuccessful configuration. Tracking both effects improves the estimate in the square and the cube.

![A previous site helps the next one, and two empty searches can count one failure twice.](v3/figures/witnesses.svg)

[Follow the examples](v3/README.md) or go straight to [the probability argument](v3/CONTACTS.md). A second idea is to [treat five points together](v3/transfer/SHIFT.md). Even if a group of three needs more than half of the edge leaving it, the two outside points may still have enough room.

## Reproduce the numbers

From a checkout, Python's standard library suffices to add the saved contributions with exact rational arithmetic.

~~~sh
python3 -IB v3/verify.py --quick
~~~

[The replay guide](v3/EVIDENCE.md#replay) explains how to rerun each integration and test the figures. Earlier versions have separate [v1](v1/README.md#replay) and [v2](v2/README.md#replay) instructions and downloadable archives.

## Authorship and citation

Johannes Gast asked for one argument covering both dimensions. AI tools developed the mathematical arguments, wrote and ran the code, and drafted the text. Gast has not personally verified the proofs, computations or references.

Please cite [version 3](v3/CITATION.cff) with the Git commit when using these bounds. Version 2 has its own [citation](v2/source/CITATION.cff) and [original commit](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2). The first version has its own [citation](v1/source/CITATION.cff) and [original commit](https://github.com/jg-codes/random-euclidean-matching/tree/9e25e72cd1e68761b2b48afc1b92edb37416e3c7).
