# An ordered Poisson argument for lower bounds on random Euclidean matching

[All versions](../README.md) · Version 2 · 30 December 2026 · [Original commit](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2) · [Citation](source/CITATION.cff)

An outside point can have a close neighbour that also helps another point. To estimate this effect, we reveal points in order of the distance within which a neighbour suffices. This leads to the following proposed lower bounds on the limiting minimum matching cost per point at unit density.

| Contribution | Plane | Space |
|:--|--:|--:|
| Vertex prices | 0.27671657496233848650 | 0.29588682269034944195 |
| Pair corrections after compensation | 0.00048649967769685500 | 0.00053994608346655358 |
| Ordered triple estimate | 0.00419805859837651 | 0.00320580205232090 |
| Extra slack on the longest internal edge | 0.00011415591992571 | 0.00011402912939705 |
| **Sum rounded down** | **0.281515289158** | **0.299746599955** |

The [ledger](bounds.json) keeps the rational inputs used before rounding.

## Proof guide

1. **Start with a fixed set of points.** The [matching inequality](source/DUAL.md) explains the budget for each edge. [Endpoint prices](source/ENDPOINT.md) turn nearest-neighbour distances into a lower bound.
2. **Look at three points at a time.** The [odd triple](source/TRIANGLE.md) must send an edge outside. [Ordering](source/ORDER.md) and a [second derivation](source/RECIPROCAL.md) explain the probabilistic step. The final calculation uses [companion volumes](source/cover/COVER.md) and [the longest edge](source/LONG_EDGE.md).
3. **Check that the prices fit together.** [Mutual pairs](source/PAIRS.md) give an improvement. [Compensation](source/STRIP.md) accounts for what a nearby third point could lose.

The [original proof map](source/README.md#proof-map-and-units) identifies the numerical refinements used at each step. For continuous reading, download the [complete archive](matching-evidence.zip), extract it and open `Manuscript.html`.

## Replay

From this directory, or from the extracted archive, use Python 3.12. The first command checks arithmetic on the recorded inputs. The next two replay levels also need GNU g++ with C++20 and signed 128-bit integers. Keep compiler assertions enabled.

~~~sh
python3 -B verify.py --quick
python3 -m pip install python-flint==0.9.0
python3 -B verify.py --core
python3 -B verify.py --jobs 3
~~~

The core calculation uses coarser grids and fewer terms. It gives **0.277278246768** and **0.296234820100**. The full command recomputes the directed estimates and finite controls. See the [replay log](source/logs/replay.txt) and [file digests](source/SHA256SUMS).

## Prior work and comparison

The [original references](source/README.md#prior-work-and-comparison) trace the argument from Jack Edmonds's odd sets through the contributions of Lluis Eriksson, Manan Gupta, Ricardo Pinho, Zi-Ning Ye and Nakul Tiruviluamala. [Catalogue submission #1691](https://github.com/teorth/optimizationproblems/pull/1691) includes the rows from [#1668](https://github.com/teorth/optimizationproblems/pull/1668) and [#1669](https://github.com/teorth/optimizationproblems/pull/1669).

Two subsequent refinements use different parts of this calculation.

- In the plane, [Manan Gupta](https://github.com/mnn31/random-euclidean-constants-3d/tree/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered) re-evaluates the triple term and reports 0.2816 without our pair corrections.
- In space, [Anonymous, #1800](https://github.com/teorth/optimizationproblems/pull/1800), sharpens the angular estimate for the longest internal edge and proposes 0.299748309524.

## Contribution disclosure

Johannes Gast directed the research. OpenAI Codex derived the argument, implemented the computations, ran automated checks and prepared the text. The contributor has not personally verified the mathematics, code or references. The estimates remain unrefereed.
