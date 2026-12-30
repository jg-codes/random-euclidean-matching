# An ordered Poisson argument for lower bounds on random Euclidean matching

**Johannes Gast · 30 December 2026 · Unrefereed computer-assisted work**

For independent uniform points in a unit cube let $L_n$ be the minimum total Euclidean matching length, counting each edge once. We use the even subsequence of the standard limit $C_d=\lim L_n/n^{1-1/d}$. We propose

$$C_2\ge 0.281515289158,\qquad C_3\ge 0.299746599955.$$

The estimates apply to catalogue problems [113a](https://teorth.github.io/optimizationproblems/constants/113a.html) and [113b](https://teorth.github.io/optimizationproblems/constants/113b.html). They rely on the analytic arguments below and correct execution of the directed calculations. Neither value is asserted to be exact. No earlier numerical lower bound enters the calculation.

## How to reproduce the result

Use Python 3.12, python-flint 0.9.0 and GNU g++ with C++20 and signed 128-bit integer support. Keep compiler assertions enabled. Read [Manuscript.html](Manuscript.html) locally for the complete typeset text. From this directory or the extracted archive run

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify.py --quick
python3 -m pip install python-flint==0.9.0
python3 -B verify.py --core
python3 -B verify.py --jobs 3
~~~

The quick check uses only the standard library and verifies arithmetic on the recorded inputs. The core command independently recomputes smaller sums giving 0.277278246768 and 0.296234820100. It drops the overlap, repeat, pair and long-edge improvements and uses coarse vertex grids and 2,544 triple cells in each dimension. The last command builds temporary executables, recomputes the full directed estimates and runs finite controls. Allow substantial CPU time, especially for the repeated failures and the spatial pair calculation. The [component replay](logs/replay.txt) and [exact ledger](bounds.json) give the comparison targets. The generated numerical enclosures and CPU times can differ in their last digits.

## Proof map and units

Each point has a price. A sufficiently isolated triple must send at least one edge to the outside, so we can also charge it for a crossing. One edge may join two triples. This forces the half-edge restriction. The price increase at a mutual pair requires a further adjustment at its closest outside point.

| Contribution per point | Plane | Space |
|---|---:|---:|
| Original vertex price | 0.27671657496233848650 | 0.29588682269034944195 |
| Pair corrections including compensation | 0.00048649967769685500 | 0.00053994608346655358 |
| Symmetric triple sweep | 0.00419805859837651 | 0.00320580205232090 |
| Extra slack on the longest internal edge | 0.00011415591992571 | 0.00011402912939705 |
| **Sum rounded down** | **0.281515289158** | **0.299746599955** |

The individual entries are rounded down for display. The exact sum in bounds.json uses rational inputs. All integer numerators in that ledger use denominator $10^{17}$. Only the vertex layer and the pair layers receive the factor $m_d$, half the mean nearest distance. The two triple terms are already in cost units.

1. [Finite prices and the limiting argument](DUAL.md) establish the normalization and passage to the Palm model. [Endpoint layers](ENDPOINT.md) split the mean into a witness probability, a first moment and the excess count of failures. Use the overlap corrections for [disks](CUT_MOMENTS.md) and [balls](REFINEMENT.md), with the [spherical lens](CUT3.md). Count each failure after the first exactly once in [the repeat term](TILTED.md).
2. [Odd triples](TRIANGLE.md) use the middle side as unit length. The point with the smallest required companion radius can share a neighbor with later points. [The finite argument](ORDER.md) and [a second derivation](RECIPROCAL.md) explain the ordering. [Companion volume](cover/COVER.md) replaces the earlier numerical sweep by accounting for volume lost to a second ball. [The longest edge](LONG_EDGE.md) gives a separate increment only where the matching forces that edge. The earlier triple totals in TRIANGLE.md are comparison values only.
3. [Mutual pairs](PAIRS.md) give the event definitions. Use the revised [spatial tests](SPATIAL.md) with the extra [3D angular band](BAND.md), and the [planar calculation](PLANAR.md) which already includes that band. Both calculations replace the earlier pair totals. [Compensation](STRIP.md) gives the final finite pricing rule, proves compatibility with the triple guards and adds one disjoint strip in each dimension. In particular a third vertex cannot take full credit for a price increase and also keep the same crossing charge.
4. Adding the resulting nonnegative contributions is justified by the finite budget in STRIP.md and the bounded local truncations there and in DUAL.md. The same parameters apply throughout each dimension. The pairs $(a,c)$ are $(17/20,3/4)$ and $(3/4,33/50)$ respectively.

## Checks and limitations

Run `python3 -B geometry.py` for exact integer checks and five rejection controls. One counterexample uses points 0, 9, 24, 44, 60 and 71 on a line. Removing the third-vertex restriction without compensation would claim 40.125 against an optimum of 40. The finite examples test the accounting only.

A separately written Arb implementation, `python3 -B gain_arb.py 72 44 24`, gives [slightly larger long-edge contributions](logs/gain_arb.log). The ledger uses the lower integer calculation once. Omitting that increment gives 0.281401133238 and 0.299632570826. Optional numerical diagnostics use NumPy and, for check_caps.py, SciPy. Examples include `python3 -B check_loss.py cover`, `python3 -B check_gain.py . --records`, and `python3 -B check_joint.py .`. These checks share assumptions with the main calculation. They cannot establish the continuum argument or replace external review.

## Prior work and comparison

The odd-set inequalities go back to [Jack Edmonds](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf). This work builds on Lluis Eriksson’s [endpoint charge](https://airr.science/papers/ARR-2026-1R91C8S60G8JX89C/versions/v1/) and [odd-cut method](https://airr.science/papers/ARR-2026-08X5PJ5GBK975RMD/versions/v1/), [Manan Gupta’s spatial adaptation](https://github.com/mnn31/random-euclidean-constants-3d/tree/0bf5f10be26fbaf86c0dcefb84d8bbbb278f6d8a/matching), and the isolated-triple work of Ricardo Pinho ([2D](https://github.com/rpinho/math/tree/1a408fae6f240d77e92cf3ce82e7f7b8dd6faae5/c113a), [3D](https://github.com/rpinho/math/tree/1a408fae6f240d77e92cf3ce82e7f7b8dd6faae5/c113b)) and [Zi-Ning Ye](https://doi.org/10.5281/zenodo.25748566). The capped vertex prices, single-linkage triple selection and original triple charge used here are those of Nakul Tiruviluamala in [#1668](https://github.com/teorth/optimizationproblems/pull/1668) and [#1669](https://github.com/teorth/optimizationproblems/pull/1669).

For the limit theorem and normalization, see [Steele (1981)](https://doi.org/10.1214/aop/1176994411), J. E. Yukich, *Probability Theory of Classical Euclidean Optimization Problems*, Lecture Notes in Mathematics 1675 (1998), and catalogue entries [113a](https://teorth.github.io/optimizationproblems/constants/113a.html) and [113b](https://teorth.github.io/optimizationproblems/constants/113b.html). We use the standard limit as an input. For Poisson insertion and the Palm distribution, see G. Last and M. Penrose, *Lectures on the Poisson Process*, Cambridge University Press (2017), Chapters 4 and 9.

### Numerical comparisons

The comparison uses the proposed lower bounds in the two open submissions by Nakul Tiruviluamala. The links below identify the source versions.

| Entry | Prior proposed bound | Gain in this revision |
|---|---:|---:|
| [#1668](https://github.com/teorth/optimizationproblems/pull/1668) · [2D source](https://github.com/theslyprofessor/c113a-2d-matching-blossom-2026/tree/aaebf662367f8e1c902a04b2ba44d487b261ae1c) | 0.27641072045034558830 | 0.00510456870765441170 |
| [#1669](https://github.com/teorth/optimizationproblems/pull/1669) · [3D source](https://github.com/theslyprofessor/c113b-3d-matching-blossom-2026/tree/e9e4c0421a2faea55eede4c491ec51906156285f) | 0.29505955770000000000 | 0.00468704225500000000 |

The higher-precision replay of the spatial source before formatting gives approximately 0.295059557795286. The comparison above uses its stated number. The [first revision](https://github.com/jg-codes/random-euclidean-matching/tree/9e25e72cd1e68761b2b48afc1b92edb37416e3c7) proposed 0.277078809465 and 0.296153568564. The new triple contribution replaces both of that revision’s triple terms.

## Contribution disclosure

Johannes Gast set the research goal, requested comparisons with the strongest available submissions and directed further probabilistic improvements and critical checks. OpenAI Codex derived and wrote the arguments, implemented the computations, performed automated checks and prepared this draft. The contributor has not personally verified the mathematics, code or references. Independent expert review is pending.
