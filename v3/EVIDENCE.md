# Two dimensions, one accounting rule

The proposed lower bounds are **0.282688689585** for the square and **0.300257616236** for the cube. Both are conditional and unrefereed. This note explains exactly which estimates enter each sum. See the [introductory examples](README.md) first for the geometry.

## Statement and proof

Let $X_1,\ldots,X_n$ be independent uniform points of $[0,1]^d$, with $n$ even. Let $L_n$ denote the least total length of a perfect matching using ordinary Euclidean distance. We use the usual limiting constant
$$
 \beta_d=\lim_{n\to\infty}\frac{\mathbb E L_n}{n^{1-1/d}},\qquad d\in\{2,3\}.
$$
After dilation by $n^{1/d}$ this is the expected matching length per site in a box of volume $n$, in the limit. See [Yukich](https://doi.org/10.1007/BFb0093472) for the limit theory. The point process in bounded neighborhoods of a typical interior site converges to the unit intensity Poisson process with a site at the origin.

**Claim.** Subject to the inherited inputs below and the directed calculations in this repository, the following are lower bounds on $\beta_d$. The table lists fractions as finite decimals. Every entry has already been converted to length per site.

| Contribution | Square | Cube |
|:--|--:|--:|
| Ordinary vertex prices with cut and repeat | 0.27671657496233848650 | 0.295906131043824700035515456254582515 |
| Three additional price events and one strip | 0.0006292286983847475 | 0.0005876154062101819825632453598370865 |
| Triple payment before remembering earlier sites | 0.0051200054 | 0.00365378453744824 |
| Contact correction on the same triple | 0.00015084232103495 | 0.00004672329682254 |
| Odd components of sizes 5, 7 and 9 | 0.00001023479700190817519 | 0.00000023355079657075266 |
| Extra exits using two nearby sites | 0.00006180340653405 | 0.00006312840180031 |
| **Sum** | **0.28268868958529414217519** | **0.3002576162369025427707387016144196015** |

**Why the terms add.** First work on a finite sample with distinct pair distances. This has probability one. Price the endpoints of every possible matching edge, reserving part of the length for a possible exit from a three-site group. The [planar reserve rule](GUARD.md) proves the resulting finite inequality in the square. In the cube use the [compensated rule](../v2/source/STRIP.md) and [asymmetric exits](../v2/source/LONG_EDGE.md). These rules also explain what happens when the exit of one group reaches another group. Their obligations are compatible with [larger odd components](components/README.md), which use disjoint intervals of the unused length of crossing edges.

Now average. The [vertex price argument](../v2/source/DUAL.md) and the additional price events give the first two rows. A triple gets one payment. Write that payment as an integral over its possible levels. The third row bounds this integral using older probability estimates in the plane and a refined calculation in space. The [contact inequality](CONTACTS.md) proves an increase **over those very estimates** at fixed shape, level and intensity, before any averaging. Integrating the increase gives the fourth row. This avoids assigning a second payment to the same triple. In space the comparison includes the sharper spherical lens of [§4](triple/SPACE.md). The fifth row uses the tagged component estimate.

For the sixth row, look at [two extra sets of heights](transfer/SHIFT.md). One lies above the entire old allowance and below half the nearest exit distance at the third site. The other lies above both this half-distance and the original price at that site. The finite proof treats a nearby pair and the triple as one group when necessary. It preserves all the tagged charges in row five. The [intermediate direction](transfer/TURN.md) supplies a common angular estimate for [both dimensions](transfer/INTEGRAL.md).

For the limit, truncate nearest distances, group radii and payment layers first. With bounded parameters the insertion tests depend on bounded neighborhoods, as detailed in the respective proofs. Integrate over interior sites and discard a boundary strip of vanishing relative volume. The binomial insertion densities converge to the Poisson densities on bounded sets. The limiting tests have null tie boundaries. One can first bound the number of inserted sites in the local window and then remove that bound using the uniform binomial moment bounds there. Remove the remaining cutoffs by monotone convergence of the nonnegative contributions. This argument uses linearity of expectation across the rows. It requires no independence between them.

## The numerical inputs

The [input record](data/inputs.json) identifies the files, grids and integers. Unless indicated otherwise an integer in this section has denominator $10^{17}$. For the inherited notation and original proofs use [version 2 at its original commit](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2). The readable [v2 sources](../v2/source/README.md) reproduce those files.

**Vertex prices.** Take the planar vertex floor directly from [the earlier table](../v2/source/bounds.json). In the cube retain the v2 inputs except for one [repeat calculation](../v2/source/TILTED.md). Running [tilted3.py](../v2/source/tilted3.py) with the nine grid arguments in the input record gives final numerator $745097092769123$. With $m=0.27698013918254510235$ the new vertex contribution is
$$
 m\left(1+0.09926038871729-0.03945733582574
 +0.00107575577122367+\frac{745097092769123}{10^{17}}\right).
$$

**Additional price events.** We use the disjoint events in [PAIRS](../v2/source/PAIRS.md), [PLANAR](../v2/source/PLANAR.md) and [SPATIAL](../v2/source/SPATIAL.md). In the plane the changed companion radius in [GUARD](GUARD.md) ensures compatibility. In space the two marked endpoints of events 1 and 2 can both use the first replacement, with distance to the tag at least one. The bound at the second endpoint is at least $1-r/2\ge(1+x)/2$ for pair length $r\le 1-x$. The [band argument](../v2/source/BAND.md) therefore permits setting $D=1$ throughout the corresponding angular integration. The angular threshold now covers the entire allowed range in a single calculation. Do **not** add the old band separately. In both dimensions include the [strip](../v2/source/STRIP.md) once. The conversion factor in the final column multiplies the sum divided by $10^{17}$.

| Dimension | Event 0 | Event 1 | Event 2 | Strip | Factor |
|:--|--:|--:|--:|--:|--:|
| 2 | 152508035625846 | 72077973096481 | 25391533066654 | 1713937564918 | $1/4$ |
| 3 | 104866609809312 | 83209978290694 | 21460290052895 | 2613858699358 | $m$ |

**Planar triples.** Use the two separate lower estimates for $J$ and $K$ from [Manan Gupta's results](https://github.com/mnn31/random-euclidean-constants-3d/blob/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered/README.md). His [proof](https://github.com/mnn31/random-euclidean-constants-3d/blob/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered/PROOF.md) §§7A–7B specifies the payment and estimates (i), (ii), (iii). See §§9A, 9B and 10 for the program-specific integrals. Program 1 uses a choice between (ii) and (iii) in column d. The bound in (iii) already dominates (i). The contact correction has to improve both live alternatives. Program 2 uses (iii) alone for this purpose. Each row below is a **complete alternative** for the planar calculation.

| Gupta input | $J$ | $K$ | Contact | Final lower bound |
|:--|--:|--:|--:|--:|
| Program 1 | 0.0008245492 | 0.0042954562 | 0.00015084232103495 | 0.282688689585 |
| Program 2 | 0.0008243150 | 0.0041543086 | 0.00017664113255368 | 0.282573106596 |

The first result uses program 1 only. Gupta states 0.2816 for his own result, rounding down the weaker of two programs. Our comparison uses his stronger program's 0.2817837540. Re-adding the published records reproduced his [final summary](https://github.com/mnn31/random-euclidean-constants-3d/blob/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered/FINAL.txt). The full upstream integrations remain external assumptions.

**Spatial triples.** A new calculation [splits the integral into four pieces](triple/SPACE.md). The saving from the longest internal edge enters before the final exponential. This replaces the **entire** v2 triple sum. [Anonymous](https://github.com/bound-notes/c113b-verification/tree/fb817baeb0c585975766abcf08b2270a9fd19460) improved the v2 long-edge term by $0.00000170956934005$. Our calculation uses the insight about where to minimize a cosine. Adding that improvement to the new spatial sum would double count. The comparison value including it is $0.29974830952487399554509321008401169$.

**Larger groups.** [The component sum](components/README.md) uses denominator $10^{23}$ and charges each counted group once. It has a separate [directed ledger](components/certificate.json). The elementary empty-annulus alternative in the proof is omitted from the final sums.

**Extra exits.** The calculations in [the plane](transfer/planar.txt) and [space](transfer/spatial.txt) use an integer sum scaled by $2^{117}$ and a separate coefficient for each dimension. Multiply before rounding down. The main table uses the combined increment rounded down to 17 places. The formulas and a proof that the tagged condition matters are in [the finite argument](transfer/SHIFT.md).

## Omitting contributions

All numbers below are rounded down to twelve decimal places after summation. The first line retains the new triple estimates before the correction for earlier sites.

| Calculation | Square | Cube |
|:--|--:|--:|
| Vertex, additional price events and triple | 0.282465809060 | 0.300147530987 |
| Also remember earlier sites | 0.282616651381 | 0.300194254284 |
| Also count larger odd groups | 0.282626886178 | 0.300194487835 |
| Also use the extra exits | **0.282688689585** | **0.300257616236** |
| Larger groups alone added to the first line | 0.282476043857 | 0.300147764538 |

These comparisons isolate the effects of adding terms in the displayed order. The first line also changes quadrature grids and, in the cube, the spatial integrand. It cannot be attributed to a single idea.

## Replay

From the repository root, start with Python 3.10 or later. These commands need the v2 and v3 directories side by side. Keep the original file bytes, including LF line endings.

~~~sh
python3 -IB v3/verify.py --quick
python3 -IB v2/verify.py --quick
~~~

The first command verifies the listed file digests, reads the [saved inputs](data/inputs.json), checks the odd component and [extra exit sums](transfer/INTEGRAL.md) and reassembles the two results and their alternatives with exact fractions. It can also check three cited files in a checkout of [Gupta's source](https://github.com/mnn31/random-euclidean-constants-3d/tree/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered). Pass **--gupta** followed by the path to the *planar_ordered* directory. File checks detect changes since release. They cannot establish that the saved numbers were computed correctly.

For the new integrations use a Python environment with python-flint 0.9.0, a C++20 compiler named **c++** with signed 128-bit integer support, and optionally NumPy for **--compare**. Leave assertions enabled. Use a compiler with the undefined behavior sanitizer for **--ubsan**.

~~~sh
python3 -IB v3/checks/controls.py
python3 -IB v3/recompute.py --small --compare --ubsan
python3 -IB v3/recompute.py --full --compare
python3 -IB v3/transfer/check.py --full --ubsan
~~~

The first command tries altered inputs. The second uses smaller grids. The third recomputes the first five rows and takes hours on a single core. It requires agreement of the integer numerators, including agreement between two precisions for the contacts. The fourth recomputes the extra exits and compares a smaller grid with an independent rational implementation. The optional [NumPy implementation](checks/level_replay.py) is a diagnostic comparison. Floating values play no part in the published sums.

For *recompute.py* alone, append **--part** followed by one of the following names. The option can be repeated.

| Name | Check |
|:--|:--|
| planar | One change in the v2 planar companion radius. Compile in a temporary directory and check all three event totals. |
| spatial | One change in the spatial band. Check all three event totals. |
| repeat | Use the v2 three-dimensional repeat program and check all three iterations. |
| strata | Rebuild the gamma constants at two precisions. Compile the [spatial program](triple/spatial.cpp) and check the number of rectangles and the total. |
| contacts | Recompute both dimensions at 160 and 224 bits for the full grid, or 128 and 224 bits for the smaller grid. |
| components | Reproduce all 2,754 directed floors and check them using a second calculation. |
| examples | Check both witness scenes and compare the reserve rule with exact matching on small finite instances. |

Both replays leave the earlier published estimates as premises. For those inputs, see the [v2 replay instructions](../v2/README.md#replay) and [Gupta's instructions](https://github.com/mnn31/random-euclidean-constants-3d/blob/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered/README.md). Nothing in these checks certifies the mathematical reductions or the implementation of the arithmetic libraries. In particular neither precision agreement nor agreement of the two planar totals to a few places establishes the theorem.

## Prior work and attribution

* [Jack Edmonds](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf) developed the odd-set inequalities for matching. [Joseph B. Kruskal](https://doi.org/10.1090/S0002-9939-1956-0078686-7) gives the underlying spanning tree algorithm. For the Poisson insertion formulas see [Günter Last and Mathew Penrose](https://doi.org/10.1017/9781316104477).
* Lluis Eriksson introduced the [endpoint argument](https://airr.science/papers/ARR-2026-1R91C8S60G8JX89C/versions/v1/) and [odd-cut method](https://airr.science/papers/ARR-2026-08X5PJ5GBK975RMD/versions/v1/) for the planar constant. [Manan Gupta](https://github.com/mnn31/random-euclidean-constants-3d/tree/0bf5f10be26fbaf86c0dcefb84d8bbbb278f6d8a/matching) adapted the method to space.
* See the isolated triples of [Zi-Ning Ye](https://doi.org/10.5281/zenodo.25748566) and Ricardo Pinho ([plane](https://github.com/rpinho/math/tree/1a408fae6f240d77e92cf3ce82e7f7b8dd6faae5/c113a), [space](https://github.com/rpinho/math/tree/1a408fae6f240d77e92cf3ce82e7f7b8dd6faae5/c113b)).
* Nakul Tiruviluamala developed the caps, third-order correction, single-linkage triples and earlier triple payments in the [plane](https://github.com/theslyprofessor/c113a-2d-matching-blossom-2026/tree/aaebf662367f8e1c902a04b2ba44d487b261ae1c) and in [space](https://github.com/theslyprofessor/c113b-3d-matching-blossom-2026/tree/e9e4c0421a2faea55eede4c491ec51906156285f). See also [Endre Boros and András Prékopa](https://doi.org/10.1287/moor.14.2.317) for the probability inequality.
* [Johannes Gast, v2](https://github.com/jg-codes/random-euclidean-matching/tree/1c5c59bf62e9f159b5d1e90e9112a058f1616f49/v2) supplies the prior ordered sweep, vertex improvements, strip and longest-edge arguments. [Catalogue PR #1691](https://github.com/teorth/optimizationproblems/pull/1691) records that stage and its predecessors.
* [Manan Gupta, planar ordered matching](https://github.com/mnn31/random-euclidean-constants-3d/tree/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered) supplies the two planar triple calculations, with distinct integration programs and comparisons. The proposed planar value depends directly on his first program.
* [Anonymous, spatial refinement](https://github.com/bound-notes/c113b-verification/tree/fb817baeb0c585975766abcf08b2270a9fd19460) supplies the insight about interior angular minima. [Catalogue PR #1800](https://github.com/teorth/optimizationproblems/pull/1800) gives the earlier comparison. We keep the author's chosen attribution.

For the current division of work and AI assistance see [Authorship and citation](README.md#authorship-and-citation).
