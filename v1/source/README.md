# Counting repeated exclusions and pricing odd triples in random Euclidean matching

**Johannes Gast · 30 December 2026 · Computer-assisted draft · Unrefereed**

For the Euclidean minimum matching length on independent uniform points, in the normalization of [113a](https://teorth.github.io/optimizationproblems/constants/113a.html) and [113b](https://teorth.github.io/optimizationproblems/constants/113b.html), our proposed inequalities are

$$C_{113a}\ge 0.277078809465,\qquad C_{113b}\ge 0.296153568564.$$

We keep the capped vertex price and the selection of disjoint triples in the two pending submissions by Nakul Tiruviluamala. We evaluate the charges anew. We count repeated local failures by singling out the earliest eligible point, recover witness overlap by angular integration, and bound the part of a two-ball intersection outside a third ball by radial shells. We then raise a triple's price using actual prices at outside endpoints. Projecting the nearest outsider onto the triangle supplies an event of provably positive intensity on which this last step matters. The computation uses no numerical inequality from either submission as a premise. The reported numbers depend on the derivations in this archive, the standard matching limit and the correctness of the software.

Open [Manuscript.html](Manuscript.html) locally to read the full argument with typeset formulas. The individual proof sections are linked below. The [citation file](CITATION.cff) records the version and authorship.

## What changes the answer

For each point, charge the matching for part of its nearest distance. Also charge each sufficiently isolated group of three, since an odd group must match at least one point to the outside. One obstacle in estimating the first charge is that several nearby points can prevent the same success. Subtracting the expected count of these failures is overly pessimistic. If there are $N$ failures, the amount to restore on the witness event is $(N-1)_+$. The first eligible point, when bad, may be paired with each later bad point. This gives a lower bound with no higher-order alternating subtraction. The same counting rule works in the plane and in space.

| Successive lower sums per point, rounded down | 2D | 3D |
|---|---:|---:|
| Main vertex estimate minus first moment, plus the original triple charge evaluated here | 0.274624548407 | 0.295069844727 |
| Also restore repeated failures | 0.276454410825 | 0.295879617053 |
| Also correct for witness overlap | 0.276927858021 | 0.296041448490 |
| Also use actual prices at the outside endpoints | **0.277078809465** | **0.296153568564** |

Both second-row values exceed the full stated inequalities in the open PRs. Even the first row does so in space. A reader can test a simpler, weaker improvement first, then examine the other arguments separately. These are inequalities on the cost of an **optimal** matching. They do not measure solver run time, provide an optimum algorithm or determine either constant exactly.

## Proof map and units

1. [DUAL.md](DUAL.md) gives the finite matching inequality, the original and revised charges and the transfer to intensity one.
2. [ENDPOINT.md](ENDPOINT.md) derives the probability identity, the main and base integrals, and the spatial pair argument. [PLANAR.md](PLANAR.md) gives the planar pair argument. [ANGLE.md](ANGLE.md) supplies the final angular estimate in both.
3. [CUT2.md](CUT2.md) and [CUT3.md](CUT3.md) improve the first-moment subtraction. They do not affect the correction for repeated failures.
4. [TRIPLES.md](TRIPLES.md) estimates the original triple charge. [PARTNERS.md](PARTNERS.md) handles only its pointwise increase. It also gives lower bounds on the chance that a typical point of the Poisson process participates in a strictly improved triple.
5. [bounds.json](bounds.json) contains the exact rational sums, comparison figures and reported floors. [logs/ablation.txt](logs/ablation.txt) shows what remains on dropping terms.

For unit ball volume $v$ and dimension $d$, put $m_d=\Gamma(1+1/d)/(2v^{1/d})$. The expression used is
$$
m_d(1+I_{\rm main}-I_{\rm base}+I_{\rm cut}+I_{\rm repeat})+
\lambda(z)+\lambda(z'-z).
$$
The base column is rounded **up**. Positive contributions are rounded down. The decimal vertex line is for display only. The final addition uses exact rationals.

| Input | 2D | 3D |
|---|---:|---:|
| $m_d$ | 0.25 | 0.27698013918254510235 |
| Main | 0.157733146 | 0.08670607416 |
| Base, upper | 0.06253597 | 0.0274385655 |
| Cut | 0.0018937887830218 | 0.00058427090829792159 |
| Repeat | 0.007319449672898948 | 0.002923575415540485 |
| Vertex subtotal | 0.27610260361398018700 | 0.29436766574320234056 |
| Original triple | 0.0008252544074099 | 0.0016737827474143 |
| Increment over original | 0.00015095144376444 | 0.00011212007360566 |

## Reproduce

Tested with CPython 3.12.16 and python-flint 0.9.0. The optional diagnostic suite uses NumPy 2.3.5. Run from this extracted folder. The first command only recombines archived values. The third reruns all bound calculations in separate processes, compares integer sums and checks interval thresholds. Allow several minutes. Use `--jobs 1` for sequential execution.

```sh
python3 -B verify.py --quick
python3 -m pip install python-flint==0.9.0
python3 -B verify.py
python3 -B ablation.py
```

To reproduce the additional diagnostic comparisons and print their numerical outputs, install `numpy==2.3.5` and run `python3 -B verify.py --diagnostics`. The archived [full log](logs/replay.txt) includes those comparisons. Only the integer, rational and Arb computations are used to establish the reported floors. The finite optimal matchings, auxiliary numerical quadratures and NumPy reimplementations are error checks. An additional rational calculation in `check_pair.py` checks the coarser 160-interval spatial argument without the packing or angular refinements. It is not the final spatial estimate.

### Checks and remaining risk

- The finite diagnostic compares the original and revised dual objectives against exhaustive subset matching on 130 point clouds per dimension. Each price rule faces 7,390 edge checks per dimension. Removing the half-distance guard fails on a six-point example in both dimensions.
- The planar witness, spatial lens, main integrals, two repeated-failure calculations and partner sectors have separate numerical checks. The angular geometry, order of insertion, factors of two, shell estimates, sign of all subtractions and double-counting risk were separately reviewed by AI agents. The two original source programs were also replayed for comparison. These checks do not constitute independent human confirmation.
- The proof is not formally verified. The standard Euclidean limit theorem is used as stated in the cited catalogue and its references. The main residual risks are the geometric inequalities, translation from formulas to integer sums, and trust in the implementations of Python and Arb. A diagnostic that agrees numerically cannot rule out a shared mathematical error. For external review we particularly suggest testing the earliest-eligible counting argument and the separation between the original and incremental triple terms.

## Prior work and comparison

The odd-set inequalities go back to [Jack Edmonds](https://nvlpubs.nist.gov/nistpubs/jres/69B/jresv69Bn1-2p125_A1b.pdf). This work builds on Lluis Eriksson’s [endpoint charge](https://airr.science/papers/ARR-2026-1R91C8S60G8JX89C/versions/v1/) and [odd-cut method](https://airr.science/papers/ARR-2026-08X5PJ5GBK975RMD/versions/v1/), [Manan Gupta’s spatial adaptation](https://github.com/mnn31/random-euclidean-constants-3d/tree/0bf5f10be26fbaf86c0dcefb84d8bbbb278f6d8a/matching), and the isolated-triple work of Ricardo Pinho ([2D](https://github.com/rpinho/math/tree/1a408fae6f240d77e92cf3ce82e7f7b8dd6faae5/c113a), [3D](https://github.com/rpinho/math/tree/1a408fae6f240d77e92cf3ce82e7f7b8dd6faae5/c113b)) and [Zi-Ning Ye](https://doi.org/10.5281/zenodo.25748566). The capped vertex prices, single-linkage triple selection and original triple charge used here are those of Nakul Tiruviluamala in [#1668](https://github.com/teorth/optimizationproblems/pull/1668) and [#1669](https://github.com/teorth/optimizationproblems/pull/1669).

For the limit theorem and normalization, see [Steele (1981)](https://doi.org/10.1214/aop/1176994411), J. E. Yukich, *Probability Theory of Classical Euclidean Optimization Problems*, Lecture Notes in Mathematics 1675 (1998), and catalogue entries [113a](https://teorth.github.io/optimizationproblems/constants/113a.html) and [113b](https://teorth.github.io/optimizationproblems/constants/113b.html). We use the standard limit as an input. For Poisson insertion and the Palm distribution, see G. Last and M. Penrose, *Lectures on the Poisson Process*, Cambridge University Press (2017), Chapters 4 and 9.

### Numerical comparisons

- Nakul Tiruviluamala, [PR 1668](https://github.com/teorth/optimizationproblems/pull/1668), [pinned planar proof and code](https://github.com/theslyprofessor/c113a-2d-matching-blossom-2026/tree/aaebf662367f8e1c902a04b2ba44d487b261ae1c). Against the stated 0.27641072045034558830, the difference is 0.00066808901465441170.
- Nakul Tiruviluamala, [PR 1669](https://github.com/teorth/optimizationproblems/pull/1669), [pinned spatial proof and code](https://github.com/theslyprofessor/c113b-3d-matching-blossom-2026/tree/e9e4c0421a2faea55eede4c491ec51906156285f). Against the stated 0.2950595577, the difference is 0.001094010864. Using the source's higher-precision replay value near 0.295059557795286 gives a difference of approximately 0.001094010769.
- These comparisons refer to the open submissions seen on 30 December 2026. They do not claim priority over unpublished results or all work outside the catalogue.

## Contribution disclosure

Johannes Gast selected the research goal, asked for a comparison against the strongest available submissions and directed further probabilistic improvements and adversarial checks. OpenAI Codex derived and wrote the arguments, implemented the computations, performed the automated checks and prepared this draft. The contributor has not personally verified the mathematics, code or references. Independent expert review is pending.
