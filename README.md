# Random Euclidean minimum matching

Johannes Gast · 30 December 2026

**[An ordered Poisson argument for lower bounds on random Euclidean matching](v2/README.md)** proposes

$$C_2\ge 0.281515289158,\qquad C_3\ge 0.299746599955.$$

[Download the proof and replay files](v2/matching-evidence.zip) · [Read the evidence](v2/README.md) · [Inspect the directed sums](v2/bounds.json) · [Catalogue submission](https://github.com/teorth/optimizationproblems/pull/1691)

These are unrefereed computer-assisted lower bounds. The estimates use the standard normalization with each edge counted once. Neither limiting value is known exactly. See the [credits and contribution disclosure](v2/README.md#prior-work-and-comparison) before citing this work.

## Versions

- The current manuscript, source and checks are in [v2](v2/). Extract the archive and open Manuscript.html locally. Run `python3 -B verify.py --quick` to check only the arithmetic. Install python-flint 0.9.0 and GNU g++ with C++20 support and run `python3 -B verify.py` for the full replay.
- The [first revision](https://github.com/jg-codes/random-euclidean-matching/tree/9e25e72cd1e68761b2b48afc1b92edb37416e3c7) proposed 0.277078809465 and 0.296153568564. The original programs and archive at the repository root reproduce that earlier version.
