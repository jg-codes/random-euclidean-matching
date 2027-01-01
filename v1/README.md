# Counting repeated exclusions and pricing odd triples in random Euclidean matching

[All versions](../README.md) · Version 1 · 30 December 2026 · [Original commit](https://github.com/jg-codes/random-euclidean-matching/tree/9e25e72cd1e68761b2b48afc1b92edb37416e3c7) · [Citation](source/CITATION.cff)

The first version proposes lower bounds **0.277078809465** in the plane and **0.296153568564** in space. [Version 2](../v2/README.md) replaces the triple calculation and raises both bounds.

## Proof guide

One point may have several unsuitable partners. Counting every failure separately can charge that point several times. [The endpoint estimate](source/ENDPOINT.md) restores part of this loss, and [the angular argument](source/ANGLE.md) accounts for overlap. For an [isolated triple](source/TRIPLES.md), using the actual price of the [outside partner](source/PARTNERS.md) gives another improvement.

- [Read the original proof and comparisons](source/README.md)
- [Inspect the exact contributions](source/bounds.json)
- [Download the typeset manuscript and replay files](matching-evidence.zip)

## Replay

From this directory or the extracted archive, run `python3 -B verify.py --quick` to check arithmetic on the saved inputs. For the directed calculations, see the [original instructions](source/README.md#reproduce) and [replay log](source/logs/replay.txt).

## Contribution disclosure

Johannes Gast set the research priorities and requested critical checks against the open submissions. OpenAI Codex derived the argument, wrote the programs, ran the checks and prepared the text. The contributor has not personally verified the mathematics, code or references. The estimates remain unrefereed.
