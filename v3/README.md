# Who can be a neighbor?

**Johannes Gast · Version 3 · Computer-assisted, conditional and unrefereed**

Imagine that each dot on a map must be paired with one other dot. Draw a segment for each pair and add the lengths. Even the shortest pairing has to send an edge out of every group of three, five or seven dots. How much does that cost on a typical map?

For an even number $n$ of independent uniform points in a unit square or cube, write $L_n$ for the minimum sum of Euclidean lengths. Each edge counts once. The limit of $L_n/n^{1-1/d}$ is the matching constant $\beta_d$. Equivalently, dilate the box to volume $n$ and measure length **per point**. The second convention lets us look at groups of fixed size as the map gets bigger.

| Problem | Earlier lower estimate used for comparison | Proposed lower bound |
|:--|--:|--:|
| [113a · square](https://teorth.github.io/optimizationproblems/constants/113a.html) | [Gupta, program 1](https://github.com/mnn31/random-euclidean-constants-3d/tree/0b5d5a5e5a6b49f776e5ce26a05ce1dcad355a47/matching/planar_ordered) · 0.2817837540 | **0.282688689585** |
| [113b · cube](https://teorth.github.io/optimizationproblems/constants/113b.html) | [Anonymous, #1800](https://github.com/teorth/optimizationproblems/pull/1800) · 0.299748309524 | **0.300257616236** |

These are lower estimates for how much length any pairing needs. A larger lower bound narrows the uncertainty. It does not give a procedure for pairing the dots more cheaply. The claims depend on the manuscripts and numerical inputs in [Evidence](EVIDENCE.md).

## Start with four dots

Suppose the shortest pairing joins $x$ to $y$ and $z$ to $q$. The edge $zq$ leaves the group of three along the bottom. If we give that group extra credit for needing an exit, we have to check that the other end of the edge has enough length left.

![The pairing costs 200 plus 299. The longer edge gives 149.5 to each end.](figures/guard.svg)

The arithmetic shows a real obstacle to combining earlier arguments. In this example the unrestricted combination gives the triple end $146.25+3.25$ and lets the outside end take $150.775$. Together with the short edge that gives $500.275$. The picture exhibits a pairing of length $499$. The [reserve rule](GUARD.md) fixes the overcount. Here it happens to reach the exact answer. The example challenges a proposed combination of earlier estimates. Each earlier estimate uses its own rules.

## What changes in the random cloud

Around a typical triple, consider the question “does each point under test have some other point in its search disk?” A point that helps answer the question is called a **witness**. One point may help with several tests. These tests decide whether a lower bound is valid, so they do not assign partners.

![At left p has an earlier test and can help q. At right both search disks are empty of other sites.](figures/witnesses.svg)

On the left, $p$ finds $w$. When $q$ is tested later, the old forward search looks past $p$, its only neighbor. We keep track of the earlier success. On the right, $w$ is gone and $q$ has moved around $z$. Both tests fail in the same configuration. Subtracting the expected number of failures subtracts this outcome twice. We recover one copy.

These two savings improve different estimates of the same probability. If the earlier proof could pick the better estimate at each configuration, we must protect **both** before integrating. In space the same idea works with balls. The [probability argument](CONTACTS.md) starts with the general inequality and then calculates the improvement. The diagrams use the actual planar radii and coordinates from [an exact check](checks/scene.py).

## When half an edge is too little

Can $z$ claim $0.50$ on an edge of length $0.85$? A nearby pair $q,w$ needs a total of $0.80$. If each takes $0.40$, the claim at $z$ is too large.

![Move 0.05 of the demand from q to the exit at w. The demands on zq are now 0.50 and 0.35.](figures/transfer.svg)

Here the short edge gives $0.35$ to $q$. If $w$ has to leave the five points, its exit can cover the remaining $0.45$. But we cannot choose the matching ourselves. The [five-site argument](transfer/SHIFT.md) checks all the alternatives, including the case in which both $q$ and $w$ connect back into the triple.

## Where the improvement comes from

![Increases of about 905 and 509 millionths of length per site, including 151 and 47 from the witness tests.](figures/changes.svg)

The first part of each bar combines revised prices, previously available estimates and finer integration. In the cube it includes a new way to account for the longest side of the triple. Green shows the effect of keeping earlier witnesses. Purple counts larger odd groups, with a spatial contribution too small to see here. Orange shows the extra exit payments. [The table of terms](EVIDENCE.md) gives the arithmetic, the source of each term and the estimates with parts omitted.

## Proof guide

1. [Reserve the other endpoint's share](GUARD.md). Combine the planar triple calculation of Manan Gupta with the increased vertex prices of [version 2](../v2/README.md#proof-guide). Check the four-point example.
2. [Use the longest internal edge](triple/SPACE.md). In space, putting the saving inside the exponential and splitting one integral into four pieces preserves more information. A cosine minimization builds on [Anonymous](https://github.com/bound-notes/c113b-verification/tree/fb817baeb0c585975766abcf08b2270a9fd19460).
3. [Remember earlier witnesses](CONTACTS.md). The common probability argument applies to two different starting estimates and respects the planar choice between them.
4. [Count larger odd groups](components/README.md). Gradually join points from nearest to farthest, as in Kruskal's spanning tree algorithm. At a given distance, each group with an odd number of sites has to send out a matching edge. Intervals of unused edge length pay for nested groups of 5, 7 and 9.
5. [Share the cost of an exit](transfer/SHIFT.md). Compare all partial matchings on five sites. A [single direction](transfer/TURN.md) then suffices for four clearance tests, giving a [positive correction](transfer/INTEGRAL.md) in both dimensions.
6. [Reassemble the bounds](EVIDENCE.md). The checks identify the old assumptions, the new integrations and the limits of what a replay establishes.

## Reproduce the numbers

Run the following from the root of a full checkout, with both v2 and v3 present. The first command uses only the Python standard library. The other commands check smaller grids using python-flint 0.9.0, NumPy and a C++20 compiler supporting 128-bit integers.

~~~sh
python3 -IB v3/verify.py --quick
python3 -IB v3/recompute.py --small --compare --ubsan
python3 -IB v3/transfer/check.py --small --ubsan
~~~

[The replay guide](EVIDENCE.md#replay) includes the full commands, checks for modified results and the upstream calculations that have their own separate verification steps.

## Authorship and citation

Johannes Gast asked for one argument covering both dimensions. AI tools developed the mathematical arguments, wrote and ran the code, and drafted the text. Gast has not personally verified the proofs, computations or references.

Please use the [versioned citation](CITATION.cff) with the Git commit. [Prior work and attribution](EVIDENCE.md#prior-work-and-attribution) identifies the results and methods used here.
