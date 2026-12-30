# An extra gain from reciprocal witnesses

This section gives a second proof of the Poisson estimate in [ORDER.md](ORDER.md) and a strengthening. Only the original estimate enters the matching numbers. We isolate the gain at the level of a probability so that it can be checked without any matching computation.

## Statement

Let a Poisson process have finite diffuse intensity measure $\mu$ on a test region $D$ and a disjoint free region $F$. Order $D$ by a real rank with atomless pushforward measure. Write $q>p$ for a larger rank. All regions, ranks and relations are measurable and fixed before sampling. Each occupied test point must have at least one other point acceptable to it. Free points need no witness. The same witness may serve several points. Let $P$ denote the probability of success.

For each $p\in D$, take $W_p$ to consist of acceptable free locations and later test locations $q$ such that $p,q$ are mutually acceptable. Put
$$
 z_p=e^{-\mu(W_p)},\qquad a_p=1-z_p .
$$
Let $R_p$ contain all mutually acceptable test neighbors of $p$, both earlier and later. We can take equality, or use a measurable enlargement in $D$. Define
$$
 b_p=\frac{z_p}{1+\mu(R_p)},\qquad
 g(p,q)=a_p\min(b_p,b_q)\mathbf{1}_{\{q\in D\cap W_p\}}.
$$
One may also take any nonnegative $g$ on the same ordered pairs satisfying $g(p,q)\le b_p$ and $g(p,q)\le a_p b_q$, and zero elsewhere. For example $\min(b_p,a_p b_q)$ on the pairs meets these conditions. With $g$ as displayed above, if $\mu(R_p),\mu(R_q)\le M$ and $\mu(W_p),\mu(W_q)\le L$ then $g(p,q)\ge a_p e^{-L}/(1+M)$ on these pairs.

Then
$$
 P\ \ge\ \exp\left(-\int_D z_p\,\mu(dp)+\int_{D^2}g(p,q)\,\mu(dp)\mu(dq)\right).
$$
A separate core that must be empty contributes its independent void factor. With the displayed choice of $g$, the gain over the original exponential is strict if the set of mutually acceptable test pairs has positive product measure. This follows by Fubini, positivity of $z_p$ and $a_p>0$ whenever $\mu(W_p)>0$.

## Proof by exposing the first test point

Integrals below use $\mu$. Consider any suffix $S$ of the rank order and any measurable $A\subset S$. Only the points in $A$ have obligations. Points in $S\setminus A$ and $F$ are free, and earlier points are absent. Let $H(S,A)$ be the success probability in this problem multiplied by $e^{\mu(A)}$. Define
$$
 C(A)=\int_A a_p+\int_{A^2}g(p,q).
$$
The functions $a,z,g$ stay fixed at the values defined for the original problem.

For $p\in A$, write $S_p$ for the strict suffix after $p$, $T=A\cap S_p$, and $J=T\cap W_p$. We claim
$$
 H(S,A)\ge 1+\int_A a_p e^{\mu(J)} H(S_p,T\setminus J)\,\mu(dp). \tag{1}
$$
The empty test configuration gives the one. Otherwise, expose the first occupied test point $p$ by Poisson insertion. The earlier part of $A$ must be empty, at probability $e^{-\mu(A)+\mu(T)}$. Discard any earlier free points. On the remaining process relax the obligations in $J$ and require occupancy somewhere in $W_p$. Given the configuration off $W_p$, the relaxed success event can only be helped by insertions in $W_p$. Its probability given vacancy there is at most its unconditioned probability. Thus the joint probability is at least $a_p$ times the relaxed success probability. Inserting $p$ then restores the obligations in $J$ by reciprocity and $p$ itself has a witness. Cancelling exponential factors proves (1).

The reason for the denominator in $g$ is that the total weight of pairs incident to any $q$ is bounded by
$$
 \int_D(g(q,r)+g(r,q))\,\mu(dr)
 \le \frac{z_q\mu(R_q)}{1+\mu(R_q)}.
$$
Only one orientation can contribute. Dropping $J$ therefore gives
$$
 \mu(J)+C(T\setminus J)-C(T)
 \ge \int_J\frac{z_q}{1+\mu(R_q)}\,\mu(dq).
$$
Using $e^x\ge1+x$ and $g(p,q)\le a_p b_q$ yields
$$
 a_p e^{\mu(J)+C(T\setminus J)}
 \ge \left(a_p+\int_T g(p,q)\,\mu(dq)\right)e^{C(T)}. \tag{2}
$$

The integral of the right side of (2) over $A$ is $e^{C(A)}-1$. Indeed give each point $p\in A$ weight $a_p+\int_A g(p,q)\,\mu(dq)$. Its mass on a strict suffix $T$ equals $C(T)$ since every pair is assigned to its earlier endpoint. Expand the exponential in powers of that atomlessly ranked measure and integrate over the smallest rank. Equivalently, the ordered region for $n$ such points has mass $C(A)^n/n!$.

Finally (1) and (2) imply that $[e^{C(A)}-H(S,A)]_+$ is at most the integral of the corresponding suffix errors with weights $a_p e^{\mu(J)}$. By the incident estimate $C(A)\le\mu(A)$. The errors and weights are thus at most $e^{\mu(D)}$. Iterating $n$ times over strictly increasing ranks bounds the error by
$$
 e^{\mu(D)} \frac{(e^{\mu(D)}\mu(D))^n}{n!},
$$
which tends to zero. Set $S=A=D$ to obtain the claim. With $g=0$ the argument also proves the original estimate. If an increasing event depending only on $F$ is required, the same comparison works after multiplying the candidate lower bound by its probability, starting with that probability in place of one in (1).

## A case with an exact answer

Take $D=[0,1]$ with unit Lebesgue intensity, use the usual order, let every pair be acceptable and take $F$ empty. Success fails exactly when there is a single point. Thus $P=1-e^{-1}$. Here $z_p=e^{p-1}$, $R_p=D$ up to null sets, and
$$
 \int_{D^2}g=\frac12\int_0^1 z_p(1-z_p)(1-p)\,dp
 =\frac12\int_{1/e}^1 (1-z)(-\log z)\,dz=\frac38-\frac1e+\frac{3}{8e^2}.
$$

| Event or estimate | Probability, rounded |
|---|---:|
| Test region empty | 0.367879 |
| Original exponential | 0.531464 |
| With reciprocal pairs | 0.563127 |
| Exact answer | 0.632121 |

In this example the extra term removes about 31.46% of the difference between the original exponential and the exact answer. This example illustrates the size of one correction. It supplies no estimate of the percentage change in a Euclidean matching constant.
