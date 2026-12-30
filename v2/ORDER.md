# Why the ordering helps

Here is a finite test of the idea behind the Poisson inequality in [TRIANGLE.md](TRIANGLE.md). It isolates the direction of the conditional probability step. The argument in TRIANGLE.md separately handles the continuum limit.

Consider an undirected graph on vertices $1,\ldots,n$ independently occupied with probabilities $p_i$. Each occupied vertex among the first $q$ requires at least one occupied neighbor. Occupied vertices after $q$ require nothing. The success probability is at least

$$
\prod_{i=1}^{q}\left(1-p_i\prod_{j>i,\ j\sim i}(1-p_j)\right).
$$

Delete the first vertex. If it is vacant, success of the remaining graph suffices. If occupied, let $W$ be its neighbors and impose the remaining requirements only outside $W$. Nonemptiness of $W$ now covers the first vertex, and the first vertex already covers all obligations in $W$. Conditional on the configuration outside $W$, adding points in $W$ can only help the requirements outside $W$. Their success probability given that $W$ is occupied somewhere is therefore at least their unconditional probability, which is at least the probability of success on the deleted graph. Equivalently, compare the success probabilities with $W$ empty and with its original product distribution. This also handles the case of zero occupancy probability without conditioning on a null event. Multiplying by the first factor and iterating proves the bound.

For directed relationships a necessary feature of this proof can fail. Suppose both vertices require a companion, each is present with probability $1/2$, and the first can use the second but the second cannot use the first. Only the empty configuration succeeds, with probability $1/4$. The proposed product would be $3/8$. The Poisson argument avoids this obstruction by processing the points in order of increasing allowed neighbor distance. If the earlier point can use a later point, the later point can use it in return.

The program `graph_check.py` enumerates all $2^{10}$ labelled simple graphs on five vertices, all five choices of $q$ from one to five, and all 32 occupancy patterns. Occupation probabilities are $(1,4,2,3,1)/5$. Of the 5,120 comparisons, 3,842 are strict. This checks the finite example only.

## The probability gain in an arbitrary window

The same argument gives a useful form of the inequality independent of dimension and matching. Let a Poisson process on a bounded window have finite diffuse intensity measure $\mu$. A deterministic core $C$ must be empty. Every point in a disjoint test region $D$ needs at least one other point as a witness. Points of the free region $F$ have no obligations. A measurable, fixed rule determines who can witness whom. Order $D$ by a measurable real label whose distribution under $\mu$ has no atoms. For $p\in D$ let $W_p$ contain all its usable witnesses in $F$, and all **later** usable witnesses in $D$ for which $p$ would also be a usable witness in return. Use only locations outside $C$.

Write $P$ for the probability of satisfying the requirements. Then

$$P\ge \exp\left(-\mu(C)-\int_D e^{-\mu(W_p)}\,\mu(dp)\right).$$

In fact one can additionally require an increasing event depending only on the process in $F$, at the cost of multiplying this lower bound by its probability. For example, one can require at least one point of a specified free region. This is relevant to the witness condition in the vertex calculation.

To see this, partition the label range into ordered slices of maximum mass $\epsilon$. Start with the process on $F$, retaining the optional increasing event, and add the slices in reverse order. For a new slice $L$, let $P_+$ be the probability of satisfying all requirements on the region already processed. The empty slice contributes $e^{-\mu(L)}P_+$. Given a single point $p$ of the new slice, put $J=W_p\setminus L$ in the processed region. Temporarily omit every test whose center is in $J$. Conditional on the process off $J$, inserting points in $J$ can only help this weakened event. Its joint probability with occupation of $J$ is at least $(1-e^{-\mu(J)})P_+$. Indeed, given the outside configuration, the chance of the weakened event when $J$ is empty is at most its unconditional chance over the process in $J$. The inserted $p$ restores the omitted tests by reciprocity. Thus each slice contributes a factor at least

$$e^{-\mu(L)}\left(1+\int_L (1-e^{-\mu(W_p\setminus L)})\,\mu(dp)\right).$$

The omission of same-slice witnesses changes the integral by at most $\mu(L)^2$. Replacing $\log(1+t)$ by $t$ in each factor gives an error at most $\mu(L)^2/2$. The sum of both errors is at most $3\epsilon\mu(D)/2$. Include the independent void in the core and let $\epsilon$ tend to zero.

For the event without the extra requirement, divide by the probability of excluding *all* points of the test region as well as the core. The guaranteed factor of improvement is

$$\exp\left(\int_D (1-e^{-\mu(W_p)})\,\mu(dp)\right).$$

This factor exceeds one whenever a positive measure of locations has positive witness measure. It is a comparison between two probability bounds. It gives no direct percentage change in the matching constant.

For related work on Poisson approximation of isolation counts, see Mathew D. Penrose, [Inhomogeneous random graphs, isolated vertices, and Poisson approximation](https://arxiv.org/abs/1507.07132). Here the inequality concerns a fixed finite window. The argument above is self-contained and we make no priority claim for the general inequality.
