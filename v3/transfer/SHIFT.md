# Can an edge give more than half to one end?

**Johannes Gast · Mathematical supplement · Unrefereed**

Yes. Take $z$ in a group of three and $q,w$ a close pair outside it. If $zq$ leaves too little room for $q$, look at the partner of $w$. We can sometimes count the five sites together and still pay for everything. In the example below, an edge of length $.85$ gives $.50$ to $z$. Its usual half would be only $.425$.

The proof works in any finite metric with distinct distances. It gives **two kinds of extra layers** above [the original rule](../GUARD.md). Each uses one pair of witnesses $q,w$. Keep all original vertex tests and prices $p_i$. Among larger odd components in (4) of that proof, keep precisely the *tagged* estimate used in [the numerical bound](../components/README.md). At every credited time $t$ there must be a site of the component within $t/c$ of all its members. Section 5 gives a counterexample if this requirement is dropped.

## 1. What a group of sites can claim

Partition the sites into groups. Give each site $i$ an exit price $b_i$. Suppose every edge between different groups pays both exit prices. A group $G$ can claim
$$
 \min_N\left(\sum_{ij\in N} D_{ij}+\sum_{i\text{ left over by }N} b_i\right),       \tag{1}
$$
where $N$ ranges over all matchings inside $G$, including the empty matching. Indeed, take the internal edges of any perfect matching as $N$. The remaining sites have to use exits. Add over groups. We will also reserve disjoint parts of crossing edges for larger groups in §4.

For the triple $x,y,z$ of [the reserve rule](../GUARD.md), let $r=|xy|$ be the mutual nearest distance and $L=|xz|<L'=|yz|$ the distances to the closest outsider. For a proposed height $h>0$ take
$$
 \alpha_z=h,\qquad
 \alpha_x=\max(r/2,r+h-L'),\qquad \alpha_y=\max(r/2,r+h-L).
$$
Then (1) is exactly $r+h$. Using $xy$ achieves it. The alternatives $xz,yz$ and three exits cost at least this much. We use these exit prices either for the triple alone or as part of a group of five. Sites and triples that keep the old rule can use its original prices and internal odd-set charge. Equivalently, (1) for each old triple is at least that charge plus its three singleton prices.

For the rest of the finite construction use **units of $2h$**. In these units $h=1/2$. Write
$$
 L=u,\qquad r=\rho u,\qquad 0<u,\rho<1,\qquad
 P=\max(\rho u,1-2(1-\rho)u).
$$
Then $2\alpha_x,2\alpha_y\le P\le1$. Let $q$ be the nearest outsider to $z$ and $w$ the nearest site to $q$. Write $R=|zq|$ and $S=|qw|$. We insist that $x,y,z,q,w$ are five distinct sites. In the insertion integral these roles will be unique.

## 2. A test a reader can implement

Both tests use $S<R$, $R>u$, and the radii
$$
 B=\min\left(\frac1{2(1-c)},\frac{1-au}{1-a}\right),\qquad
 A=\max\left(u,\min\left(\frac{P}{2(1-c)},\frac{P-a\rho u}{1-a}\right)\right).
$$
Here $1<B$ and $P\le A\le B$ by $P\ge\rho u$ and $P-a\rho u\le1-au$. Require $|xq|,|yq|\ge J$ and $|xw|,|yw|\ge M$, $|zw|\ge\max(M,R)$. A list of void radii around $z,x,y,q,w$ concerns **all sites except those five**. Equalities in the following geometric conditions can be discarded in the integral.

### Outer layer, $R>1$

Require
$$
 u\min(2c,1+a-a\rho)<1,\quad R<B,\quad
 S>\max((R-1/2)/c,(R-1)/a+u).
$$
Use $J=\max(u,S,R-(1-\rho)u)$, also taking the maximum with $2R-1-a S+a\rho u$ in the plane. In that case require both distances to exceed this extra threshold strictly. Put $M=\max(1,(1+S)/2)$. Use the void radii
$$
                          (B,A,A,S,2(S-R+1/2)).
$$
Thus $J\le R$ and $|zw|\ge R$. In physical units $Y<h<Z/2$, where $Z$ is the nearest exit distance at $z$ and $Y$ is the first test from the reserve rule. In particular this triple is active.

### Inner layer, $R<1$

Require
$$
 R>1/2,\qquad
 \min\big(2cu,(2-\rho)u,2R-S\big)<1 .
$$
Define
$$
 K=\begin{cases} R & R\ge 1/(2c),\\1 & R<1/(2c),\end{cases}
 \quad
 E=\max(S/2,(1-c)K,S-R+1/2).
$$
Use
$$
 J=\max\big(u,S,1/2+S-E-(1-\rho)u\big),\qquad M=\max(K,(1+S)/2).
$$
Start with $X=A$ and $T=K$. If $R<(2-\rho)u$ increase $X$ to $\max(X,P/(2(1-c)))$. If $S>2R-1$ increase $T$ to $\max(T,(S-R+1/2)/(1-c))$. Use the void radii
$$
                                (B,X,X,R,T).
$$
Here $J\le R\le M$. When $K=1$ the triangle inequality forces $S\ge1-R$. This construction also works for a triple that was inactive.

In either case $q$ really is the unique nearest outsider to $z$, and $w$ the unique nearest site to $q$, by the voids and the displayed separations. The triple is a whole component at link distance $u$, since all its exits are at least $u$ with equality excluded by distinct distances. Such components are nested or disjoint, so candidate triples are disjoint from one another and from any different active triple.

## 3. Paying for the exits

A sufficient test for a regular exit $ij$ from a triple is
$$
                    \alpha_i\le\min(D_{ij}/2,D_{ij}-p_j).          \tag{2}
$$
This suffices against a regular price at the opposite end or another demand satisfying (2). We first check it against every remaining site $j$ outside the five.

Write $D=D_{ij}$. At $z$ use $P_i=1$ and at $x,y$ use $P_i=P$. The radii give $D\ge P_i$ and
$$
            \min\left(cD,\frac{(1+a)D-a h_i}{2}\right)
                 \le D-P_i/2 ,
$$
where $h_i$ denotes the nearest distance, as in the original rule. This pays (2) whenever the first test toward $i$ is ordinary, since $h_j\le D$ and any strict final increase on an unmarked edge stops at $D/2$. A changed first test is possible only toward $x,y$ when $R<(2-\rho)u$. In the outer case this makes $P=\rho u$, so their base prices suffice by feasibility. In the inner case the enlarged $X$ gives $(1-c)D\ge P/2$ directly.

**Outer witnesses.** The last void radius is positive, at most $S$, and $2(S-R+1/2)\le(1+S)/2\le M$ since $3S-4R+1<0$. Therefore $h_w\ge2(S-R+1/2)$. The original prices on $qw$ satisfy
$$
                      p_q\le S-p_w\le S-h_w/2\le R-1/2 .
$$
This proves (2) at $zq$. At either pair endpoint the part $1/2-(1-\rho)u$ also fits by $J\ge R-(1-\rho)u$ and $R>1$. The base demand $\rho u/2$ fits by the original prices. Finally $p_q\ge h_q/2=S/2$ implies $p_w\le S/2$. This gives (2) at $w$ since $M=\max(1,(1+S)/2)$.

**Inner witnesses.** Now take the five sites as one group. The pair $q,w$ is mutual. Its closest outsider belongs to the triple and has its own nearest distance at most $u$, strictly below its distance to the pair. Thus this pair cannot form another candidate or active triple. Neither mutual endpoint can be a third point either. Both have original price $S/2$. Give $q$ exit price $S/2$ and $w$ exit price $E$. The latter is at most $1/2$. If raised above $S/2$ then $E\le(1-c)T$. Every edge from $w$ to a remaining site of length $D$ therefore pays $E$ and the opposite original price and leaves at least half the edge at the opposite end. At the original pair price, feasibility and $R>S$ give both tests as well. Each attached pair identifies its triple by its closest outsider. Two different groups cannot claim the same pair.

**The five-site minimum is exactly $r+1/2+S$.** The internal pairs $xy,qw$ with one exit at $z$ attain that value. To prove the lower bound sort the possibilities by the number of internal edges between the triple and the pair.

* **None.** The triple pays $r+1/2$. The pair costs at least $S$, internally or in exits.
* **One.** For a link $iq$ the unused $w$ must exit, so the two costs together are $|iq|+E\ge\alpha_i+S$. At $z$ use $R+E\ge1/2+S$. At $x$ and $y$ use the definition of $J$ and $\max(u,S)\ge(r+S)/2$ for the base part. For a link $iw$ use $M+S/2\ge1/2+S$. The three-site calculation finishes either case.
* **Two.** All three sites of the triple leave it. We now need only $r/2,r/2,1/2$ there. When $q$ links to $x$ or $y$, its edge pays $(r+S)/2$, and the edge at $w$ pays $(1+S)/2$. When $zq$ is used, the two edges pay at least $R+(1+S)/2\ge1/2+r/2+S$ since $r,S\le R$. The remaining exit pays at least $r/2$.

![Moving part of the shared allowance leaves exactly 0.85 on zq.](../figures/transfer.svg)

For example, on a line take $(x,y,z,q,w,j)=(.60,1.05,0,-.85,-1.65,11)$. If $zq$ is the only link between the two groups, it pays $.50$ at $z$ and $.35$ toward the $.80$ required by $q,w$. The exit at $w$ need only supply the missing $.45$. Demanding $.40$ from the short edge at $q$ would overrun it by $.05$. If $w$ also links to the triple, the last case above explains where the extra room comes from.

## 4. Larger groups and the accumulated length

At time $t$ in the scaled units, components use links of length at most $2t$. For the outer case the [original interval proof](../GUARD.md) works since every demand in the triple is at most $1/2<R/2$.

For the inner case any qualifying larger component meeting the triple contains the whole triple by nesting. The third neighbour condition at $z$ gives $2t\ge R$. Hence it also contains $q,w$. Conversely the pair cannot join any other site before joining the triple, because the closest outsider lies there. Thus no credited larger component separates any of the five sites from another. Nor can that component charge for $t<1/2$.

* If $K=1$, the third neighbour of $w$ is at distance at least one.
* If $K=R\ge1/(2c)$, a tag would have to be strictly closer than $1/(2c)$ to every site. Every member of the triple is too far from $w$. Both $q,w$ and every remaining site are too far from $z$.

All five demands are at most $1/2$. Thus on a crossing edge from $i$ to $j$ the times charged on side $i$ still lie in $[\alpha_i,\min(D_{ij}/2,D_{ij}-\alpha_j)]$, writing $\alpha$ also for the final demands on pairs. Indeed the opposite demand is either bounded by $c h_j$ or subject to a half-edge test. Times on the other side lie in the reflected interval. This keeps every tagged payment.

Finally return to physical units. For an active triple let $s_0$ be the full original allowance from [equation (2) of the reserve rule](../GUARD.md). At an outer height the original test fails at $zq$. Both $cS$ and $(aS+R-au)/2$ exceed $R-1/2$, and the two other planar tests do too by the extra planar restriction on $J$. Thus every outer height lies strictly between $Y+s_0$ and $Z/2$. Their total length can be added to $r+u_z+s_0$. To see this, take the supremum $h$ of the successful outer heights. If $p_z\le Z/2$ the new target $r+h$ suffices. If $p_z>Z/2$, the original prices alone give $r+p_z$ because $u_z=Y+p_z-Z/2$.

In particular the old allowance and all outer layers together use at most $r+\max(p_z,Z/2)$. This upper limit also holds for an inactive triple, whose starting amount is $r+p_z$. Every inner height exceeds $\max(p_z,Z/2)$. The three tests giving $2p_z<1$ in the scaled units come from the cap, the marked test toward $x$, and the original price $S/2$ at $q$. The length of these heights therefore adds in full, by the same supremum argument. All sets of heights are measurable. A finite approximation to each supremum suffices because the constructions work simultaneously. There is no assumption that the successful heights form intervals.

## 5. The importance of the tag

Here is a counterexample to keeping every untagged time as well. In either dimension take
$$
 z=(0,0),\quad x=(0,.31),\quad y=(0,.393),\quad
 q=(-.78,0),\quad w=(-.87,0),\quad j=(D,0).
$$
Use $D=2.05$ in the plane and $D=1.52$ in space, appending a zero coordinate there. The inner test passes at $h=1/2$ with $K=.78$. All five nearby sites have mutual distances below $.96$. The size-five component satisfies the untagged tests throughout $[.48,(1-c)D]$. The last site has price $cD$. Keeping that whole interval would claim
$$
       .083+.50+.09+cD+((1-c)D-.48)=D+.193 .
$$
But $xy,qw,zj$ cost $D+.173$. The excess is $.02$. The tag is essential. [Finite checks](finite.py) also show what fails if we omit the witness or neglect the change at $w$.

## 6. What is optimal here?

For a fixed partition the best sum of (1) over real exit prices satisfying all between-group inequalities is exactly the optimum of a linear relaxation. Assign a probability distribution to the internal matchings of each group. Give each external edge a nonnegative weight. At each site the external weights must sum to the probability of being left over internally. Minimize the total expected internal cost plus the weighted external cost.

Every perfect matching is feasible. To see the reverse equality with the price maximum, multiply the equations “probability left over minus external weight is zero” by the exit prices and add them to the objective. Minimizing over nonnegative external weights is finite precisely when every crossing edge covers its two prices. Minimizing over each group's distribution then gives (1). Finite linear programming duality gives equality and attainment. This is [Dantzig and Wolfe's decomposition principle](https://doi.org/10.1287/opre.8.1.101) applied to matchings. The five-site calculation evaluates (1) at specific prices. Optimizing over all such prices and determining the exact random matching constants remain separate questions.

The ingredients are Jack Edmonds's odd-set inequalities, Nakul Tiruviluamala's single-linkage triples and capped prices, the [earlier matching paper](../../v2/README.md), Manan Gupta's exit tests and the component and spatial estimates credited in [Evidence](../EVIDENCE.md). The two witness constructions and checks were developed with AI tools. [The integral](INTEGRAL.md) uses exactly the tagged variant proved here.
