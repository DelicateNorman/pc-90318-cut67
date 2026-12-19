# Recutting binary graph neighbourhoods: a 67-vertex bound

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90318, December 2026.

## 1. Result and inputs

**Theorem.** If a finite connected simple undirected graph of odd order $n>3$ other than a cycle admits a flat quantum Levi-Civita connection in Majid's minimal calculus over $\mathbb F_2$, then
$$
                           n\ge 67.
$$
This is a partial result on [Majid's Conjecture 4.7][ref1]. It excludes orders 63 and 65 beyond [Polikarpova's bound of 63][ref4]. We do not establish existence at any odd order.

The main new issue at degree 16 is a possible vertex $x$ in no triangle. We partition the same intersection family using **another** vertex $w$ in place of $x$ on one side. We then use the symplectic space carried by the adjacency matrix. The vertices at distance at least three would have to occupy distinct nonzero classes in a space of dimension at most two. A second count shows that such a small outer layer cannot work either.

For the cases with triangles we strengthen the five-label count, give a small weighted certificate on seven labels, and refine the missing-block and mixed-product arguments of [4]. We specify the dependence on earlier work, in particular on the computational degree bound.

**Graph tests.** By [1, Theorem 4.1 and Lemma 4.2] and the [question][refQ], any such graph has even codegree for distinct vertices, and for all oriented edges $xy,bc$ the bit
$$
 [v=y]+(1+[v=c])\big(|N(v)\cap N(y)\cap N(c)|+G_{xc}\big)
$$
is constant over $v\in N(x)\cap N(b)$, with $G$ the adjacency matrix. All linear algebra below is binary. We argue directly under these two tests.

We use the established inputs of [2, pp. 2–9, 15–17 and degree certificate] and [3, main lemma]. The graph is regular of degree $r\ge16$ divisible by four. Three distinct vertices sharing a neighbour have odd common-neighbour count (set $b=x$ in the bit test). There are no twins, since a third neighbour of a common neighbour of twins would give a triple with positive even intersection. We have $G^2=0$. For the ordinary partition defined below, $p\ge4$ and $\operatorname{rank}G\ge r+p-2$. Without a full footprint there are at least $2r+3$ distance-two vertices [3]. We only need this last input at a vertex in no triangle.

It suffices to rule out $n=63,65$ by [4]. In both cases $\operatorname{rank}G\le32$ by $G^2=0$, so $r\in\{16,20,24,28\}$.

\newpage

## 2. Changing the partition

Fix $x$, put $I=N(x)$ and form the family of nonempty columns $S_b=I\cap N(b)$ for $b\ne x$. These have even size, and two distinct indexed columns are disjoint or meet oddly by the triple rule. In particular they are distinct. Each label occurs $r-1$ times; pairs occur oddly and distinct triples evenly (subtract $x$).

Take any $w$ not adjacent to $x$, possibly $w=x$. Draw incidence from $I$ to $N(w)$, with two copies for overlapping labels. The active components give **blocks** of rows, with isolated rows as singleton blocks. Let $p$ be the number of blocks. Call all nonempty columns indexed by $N(w)$ inner and the rest exterior. For $w=x$ this is the ordinary partition and the exterior columns correspond to distance two.

**Block rules.** In each active component the incidence matrix $C$ is square of odd size at least three with even margins and
$$
                   CC^t=C^t C=I_{\rm mat}+J.                 \tag{1}
$$
Here $J$ is all ones. This is the two-neighbourhood calculation of [2]: in the full incidence matrix all margins are even by codegrees; using $c=w$ in the bit test shows rows of identity plus the row Gram matrix agree along a component. Their diagonal entries are one. Reverse the roles for the columns. Odd sizes and equal dimensions follow by parity and rank. Thus $p$ is even.

Each exterior column meets each block in zero or an odd number of labels. Indeed for its projection $z$ to an active block, $C^t z$ indicates nonempty intersections. At a label in $z$, $CC^tz$ is zero by even row weight, giving $1+|z|=0$ by (1). No projection on an active block can equal the entire block, as it would contain an inner column. These arguments need no equality $x=w$.

The set of blocks touched by an exterior column is its footprint; it is nonempty and even. Counts of columns touching one, two, or three prescribed distinct blocks have respective parities odd, odd, even by summing label counts. In particular for $p\ge4$ some exterior column misses any given two blocks: count on a third by inclusion-exclusion. Thus a full footprint requires at least three active blocks, since otherwise a column missing those blocks would be contained in the full one.

For a single block with indicator $u$, take the matrix $W$ of exterior columns touching it. As in [3, p. 3],
$$
 WW^t=I_{\rm mat}+u\mathbf1^t+\mathbf1u^t,\qquad
 \#W\ge r-1,\qquad \#W\equiv r-1\pmod 4,                       \tag{2}
$$
where $\#W$ denotes width. Sum triple counts over the block for the Gram formula (repeated indices use pair or single counts); inner columns pair evenly with $u$. The right side has kernel spanned by $u,\mathbf1$ and $W^tu=\mathbf1$, giving rank $r-1$ for $W$. For the congruence count odd hits on $k$ labels modulo four by singles minus twice pairs: $k(r-1)-2\binom k2=k(r-k)$, as required for odd $k$.

\newpage

## 3. More expensive small blocks

**Sizes three and five.** In either case at least $3r-9$ exterior columns must touch the block. At size three the inner columns are the three pairs, so each exterior hit is a singleton and the claim follows. For five labels the all-four-set case likewise allows only singleton hits and gives $5(r-5)$. Otherwise the inner family is the four pairs through a centre and the four leaves as one set [2, p. 20]. Indeed the inner pairs must intersect, and each four-set must omit a common point of all pairs. Distinctness and the count five force this star.

The non-singleton exterior projections in the star case are triples of leaves. Group them by the omitted leaf, with $T$ columns in total. Each group size is odd by triple parity including the inner leaf set. As in [3, p. 12], the parts of these columns **off** the block have Gram matrix with identity diagonal blocks and all-ones off-diagonal blocks. Two different triples already share two leaves and identical ones share three. The kernel consists of group constants summing to zero, hence $T-3\le r-5$.

We exclude equality. At equality these off-block vectors span the whole $(r-5)$-space. Within any one group their sum pairs to one with **every** such vector, by the Gram matrix and odd group size. Thus the sum equals $\mathbf1$ since all off-block vectors have odd weight. A column taking just one leaf would have off-block part of odd weight orthogonal to a whole group (choose a group including that leaf in its triples). This contradicts the sum. Yet singleton leaf hits are necessary: $4(r-3)>3(r-2)$ leaf incidences are needed. Hence $T\le r-4$ by parity, and the width is at least
$$
                 r-5+4(r-3)-2(r-4)=3r-9.
$$

**Seven labels at degree 20.** At least 35 exterior columns touch the block. Here is the full finite test, supplied as seven.py. Generate seven-element subsets of the 63 nonempty even subsets of seven labels, extending in increasing mask order and keeping only odd intersections with all previous choices. This covers (1). For each family let $d_i$ be its row weights, $a_i$ the counts of pairs on label $i$, $t$ the number of pairs. Assign costs $u_i$ as follows:

- For $t=6$ use 5 at $a_i=6$, otherwise 1.
- For $t=3$ use $7,3,1$ for $a_i=3,1,0$ respectively.
- For $t=2$ use $7,3,1$ for $a_i=2,1,0$ respectively.
- Otherwise use $[d_i=6]$.

Test every odd subset meeting each inner column oddly or not at all. Its cost is at most the cap below. The counts and total demand $\sum_i(19-d_i)u_i$ are:

$$
\begin{array}{c|r|r|r}
\text{inner sizes}&\text{families}&\text{demand}&\text{cap}\\\hline
2^6,6&7&167&5\\
2^3,4^4&140&291&9\\
2^2,4^4,6&105&253&7\\
4^4,6^3&35&39&1\\
6^7&1&91&1
\end{array}
$$

Exponents denote multiplicities. Demand exceeds 31 times cap in every case; (2) rounds the width up to at least 35.

\newpage

## 4. Few columns missing a block

Assume $p\ge4$. We recall and sharpen [4, §§4,6]. Let $M$ be the $m$ exterior columns missing block $A$ of indicator $u$. Let $D$ have all-ones diagonal blocks and zero elsewhere. Subtracting the inner Gram (1) and (2) from $J$, the row Gram of the whole family, gives
$$
 MM^t=J+D+u\mathbf1^t+\mathbf1u^t.
$$
It is zero on $A$ and indicates different blocks elsewhere. Its rank is $p-2$ by collapsing repeats. Also $M\mathbf1=0$.

On any other active block $B$, the restriction of $M$ to $B$ has rank $s\ge3$. Its column span contains $\mathbf1_B$ by this formula, but each nonzero projection is odd and not full, so expressing the odd vector $\mathbf1_B$ in a column basis needs at least three terms. Modulo constants on $B$, the restriction has rank $s-1$, whereas the image of $MM^t$ restricts to constants. Thus
$$
 \operatorname{rank}M\ge p-2+s-1,\qquad
 m\ge2\operatorname{rank}M-(p-2)\ge p+2s-4\ge p+2.               \tag{3}
$$
The middle bound is the product rank inequality.

**Rigidity for $m\le p+3$.** Then $s=3$, $\operatorname{rank}M=p$. Projection of $\operatorname{im}M$ onto $B$ modulo constants has kernel exactly $\operatorname{im}(MM^t)$ by dimensions. A column of $M$ misses $B$ exactly when in this kernel, since a full projection is forbidden. Thus there cannot be two other active blocks: they would be touched by exactly the same columns of $M$. Their joint touch count in $M$ would be even, contrary to the cross block of $MM^t$ (sum its entries over those two odd blocks).

**Six blocks.** Suppose $p=6$ with only $A,B$ active, and $m\le9$. We use the argument in [4, §6] allowing the block sizes to vary. The three independent nonzero projections on $B$ sum to $\mathbf1_B$, so no other nonzero type occurs: that sum is the only remaining odd vector in their span. Group columns by these three types and separately keep pure columns supported on the four singleton labels $P$. Each type occurs positively and evenly, by $M\mathbf1=0$. In each type the singleton parts sum to $\mathbf1_P$ by the $B,P$ entries of $MM^t$. The pure columns therefore also sum to $\mathbf1_P$.

\newpage

At least one type has just two columns. Their odd singleton parts are complementary: $\{e\}$ and $P\setminus\{e\}$. Every pure pair must contain $e$ or meet the latter in two labels. Therefore the pure columns are either $P$ alone or the three pairs through $e$, by their sum and the prohibition on even positive intersections.

In the three-pair case a column hitting $A$ and containing $e$ cannot take any other singleton. In the pure-$P$ case it takes one or three singletons. Taking three would force it to miss $B$ by even footprint and to meet the column with singleton part $P\setminus\{e\}$ in two labels. Thus in both cases it takes only $e$ among singletons and misses $B$. Its projection on $A$ is odd, and all these projections are pairwise orthogonal since the columns already share $e$. Comparing with the $r-1$ occurrences of $e$ gives
$$
                          r-1-m\le |A|.                        \tag{4}
$$

## 5. Four blocks

For a pair of blocks of sizes $a,b$, collect the $h$ columns hitting just them and write their two restrictions as $Y,Z$. We have $YZ^t=J$ even if there are full footprints. Indeed the full columns contribute zero cross Gram by (2) on a third block; no other columns meeting that third block touch both of the first two. The total cross Gram is $J$ by pair parity. If both blocks are active each restriction has rank at least three by the odd non-full projection argument in §4, hence
$$
                           h\ge 3+3-1=5.                       \tag{5}
$$
Thus with four active blocks at least 15 columns miss any particular block.

Now suppose **no** footprint is full. Then $YY^t=I_a$, $ZZ^t=I_b$ by (2) on the opposite member of the pair. The stacked row rank is $a+b-1$, since both spaces contain the all-ones row (odd column projections) and their intersection has dimension at most one by $YZ^t=J$ and invertibility of the individual Gram matrices. Summing $h\ge a+b-1$ over pairs gives at least $3r-6$ exterior columns. This also applies to a changed partition.

For two active blocks take all products $(\mathbf1+y_i)(\mathbf1+z_j)$ entry by entry for rows of $Y,Z$, as in [4, §5]. These products are orthogonal to the stacked rows: against $y_k$ the terms are $1,[i=k],1,[i=k]$ by mixed triple parity when $i\ne k$ and pair parity otherwise. No full columns occur, so mixed triples across this pair can only occur here. The argument for $z_k$ is the same.

\newpage

The matrix of products has columns $u_l\otimes v_l$ where $u_l,v_l$ are the complements of the two column projections. Neither vanishes. Their separate spans have dimensions $a-1,b-1$, since the first matrix is $(I_a+J)Y$ and similarly for the second. The tensor span has dimension at least $\max(a-1,b-1)$ by selecting independent factors on one side and using dual functionals. This adds at least that much to $a+b-1$ as a lower bound on $h$.

**Strict improvement for $a=b=7$.** Equality of the tensor rank with six would give six basis tensors with independent first factors. Their second factors would span the other six-space, since every tensor is in their span and has nonzero first factor. Hence the basis tensors are diagonal units in suitable bases. The only nonzero simple tensors in their span are those six units: diagonal rank one allows just one nonzero entry. No repetitions are possible, since over the binary field the tensor determines both factors and these determine the entire column. Yet $h\ge13$. The added dimension is therefore at least seven.

In particular with four blocks, exactly two active and $r=16$, there is no full footprint. The active sizes sum to 14. Either the larger is at least nine or both are seven. Thus the number of exterior columns is at least $3r-6+7=49$.

## 6. Choosing the ordinary neighbourhood

Choose $x$ with an even number of incident edges lying in triangles by handshaking in this edge subgraph and odd order [4, §2]. These incidences count the labels of active blocks for $w=x$. Thus the number of active blocks is even. Here $d\le n-r-1$ is the exterior count.

**Degrees 24, 28.** A full footprint must occur: otherwise, averaging the widths for odd unions of blocks gives $d/2\ge r-1$ (or use [3]). For the averaging, a nonempty proper even footprint pairs oddly half the time by toggling one inside and one outside, and (2) holds for odd unions too. This contradicts $d\le64-r$. So at least four active blocks occur. Sizes three and five are too expensive by §3. This leaves only four sevens at degree 28. But (5) and (2) require $d\ge15+27>36$.

**Degree 20.** Here $d\le44$. All singletons are impossible by the rank bound in §1. Sizes three and five are impossible by §3, so exactly two blocks are active. Four blocks are excluded by $3r-6>44$, as no footprint is full. Hence $p=6$ or $8$ and one active block $A$ has size seven. At least 35 columns touch it by §3, so $m\le9$. This excludes $p=8$ by (3); at $p=6$ equation (4) would give $10\le7$.

\newpage

**Degree 16 with active blocks.** Now $d\le48$. For $p=4$ and two active blocks §5 already contradicts this bound. With four active blocks one has size three, requiring $39+15>48$ by §§3,5.

For $p\ge6$ with at least two active blocks, one has size three or five. At least 39 columns touch it, so $m\le9$. By (3) and rigidity, $p=6$ with exactly two active blocks. Then (4) gives $6\le5$, again impossible.

## 7. The neighbourhood with no triangles

The remaining ordinary neighbourhood has $r=p=16$ and $I$ independent. Write $D$ now for the distance-two vertices, $H$ for all those farther away. Here all nonempty columns are indexed by $D$. No full footprint occurs, so [3] gives
$$
          35\le d=|D|\le48,\qquad |H|=n-17-d\le13.             \tag{6}
$$
For $w\in D\cup H$ make the changed partition of §2 and put $g(w)=|N(w)\cap D|$. Its active blocks use exactly $g(w)$ labels by (1); its exterior count is $d-g(w)$.

If at least two blocks are active then each has size at least seven. Otherwise $g(w)\ge6$, and the small block needs 39 hits. There are at least four blocks here if a small one occurs and $g(w)<16$: two active and at least one singleton require at least four by parity. Then at least six columns miss it by (3), giving $d\ge6+39+6>48$. For $g(w)=16$ even the 39 hits alone are too many. Thus multiple active blocks require $g(w)=14$ or $16$. For 14 there are two sevens and two singleton blocks, so at least $3r-6=42$ exterior columns by §5, again too many.

**Two blocks cannot occur in a changed partition.** We give a parity argument independent of the ordinary two-block exclusion. Suppose there are two, and let $u$ indicate one of them on $I$. Every inner column pairs evenly with $u$; every exterior column pairs oddly. Thus for $b\in D$
$$
           [b\in N(w)]=1+u^t S_b .
$$
Write $a_v$ for column $v$ of $G$. The vector
$$
                  a_w+\sum_{i\in I}u_i a_i
$$
is one throughout $D$ and at $x$, but may have entries on $I,H$ unless $w$ has no neighbours there.

If one block is a singleton ($g(w)=15$), all exterior columns take that label, so $d=15+15=30$, contrary to (6). Therefore $g(w)=16$ and the vector is exactly the indicator of $D\cup\{x\}$. Since $G^2=0$, pairing with $a_b$ for $b\in D$ gives $g(b)$ even. But $g(b)\le16-|S_b|\le14$ and a positive even value would require multiple active blocks, already impossible below 16. So all $g(b)=0$. This is impossible by counting edges from $D$ to $H$: there would be $16d-16\cdot15\ge320$ such edges but capacity at most $16\cdot13=208$.

\newpage

## 8. A symplectic quotient and the last layer

We have proved that $g(w)$ for $w\in D\cup H$ is either zero or odd and at most 13. In particular if $H$ were empty then every $b\in D$ would have $g(b)=16-|S_b|$, positive even by no twins. Thus $H$ is nonempty. For $w\in H$,
$$
              g(w)\ge16-(|H|-1)\ge4,
$$
since no neighbour is in $I$ or at $x$. There is exactly one active block $R_w$, of odd size between 5 and 13.

On $V=\operatorname{im}G$ define the nondegenerate alternating pairing
$$
                   \langle Gs,Gt\rangle=s^tGt .
$$
Symmetry gives well-definedness, the zero diagonal gives alternation, and pairing to zero with every $Gt$ forces $Gs=0$. In particular $\langle a_i,a_j\rangle=G_{ij}$. The subspace $U$ spanned by $a_i$ for $i\in I$ is isotropic since $I$ is independent. Its dimension is 15: the columns sum to zero by $G^2=0$, and if $\sum c_i a_i=0$ then summing against each coordinatewise product $a_j a_k$ for distinct $j,k\in I$ gives $\sum_{i\ne j,k} c_i=0$ by the triple rule (all share $x$) and even codegrees. This forces all $c_i$ equal.

Each $a_w$ for $w\in H$ belongs to $U^\perp$. Thus it gives a class in
$$
              U^\perp/U,\qquad \dim(U^\perp/U)
                    =\operatorname{rank}G-30\le2.
$$
We show these classes are nonzero and distinct. Define the linear test $L$ on vectors $v$ by off-diagonal entries indexed by $i,j\in I$:
$$
                 L(v)_{ij}=\sum_b v_b G_{ib}G_{jb},\qquad i\ne j .
$$
By (1), $L(a_w)$ is the adjacency of a clique on $R_w$ with isolated vertices elsewhere. Set $a_*=0$, $R_*=\varnothing$ to include the comparison with zero.

If $a_w+a_z=\sum_{i\in I}c_i a_i$ with $z\in H\cup\{*\}$, the $x$ coordinate forces $\sum c_i=0$. Thus $L(a_w)+L(a_z)$ has entries $c_i+c_j$, by the same triple calculation. Its edge sum on each triangle of labels is zero.

\newpage

But the triangles of labels with odd edge sum for the clique on $R$ are precisely those with at least two labels in $R$. They determine $R$ for the sizes under consideration. A pair inside $R$ belongs only to odd triangles. A pair with at least one label outside $R$ can be completed to an even triangle using another outside label, since the complement has size at least three. Thus one recovers the pairs inside $R$, and their union is $R$, also for the empty set.

Consequently $R_w=R_z$, excluding $z=*$. Now every $c_i+c_j$ vanishes, so $a_w=a_z$. There are no twins, giving $w=z$.

This proves the claim on classes. A binary space of dimension at most two has at most three nonzero elements. Therefore $|H|\le3$, giving $g(w)\ge14$ for every $w\in H$, contrary to the bound 13. This finishes the proof.

**Checks and limits.** Along with the exact seven-label test we provide finite controls on the projection ranks, recovery from triangle sums and changed partitions. The argument uses no classification of the graphs at orders 63 or 65 by computer. In particular the quotient dimension bound is specific to this order range and this independent neighbourhood. The theorem does not produce a graph at order 67.

## References and dependencies

[Q] X. Zhang and Z. Cui, [PC-90318, issue #3002][refQ]. The graph tests are the target.

[1] S. Majid, [Quantum Riemannian geometries on graphs over $\mathbb F_2$][ref1], Theorem 4.1, Lemma 4.2, Proposition 4.4, Conjecture 4.7.

[2] X. Zhang and Z. Cui, [Flat binary graph geometries beyond degree eight][ref2], first paper and degree certificate in [#3122](https://github.com/OpenRSI-Foundation/physics-commons/issues/3122). This includes the block arguments from the [formal project](https://doi.org/10.5281/zenodo.24733435) as rederived there.

[3] X. Zhang and Z. Cui, [Parity cuts and the 53-vertex bound][ref3], supplement to #3122. We use the no-full-footprint width bound and strengthen the five-label estimate.

[4] N. Polikarpova, [A lower bound of 63 vertices for odd-order counterexamples to Majid's flat graph conjecture][ref4], [#3250](https://github.com/OpenRSI-Foundation/physics-commons/issues/3250). In particular the even selection, missing-block rank bound, mixed products and six-block argument are from this work.

[refQ]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3002
[ref1]: https://arxiv.org/pdf/2611.39915v1
[ref2]: https://github.com/DelicateNorman/pc-90318/tree/f46c295248a76f7a31fe349a380bed0426df63a0
[ref3]: https://github.com/DelicateNorman/pc-90318/blob/f46c295248a76f7a31fe349a380bed0426df63a0/bounds/proof.pdf
[ref4]: https://github.com/polioyster-ux/PC-90318/blob/b169a8b9c88f314e7596165b5b30b1bc0eeab9aa/Article.tex
