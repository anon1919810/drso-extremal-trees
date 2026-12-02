# A counterexample without enumeration

Write $W=\mathrm{DRSO}$ and $R=q/W$. Attach 24 neighbors to one root, and hang two paths of length two from each neighbor. The resulting tree $T$ has 121 vertices and
$$
W(T)=3\sqrt{4097}+8\sqrt{97}+24\sqrt{17}<375.
$$
Indeed the three square roots are strictly less than 65, 10 and $25/6$, respectively. The star with 24 leaves has $q=25$ (the vector with center entry 24 and leaf entries 1 has eigenvalue 25). Extending its vector by zeros and using $x^\top Q x=\sum_{uv}(x_u+x_v)^2$ proves $q(T)\ge25$. Thus $R(T)>1/15$.

For a spider $S$ of the same order with center degree $k$, its $k$ center edges each cost at least $k/2$, and every other edge costs at least $\sqrt 2$. Also $q(S)\le k+2$: for the unsigned incidence matrix $B$, $BB^\top=Q$ and the row sums of $B^\top B$ are the endpoint degree sums. This includes the path ($k=2$). Hence
$$
W(S)-15q(S)\ \ge\ k^2/2+7(120-k)/5-15(k+2)
=\tfrac12(k-82/5)^2+88/25>0 .
$$
Every spider, regardless of how its leg lengths are chosen, loses to $T$.

## Failure at every sufficiently large order

Every $n$-vertex spider satisfies $q\le 2k$ and $W\ge\max(n-1,k^2/2)$. Thus $R\le\sqrt{8/(n-1)}$.

For sufficiently large $n$, set $t=\lfloor(n-1)^{1/5}\rfloor$. Give the root $t^3$ children, each having $t-1$ leaves. The tree has $1+t^4$ vertices. Extend one leaf by a path until the order is exactly $n$. The root degree gives $q\ge t^3$. The $t^3$ root edges each cost $O(t^2)$, the $O(t^4)$ second-layer edges each cost $O(t)$, and the appended path costs $O(n)$. Therefore $W=O(n)$ and $R=\Omega(n^{-2/5})$. This eventually exceeds the uniform spider upper bound for every $n$.
