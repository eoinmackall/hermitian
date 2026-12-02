Let $X$ be a smooth connected projective complex variety. For an algebraic Azumaya algebra $B$ on $X$, let $K_B=K_0^{\mathrm{top}}(\operatorname{Perf}(X,B))$, identified with the complex topological K-group of locally free right $B^{\mathrm{an}}$-modules via the topological comparison. Write $\operatorname{Hdg}(K_B)$ for the integral Hodge subgroup for the twisted Hodge structure of Hotchkiss. All ranks below are normalized twisted ranks: a right $B$-module of underlying complex rank $m$ has rank $m/\deg(B)$.

For an involution $\tau$ of the first kind on $B$ and $s\in\{+1,-1\}$, let $GW^{s,\mathrm{top}}_0(X;B,\tau)$ be the Grothendieck group of topological locally free right $B^{\mathrm{an}}$-modules with nondegenerate $s$-Hermitian forms for the duality induced by $\tau$. Let $F_s^{\mathrm{top}}:GW^{s,\mathrm{top}}_0(X;B,\tau)\to K_B$ be the forgetful homomorphism, and let $D_\tau$ be the induced duality involution on $K_B$. Put
$$
\begin{aligned}
\operatorname{ind}_H([B])&=\gcd\{\operatorname{rk}(v):v\in\operatorname{Hdg}(K_B)\},\\
\operatorname{ind}_H^{\mathrm{sd}}(B,\tau)&=\gcd\{\operatorname{rk}(v):v\in\operatorname{Hdg}(K_B),\ D_\tau(v)=v\},\\
\operatorname{ind}_{H,s}^h(B,\tau)&=\gcd\{\operatorname{rk}(F_s^{\mathrm{top}}u):u\in GW^{s,\mathrm{top}}_0(X;B,\tau),\ F_s^{\mathrm{top}}u\in\operatorname{Hdg}(K_B)\}.
\end{aligned}
$$
Write $\operatorname{ind}_H^h(B,\tau)=\operatorname{ind}_{H,+}^h(B,\tau)$. Similarly, write $\operatorname{ind}^h(B,\tau)$ for the gcd of the normalized ranks in the forgetful image of the algebraic Grothendieck--Witt group $GW_0(X;B,\tau)$ of nondegenerate Hermitian forms (sign $+1$ relative to $\tau$). All Grothendieck--Witt groups in these definitions are integral, not rationalized. A gcd denotes the nonnegative generator of the rank subgroup of $\mathbb Z$.

**Conjecture (strict Hermitian Hodge obstruction and variation of involutive refinements).** There exist a smooth connected projective complex threefold $X$, an algebraic Azumaya algebra $A$ of degree $2$ on $X$, and algebraic Azumaya algebras with orthogonal involutions $(A_0,\sigma_0)$ and $(A_1,\sigma_1)$ on $X$, such that:

1. The ordinary Brauer classes $[A]=[A_0]=[A_1]=\beta$ agree, have period exactly $2$, and have trivial image in $H^3(X^{\mathrm{an}},\mathbb Z)_{\mathrm{tors}}$. The pairs $(A_0,\sigma_0)$ and $(A_1,\sigma_1)$ represent distinct classes in the involutive Brauer group (Morita equivalence respecting the duality and involution type).
2. Their ordinary and self-dual Hodge indices satisfy
   $$
   \operatorname{ind}_H(\beta)=\operatorname{ind}_H^{\mathrm{sd}}(A_0,\sigma_0)=\operatorname{ind}_H^{\mathrm{sd}}(A_1,\sigma_1)=2.
   $$
3. Their Hermitian Hodge indices satisfy
   $$
   \begin{aligned}
   \operatorname{ind}_H^h(A_0,\sigma_0)&=2,\\
   \operatorname{ind}_H^h(A_1,\sigma_1)&=4,\\
   \operatorname{ind}_{H,-}^h(A_0,\sigma_0)&=\operatorname{ind}_{H,-}^h(A_1,\sigma_1)=2.
   \end{aligned}
   $$
   Since both $\sigma_i$ are orthogonal, sign $-1$ here is the skew-Hermitian theory giving the corresponding symplectic refinement.
4. $\deg(A_1)=4$ and $\operatorname{ind}^h(A_1,\sigma_1)=4$. In particular, every algebraic Azumaya algebra with involution in the involutive Morita class of $(A_1,\sigma_1)$ has degree divisible by $4$, and that bound is attained.
