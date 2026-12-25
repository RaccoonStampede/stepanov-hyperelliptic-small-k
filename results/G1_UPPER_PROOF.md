# Upper half $m/2<K<m$: evaluation for Paper 2 v4

CANDIDATE. Not locked. This note records what closed by hand and what did not.

Standing notation is that of Paper 2 v3. Type O means
$\sigma R(x,x+u)+S(x,x+u)\equiv0\pmod{u^m}$ in $\FF(x)[[u]]$, with
$\sigma=\sqrt{f(x+u)/f(x)}$ and $\sigma_0=1$. A right-kernel vector of $W(f;m,J,K)$ gives a type O pair with $\deg_x R<J$, $\deg_x S<J$, $\deg_t R<K$, $\deg_t S<K$.

The range treated here is $m/2<K<m$. Write $s=2K-m$, so $s\ge1$, and write
$\mu_0=\lceil(m-1)/2\rceil$.

## Verdict

| Item | Verdict |
|---|---|
| Vanishing cap $2K-m-1$ at the point corresponding to $t=0$ | Proved below, once the leading system at $x=\infty$ is the binomial Hankel system. |
| Determinant of that cap matrix | Proved by the Desnanot–Jacobi recurrence. Its odd prime factors are at most $d+2K-2$. |
| Leading binomial coefficients $\binom{d/2}{n}$, $n<m$ | Nonzero for $\operatorname{char}=0$ or $p>d+2m-4$. Not guaranteed by $p>d+2K-2$ alone when $m$ is large. |
| Bounded-$J$ sub-range | Proved below, with an explicit threshold $J\le B(d,m,K)$, under $\operatorname{char}=0$ or $p>d+2m-4$, and only when $s\le\mu_0$. |
| All $J\le m$ | Not proved. When $s>\mu_0$ the degree count gives no positive lower bound. When $s\le\mu_0$ but $B<m$, the range $B<J\le m$ is not covered. |
| Arbitrary $J$ | False as a full-column-rank statement. If $2K>m$, then $\gen(g,m,J,K)\sim mJ$ and $2JK\sim 2KJ$, so $\gen<2JK$ for large $J$, and $\rank W\le\gen<2JK$. |
| $\mathbb F_5$ examples of Notes 4 and 5 | Real rank drops, but both have $J>m$, and the same ranks occur at $p=7,11,101$. They do not show that $p>m$ fails for $J\le m$. |

No full Theorem 5.5 for all $J\le m$ is claimed.

## 1. Reduction when $R$ is divisible by a high power of $u$

Let $a=\ord_u R(x,x+u)$. If $R\not\equiv0$, then $a\le K-1$.

If $a\ge s=2K-m$, then $u^a$ divides $R(x,x+u)$. Since $\sigma$ is a unit and $S(x,x+u)\equiv-\sigma R(x,x+u)\pmod{u^m}$, and $a<m$, the same power $u^a$ divides $S(x,x+u)$. Dividing both by $u^a$ gives a type O pair for order $m-a$, with $t$-degrees less than $K-a$. The inequality $2(K-a)\le m-a$ is exactly $a\ge 2K-m$. Theorem 5.4 (the sub-range $2K\le m$) then gives that the reduced pair is zero, hence $R=S=0$. It needs $\operatorname{char}=0$ or $p>m-a$, which follows from $p>m$.

So a nonzero type O pair in the upper half must have $a\le s-1=2K-m-1$.

## 2. Blow-up order at a root

Let $\alpha$ be a root of $f$. The squared congruence
\[
G(x,u)=f(x)S(x,x+u)^2-f(x+u)R(x,x+u)^2
\]
is divisible by $u^m$. Substitute $x=\alpha+X$, $u=zX$, and let $M$ be the $X$-order of $R(\alpha+X,\alpha+X+zX)$, and $M_S$ the $X$-order of the corresponding expression for $S$.

The leading analysis of Theorem 5.4 applies without the hypothesis $2K\le m$:
- if $M\ne M_S$, the lowest $X$-power has nonzero coefficient, so $1+2\min(M,M_S)\ge m$;
- if $M=M_S$, the candidate leading coefficient is $f'(\alpha)\bigl(Q^2-(1+z)P^2\bigr)$. This is not identically zero: $Q^2=(1+z)P^2$ with $P,Q$ not both zero would make $1+z$ a square in the fraction field, which it is not.

Hence $\min(M,M_S)\ge\mu_0$, and therefore $M\ge\mu_0$.

Expanding in $u$,
\[
R(\alpha+X,\alpha+X+zX)=\sum_i R_i(\alpha+X)\,z^i X^i.
\]
Thus $(x-\alpha)^{\max(M-i,0)}$ divides $R_i(x)$. In particular
\[
v_\alpha(R_i)\ge\max(\mu_0-i,0).
\]
Summing over the $d$ distinct roots, if $R_i\not\equiv0$,
\[
\deg R_i\ge d\max(\mu_0-i,0).
\]

## 3. Weighted degree

Write $R(x,x+u)=\sum_{i=0}^{K-1}R_i(x)u^i$ and
\[
D=\max_i(\deg R_i+i).
\]
Let $a$ be the least index with $R_a\not\equiv0$. From Section 1, if the pair is nonzero then $a\le s-1$.

If $a\le\mu_0-1$, then $\deg R_a\ge d(\mu_0-a)$, so
\[
D\ge d(\mu_0-a)+a=d\mu_0-a(d-1).
\]
If also $s\le\mu_0$, then $a\le s-1\le\mu_0-1$, and the smallest lower bound occurs at the largest admissible $a=s-1$:
\[
D\ge d\mu_0-(s-1)(d-1).
\]

If $s>\mu_0$, then $a$ may be at least $\mu_0$, and then $R_a$ need not vanish at the roots. The bound $D\ge a$ remains, but it is too weak for the next step.

## 4. Leading system at $x=\infty$

The coefficients of $\sigma$ satisfy
\[
c_n(x)=\binom{d/2}{n}x^{-n}+O(x^{-n-1}),
\]
provided $\binom{d/2}{n}\ne0$ in $\FF$. Since
\[
\binom{d/2}{n}=\frac{\prod_{j=0}^{n-1}(d-2j)}{2^n n!},
\]
the numerator is a product of odd integers whose absolute values are at most $\max(d,2n-d)\le\max(d,2m-4-d)$ for $n<m$. If $p>d+2m-4$ and $p>m$, none of these factors and none of the factorials $n!$ is divisible by $p$. Also $d+2m-4\ge d+2K-2$ because $K\le m-1$.

The bound $p>d+2K-2$ is not enough for this leading identification. For example, $d=3$, $m=12$, $K=7$, $n=11$, $p=17$: here $d+2K-2=15<17$, but $\binom{3/2}{11}$ vanishes modulo $17$, and for $f=x^3+1$ the valuation of $c_{11}$ at infinity is $-23$, not $-11$. On the checked cells of this kind the rank of $W$ was still full for $J\le m$. The hand argument below does not cover those primes.

Type O and $\deg_u S<K$ give
\[
\sum_{i=0}^{K-1}c_{n-i}(x)R_i(x)=0\qquad(K\le n\le m-1).
\]
Let $v_i$ be the coefficient of $x^{D-i}$ in $R_i$, or $0$ if $\deg R_i+i<D$. Under the leading-coefficient hypothesis, the coefficient of $x^D$ in the cleared equation gives
\[
\sum_{i=0}^{K-1}\binom{d/2}{n-i}v_i=0\qquad(K\le n\le m-1).
\]
The vector $(v_i)$ is nonzero by definition of $D$.

## 5. The $x$-degree and the point $z=-1$

Let $\Phi(z)=\sum_{i=0}^{K-1}v_i z^i$. The weighted-degree-$D$ part of $R(x,x+u)$ is $x^D\Phi(u/x)$. Since $u=t-x$,
\[
x^D\Phi(t/x-1).
\]
If $(z+1)^q\mid\Phi(z)$, this homogeneous polynomial is divisible by $t^q$ and its $x$-degree is $D-q$. Lower weighted-degree terms have smaller total degree, and the change of variables $(x,u)\mapsto(x,t)$ preserves total degree. Therefore
\[
\deg_x R\ge D-q,\qquad q=\ord_{z=-1}\Phi(z).
\]
If $\deg_x R\le J-1$ and the cap $q\le s-1$ holds, then
\[
J-1\ge\deg_x R\ge D-(s-1).
\]

## 6. The cap

The conditions on $\Phi$ say that the coefficients of $z^K,\dots,z^{m-1}$ in $(1+z)^{d/2}\Phi(z)$ vanish.

Suppose $q\ge s=2K-m$. Write $\Phi(z)=(1+z)^s\Phi_1(z)$. Then $\deg\Phi_1\le K-1-s=m-K-1$, and the coefficients of $z^K,\dots,z^{m-1}$ in $(1+z)^{d/2+s}\Phi_1(z)$ vanish.

Let $N=m-K$ and $\beta=d/2+s=d/2+2K-m$. The matrix of these conditions is
\[
A_{a,j}=\binom{\beta}{K+a-j},\qquad 0\le a,j\le N-1.
\]
It is $N\times N$, because $\deg\Phi_1\le N-1$ and there are $N$ conditions.

### Determinant formula

Let $D(N,K;\beta)=\det\bigl(\binom{\beta}{K+a-j}\bigr)_{0\le a,j<N}$. Set $D(0,K)=1$, $D(N,0)=1$, and $D(N,K)=0$ for $K<0$. The last two are the actual values: for $K=0$ the matrix is triangular with diagonal $1$, and for $K<0$ the first row is zero.

Desnanot–Jacobi / Dodgson condensation gives, for $N\ge2$,
\[
D(N,K)\,D(N-2,K)=D(N-1,K)^2-D(N-1,K-1)\,D(N-1,K+1).
\]
The four minors are again matrices of the same family: the northwest and southeast minors are $D(N-1,K)$, the northeast minor is $D(N-1,K-1)$, the southwest minor is $D(N-1,K+1)$, and the inner minor is $D(N-2,K)$.

Define
\[
e(N,K,t)=\min(N,K,N+t,K-t)
\]
for $-(N-1)\le t\le K-1$, and $e=0$ outside that range, and
\[
P(N,K)=\Biggl(\prod_{i=0}^{N-1}\frac{i!}{(K+i)!}\Biggr)\prod_{t=-(N-1)}^{K-1}(\beta-t)^{e(N,K,t)}
\]
for $N\ge1$, $K\ge1$, with the same boundary values as $D$.

The exponent has the simpler form
\[
e(N,K,t)=\begin{cases}
\min(N+t,K),& t\le0,\\
\min(N,K-t),& t\ge0,
\end{cases}
\]
inside the range. Comparing $N$ with $N-1$ gives
\[
e(N,K,t)-e(N-1,K,t)=
\begin{cases}
1,& 1-N\le t\le K-N,\\
0,& \text{otherwise}.
\end{cases}
\]
The constant ratio is $(N-1)!/(K+N-1)!$, which equals $1/\prod_{j=0}^{K-1}(N+j)$. Hence
\[
\frac{P(N,K)}{P(N-1,K)}=\frac{\prod_{j=0}^{K-1}(\beta+N-K+j)}{\prod_{j=0}^{K-1}(N+j)}.
\]
Likewise,
\[
\frac{P(M,K-1)P(M,K+1)}{P(M,K)^2}=\frac{K}{M+K}\cdot\frac{\beta-K}{\beta+M-K},
\]
because the exponent of $\beta-t$ in the left side is $1$ at $t=K$, $-1$ at $t=K-M$, and $0$ otherwise, while the constants telescope:
\[
\prod_{i=0}^{M-1}\frac{K+i}{K+i+1}=\frac{K}{K+M}.
\]
Therefore
\[
1-\frac{P(M,K-1)P(M,K+1)}{P(M,K)^2}=\frac{M(\beta+M)}{(M+K)(\beta+M-K)},
\]
and $P$ satisfies the same condensation relation as $D$. The base cases $N=1$ agree: $D(1,K)=\binom{\beta}{K}=P(1,K)$. By induction on $N$, $D(N,K)=P(N,K)$ in $\mathbb Q(\beta)$.

### Prime factors

Specialize $\beta=d/2+2K-m$. Then
\[
\beta-t=\frac{d+2j}{2},\qquad j=K-(m-K)-t=2K-m-t.
\]
As $t$ runs from $-(N-1)$ to $K-1$, $j$ runs from $1-N$ to $K-1$. The denominator of $P$ is a product of factorials $(K+i)!$ with $K+i\le m-1$, divided by smaller factorials, and powers of $2$ from the halves. So an odd prime $p>m$ does not divide the denominator.

For $j\ge0$, $|d+2j|\le d+2K-2$.
For $j<0$, $|d+2j|\le\max\bigl(d,\,2|j|-d\bigr)$ and $|j|\le N-1=m-K-1$. In the upper half $m\le 2K-1$, so
\[
2(m-K-1)-d\le 2K-4-d\le d+2K-2.
\]
Thus every odd prime factor of the numerator is at most $d+2K-2$. If $\operatorname{char}\FF=0$ or $p>d+2K-2$, the specialized determinant is nonzero.

Hence no nonzero $\Phi$ in the leading kernel vanishes to order $s=2K-m$ at $z=-1$:
\[
\ord_{z=-1}\Phi\le 2K-m-1.
\]
This uses the cap matrix, not the rank of the rectangular leading matrix. Extra kernel vectors, if the leading rank dropped, would still produce a nonzero $\Phi_1$ in the kernel of the cap matrix if they vanished to order $s$.

## 7. Bounded-$J$ theorem

**Theorem.** Let $f$ be squarefree of odd degree $d=2g+1$, and let $m/2<K<m$. Let $s=2K-m$ and $\mu_0=\lceil(m-1)/2\rceil$. Assume $s\le\mu_0$, and assume $\operatorname{char}\FF=0$ or $p>d+2m-4$. Put
\[
B(d,m,K)=d\bigl(\mu_0-s+1\bigr)=d\bigl(\mu_0-2K+m+1\bigr).
\]
If $1\le J\le B(d,m,K)$ and $(R,S)$ is of type O with $\deg_t R<K$, $\deg_t S<K$ and $\deg_x R<J$, then $R=S=0$. Consequently $\rank W(f;m,J,K)=2JK$ for $1\le J\le B(d,m,K)$.

**Proof.** If $R=0$, type O gives $S\equiv0\pmod{u^m}$ and $\deg_u S<K<m$, so $S=0$. Assume $R\ne0$. Let $a=\ord_u R(x,x+u)$. If $a\ge s$, Section 1 gives $R=S=0$. So $a\le s-1$. Since $s\le\mu_0$, Section 3 gives $D\ge d\mu_0-(s-1)(d-1)$. Section 6 gives $q\le s-1$, so
\[
\deg_x R\ge D-(s-1)\ge d\mu_0-(s-1)(d-1)-(s-1)=d(\mu_0-s+1)=B.
\]
If $J\le B$, then $\deg_x R<J\le B\le\deg_x R$, a contradiction. Hence $R=S=0$.

The hypothesis $p>d+2m-4$ is used so that the leading coefficients at infinity are the binomials $\binom{d/2}{n}$. The cap determinant itself is already nonzero for $p>d+2K-2$.

**Scope.** The case $J=1$ is already covered for every $K$ by Lemma 4.1, in characteristic not $2$. The new content is $2\le J\le B$ when $B\ge2$.

On $d\in\{3,5,7\}$ and $m\in\{3,\dots,11\}$, the inequality $s\le\mu_0$ and $B\ge m$ hold for $33$ of the $75$ upper-half triples $(d,m,K)$. In $30$ of the $75$, $s>\mu_0$ and this count gives no positive lower bound on $\deg_x R$. The remaining cases have $s\le\mu_0$ but $B<m$, so only $J\le B<m$ is covered.

Examples:
- $d=3$, $m=3$, $K=2$: $\mu_0=1$, $s=1$, $B=3=m$. This covers $J\le3$.
- $d=3$, $m=4$, $K=3$: $\mu_0=2$, $s=2$, $B=3<m=4$. This covers $J\le3$, not $J=4$.
- $d=3$, $m=5$, $K=4$: $s=3>\mu_0=2$. Not covered, except $J=1$ by Lemma 4.1.

## 8. What remains open

For $J\le m$ and $m/2<K<m$, the cases not listed in the bounded-$J$ theorem are open by hand. The obstruction is that $\deg_x R<J$ does not contradict a lower bound on $\deg_x R$ once $J$ exceeds that bound, and the bound itself disappears when the $u$-order $a$ can reach $\mu_0$.

For arbitrary $J$ the full-column-rank claim is false in the upper half. Since $\rank W\le\gen$ and
\[
\gen(g,m,J,K)-2JK=(m-2K)J+\text{terms independent of }J,
\]
the coefficient $m-2K$ is negative, so $\gen<2JK$ for all large $J$. Then the right kernel is nonzero. This already happens for $J>m$ in many cells, including at large primes.

The large-$J$ step proposed in the notes, ruling out nonzero type O pairs for every $J$ under $p>d+2K-2$, therefore cannot be a theorem about $\rank W=2JK$. The statement that can be true is the one restricted to $J\le m$, and that restriction is still open by hand outside the bounded-$J$ range above.

## 9. The $\mathbb F_5$ examples

Computed on the actual matrix $W$.

**$f=x^3+1$ over $\mathbb F_5$, $(m,J,K)=(3,5,2)$.** Rank $19$, nullity $1$, columns $20$, $\gen=20$. At $J=4$ the nullity is $0$. The same rank $19$ occurs at $p=7,11,101$, where $x^3+1$ is squarefree. So this is a drop for $J=5>m=3$, not a characteristic-$5$ failure inside $J\le m$.

Note 5 prints $R=t(x^3+4)+2x$ and $S=4t+x^4+2x$. These satisfy the squared congruence $f(x)S^2-f(t)R^2\equiv0\pmod{(t-x)^3}$. They do not satisfy type O: they satisfy the opposite orientation $-\sigma R+S\equiv0\pmod{u^3}$, and they are not in the kernel of $W$. Replacing $R$ by $-R$ gives a type O kernel vector. The README polynomials $R=t(x^3-1)+2x$, $S=x^4+2x-t$ are the same as the Note 5 polynomials modulo $5$.

**$f=x^3+x+1$ over $\mathbb F_5$, $(m,J,K)=(3,6,2)$.** Rank $23$, nullity $1$, columns $24$, $\gen=23$. The rank equals $\gen$, and $2JK=24>\gen$, so the nullity is forced by $\rank W\le\gen$. The same rank occurs at $p=7,11,101$. At $J=5$ the nullity is $0$.

Note 5's printed pair again satisfies the squared congruence and the opposite orientation, not type O, and is not in the kernel of $W$. Flipping the sign of $R$ puts it in the kernel. The printed $S$ is not the $S$ of the kernel vector extracted from $W$ before that sign correction; after replacing $R$ by $-R$, the pair is a kernel vector, so the printed $S$ matches the opposite orientation rather than type O.

**Note 4.** For $x^3+x+1$ over $\mathbb F_5$, the nullities at $J=2,3,4,5$ are $0$, and at $J=6$ the nullity is $1$. Note 4 says the kernel is $1$ already at $J=5$. For $x^3+1$ over $\mathbb F_5$, the nullities at $J=2,3,4$ are $0$, and at $J=5$ the nullity is $1$. Note 4 says the kernel is $1$ already at $J=4$. The matrix computation does not reproduce those two onset values.

For $(d,m,K,p)=(3,5,3,7)$, $x^3+x+1$, $J=2,3,4,5$: nullity $0$, matching Note 4.

For $(d,m,K,p)=(5,5,3,7)$, $x^5+x+1$ is not squarefree modulo $7$: $\gcd(f,f')=x+3$. The Note 4 row is outside the squarefree hypothesis. The computed nullities are $0$, but they are not evidence for the squarefree statement.

**Small primes with $J\le m$.** On the grid $d\in\{3,5,7\}$, $m\in\{3,\dots,8\}$, $m/2<K<m$, $1\le J\le m$, primes $m<p\le d+2K-2$, and curves random squarefree, $x^d+1$, $x^d+x$, $x^d+x+1$ when squarefree: $2114/2114$ have full column rank. The subset where $d+2K-2$ is itself prime and $p=d+2K-2$: $728$ checks, $0$ drops.

So these computations do not show that $p>d+2K-2$ is necessary for $J\le m$.

## 10. Grid for $p>d+2K-2$

For $J\le m$: $2209/2209$ cells have $\rank W=2JK$, with $0$ drops. The grid uses $d\in\{3,5,7\}$, $m\in\{3,\dots,8\}$, upper-half $K$, $J=1,\dots,m$, the two smallest primes above $d+2K-2$, and the same curve list.

For $m<J\le15$: $3161$ cells. Nonzero right kernel in $974$. Of those, $768$ have $\rank=\min(2JK,\gen)$, so the nullity is accounted for by the column count exceeding $\gen$. The remaining $206$ fall below $\min(2JK,\gen)$. Those genuine drops occur at $J>m$, including on $x^d+1$ and on some other curves, and they occur at primes above $d+2K-2$. They are outside the range $J\le m$ of the small-$K$ law.
