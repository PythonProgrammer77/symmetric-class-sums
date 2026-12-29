# Isolating every two-row character in sufficiently large degree

PythonProgrammer77 with OpenAI Codex · 29 December 2026

This supplement to [Isolating irreducible characters of the symmetric group by one class sum](proof.md) addresses [Hjalmar Rosengren’s question](https://mathoverflow.net/questions/343742). It gives an asymptotic result for two rows. The general question remains open.

**Theorem.** For all sufficiently large $n$, every partition $(a,b)$ of $n$ with at most two rows is isolated by one conjugacy class of $S_n$. The same holds for partitions with at most two columns.

Isolation means that the ratio $\chi^\lambda(C)/f^\lambda$, where $f^\lambda=\chi^\lambda(1)$, differs from that of **every** other partition of $n$. Transposition twists by sign, permuting the irreducibles and multiplying all ratios in the column by the same sign. This proves the assertion about columns once we have proved the one about rows.

### 1. Strategy and the small tail

Argue by contradiction along a sequence of counterexamples with $n\to\infty$. Pass to subsequences as needed, first so that $b/n$ has a limit. We take $a\ge b$. All logarithms are natural, and all comparisons are along this sequence.

If $b=o(n)$, use the class $(n-t,1^t)$ of [Lemma 5 in the main paper](proof.md), with $n/20\le t\le n/10$ and $t\equiv n\bmod 2$. That lemma leaves only competitors with the same first row. For a tail $\mu$ of size $b$, append zeros to length $b$. The logarithm of its ratio is
$$
 \sum_{i=1}^b g(b+\mu_i-i),\qquad
 g(x)=\log(t-x)-\log(n-x).
$$
This is formula (3) there. Since $g$ is strictly concave on $[0,2b]$, moving the last box of the last positive row of a multirow tail into its first row strictly decreases the sum. The two arguments move apart at fixed sum. Thus the tail $(b)$ gives the unique minimum. For $b=0$ there is only one empty tail.

Henceforth $b\ge c n$ for some fixed $c>0$. Write
$$
 \delta=a-b,\quad r=\delta+1,\quad N=n+1,\quad \tau=\log(a/b),
 \qquad F=f^{(a,b)}=\binom nb\frac{r}{a+1}.
$$
In particular $F$ grows exponentially. Use classes
$$
 C=(A,B,1^m),\qquad A>B,\quad A+B=n-m,\quad t=A-B,
 \qquad m\not\equiv n\pmod 2 .
$$
They are odd, so a competing transpose changes the sign. Our choices have $A=a+O(m)$, $B=b+O(m)$ and $1\le m=O(n^{0.36})$. Write $C_m=|\chi^{(a,b)}(C)|$, always positive in the constructions.

We first describe all potentially competing diagrams by removing the two long cycles. In the well-separated range $\delta\ge n^{3/4}$ we can take $C_m=1$ and vary $m$ over a small set. In the remaining range we choose the long cycles to make $C_m$ large. In both cases the last possible obstruction is a diagram formed by one long rim strip. An integrality argument rules it out for at least one of the choices of $m$.

### 2. Two long moves

We use Murnaghan–Nakayama and the hook formula as in [the main paper](proof.md). Encode $\eta$ by the infinite set of beads $\{\eta_i-i:i\ge1\}$, using zero parts indefinitely. A strip addition of size $s$ moves a bead $x$ to a vacancy $x+s$, with sign determined by the parity of the number of beads crossed. Conjugation reflects and interchanges beads and vacancies via $z\mapsto-1-z$. These are the usual boundary path descriptions of rim strips. In particular, at most $\lfloor n/s\rfloor$ removals of size $s$ are possible from a diagram of size $n$, since all the initially available such moves have disjoint pairs of endpoints and can be performed successively.

Remove $A$ first and then $B$. There are at most two paths, since $A>n/3$ and $B>m$. In reverse, start from $\eta\vdash m$ and add $B$ and then $A$. Each path contributes $\pm f^\eta$. The moves either have disjoint endpoints or combine into one jump of length $A+B$.

**One jump.** There is at most one removal of size $n-m>n/2$. The combined contribution of paths with this net move is $0$ or $\pm f^\eta$. Indeed a jump $x\mapsto x+A+B$ can arise by moving the same bead twice via $x+B$, or by first moving the bead at $x+A$ to $x+A+B$ and then filling its place from $x$. When both occur the signs are opposite, since the final labels of these two beads are exchanged and the sign counts crossings.

If the starting position is $-k-1$ and the final one is $p$, with $p,k\ge m$, the result has a first row of length $p+1$, a first column of length $k+1$ and interior $\eta$ after deleting both. This follows by removing the bead $-k-1$ in the zero tail and inserting the new largest bead. After transposition take $k\le p$. If either $p$ or $k$ is below $m$, the first row or first column has length at least $n-2m$, and the degree is at most $n^{O(m)}$, by choosing and ordering the entries outside it. Such a diagram, if its character is nonzero, cannot have absolute ratio $C_m/F$, since $C_m\le 2^m$ for our choices and its degree would have to be at least $F/C_m$.

More generally, for first arm $p$, first leg $q$ and interior $\gamma$ of size $h$, the hook formula gives
$$
 f^\nu=\frac{n! f^\gamma Q}{(n-h)p!q!h!},\qquad
 Q=\prod_{j=1}^{\gamma_1}\left(1+\frac{\gamma'_j}{p-j+1}\right)^{-1}
 \prod_{i=1}^{\ell(\gamma)}\left(1+\frac{\gamma_i}{q-i+1}\right)^{-1}. \tag{1}
$$
For one jump with $h=m$ and $q=k$, a collision requires $k\gg n$. Indeed if $k=o(n)$, the upper bound $\binom nm \binom{n-m-1}k m!$ from (1) is subexponential. Thus $\log Q=O(m/n)$ in this case. If the nonzero character comes entirely from one jump, equality of the absolute ratios requires
$$
 \log\binom nm+\log\binom{n-m-1}k+\log C_m-\log F=O(m/n). \tag{2}
$$

**Disjoint moves.** Orient each move separately, by using the original bead picture or its conjugate so that its starting position is at least $-(s+1)/2$ and its ending position at least $(s-1)/2$. Both original starts are beads of $\eta$, and both destinations are vacancies of $\eta$. After transposing the entire diagram if needed, orient the $A$ move horizontally. Let $x,y$ be the oriented starts in the original or conjugate picture as appropriate, and write
$$
 p=A+x,\qquad q=B+y .
$$
Both are $\gg n$, and $x,y\le m-1$.

Call a path negligible if
$$
 \frac{C_m f^\nu}{F f^\eta}\longrightarrow\infty .
$$
Since there are at most two paths, a sum of negligible paths cannot cause a collision.

For disjoint moves, define $h=n-p-q-3$ if the orientations agree, and $h=n-p-q-1$ otherwise. Here $p,q$ are individual arm or leg lengths in the Frobenius coordinates of $\nu$, since they are nonnegative beads in the corresponding pictures. At this stage they need not be the longest in their lists. The Durfee rank is at most $\sqrt m+2$, since each move adds at most one nonnegative bead in the original picture. Formula (1) of [the main paper](proof.md) therefore gives
$$
 f^\nu\ge n^{-O(m+1)}\frac{n!}{p!q!h!}
$$
whenever $h\ge0$. Indeed its Vandermonde factors are positive integers and the product of all arm-plus-leg-plus-one factors costs at most $n^{O(m+1)}$. The product of the remaining factorials is at most $(n-p-q)!$, which differs from $h!$ by at most a factor $n^3$.

All paths with disjoint moves and $h>(m+1)\log^2 n$ are negligible. Put $d=(a-p)_+$ and $e=(b-q)_+$. Then $d\le a/2+O(m+1)$, $e\le b/2+O(m+1)$ and $d+e=h+O(m+1)$. Hence
$$
 \frac{a! b!}{p! q! h!}
 \ge n^{-O(m+1)}\frac{\binom ad\binom be}{\binom{d+e}d}
 \ge n^{-O(m+1)}2^h .
$$
For the first inequality, factors from $p>a$ or $q>b$ and the factorial change from $h$ to $d+e$ cost at most powers of $n$ of order $m+1$. For the second, $\binom ad\ge\binom{2d}d\ge4^d/(2d+1)$ if $2d\le a$, and decreasing the upper index by $O(m+1)$ costs at most another $n^{O(m+1)}$. Apply the same argument to $e$. As $f^\eta\le m!$ and $F\le n!/(a!b!)$, the exponential $2^h$ absorbs all other losses and proves the claim.

Henceforth in the disjoint case $h\le(m+1)\log^2 n$. In particular $x,y$ both have absolute value $O((m+1)\log^2 n)=o(n)$, by the upper bounds on each and the formula for their sum. The oriented destinations are then the only arm or leg lengths of order $n$. In fact in the opposite picture the destination of the $A$ move is $-x-1$ and that of the $B$ move is $-y-1$, both $o(n)$.


* For two horizontal moves the resulting two largest bead positions are $p,q$. The first two row lengths are $P=\max(p,q)+1$ and $D=\min(p,q)+2$. Let $\gamma$ be the rest of the diagram, of size $h=n-P-D=m-x-y-3$. The degree is
$$
 f^\nu=\frac{n! f^\gamma}{P!D!h!}\frac{P-D+1}{P+1}\, Q,\qquad
 Q=\prod_{j=1}^{\gamma_1}
 \left(1+\frac{\gamma'_j}{P-j+2}\right)^{-1}
 \left(1+\frac{\gamma'_j}{D-j+1}\right)^{-1}. \tag{3}
$$
* For a horizontal and a vertical move the first arm and leg are $p,q$, the interior $\gamma$ has size $h=m-x-y-1$, and (1) applies. Indeed the horizontal move inserts the largest bead. The vertical move, expressed in the original picture, starts far below it and ends at $-y-1\le (B-1)/2$, strictly below $p$. Its conjugate inserts the largest bead in the transposed picture.

For either formula $Q\ge n^{-O(1)}$. For example the sum of $\gamma'_j/(D-j+1)$ is at most $h H_D/D$ by the reversed Chebyshev sum inequality, with $H_D$ the harmonic number. When $h=o(n)$, one has $\log Q=O(h/n)$.

We need two bounds comparing $f^\eta$ to $f^\gamma$. There are integers $u,v,w\ge0$ summing to $m$, with $w\le h$ and $x=u-i$ for some $1\le i\le h+3$, such that
$$
 f^\eta\le \binom mw\binom{m-w}u f^\gamma\le 3^m f^\gamma. \tag{4}
$$
For two horizontal moves delete their starting rows $i,j$ of $\eta$. The result is contained in $\gamma$, since deleting those beads and inserting two largest beads raises the remaining parts weakly after the top two rows are stripped. Take $u,v$ to be the lengths of the deleted rows. Then $i+j=h-m+u+v+3\le h+3$.

For mixed moves perform the horizontal move first, possible by disjointness. Apart from the new first row, the result contains $\eta$ with row $i$ deleted, by the same bead argument. Apply the transposed argument to the vertical move, deleting its starting column in this intermediate diagram. Thus $\gamma$ contains the result of deleting row $i$ and that column from $\eta$. Take $u$ to be the deleted row length and $v$ the number of remaining boxes removed in the column. To bound $i$, write $y=\eta'_j-j$ in the initial transposed diagram. Then $i+j=h-m+\eta_i+\eta'_j+1\le h+2$, since a row and column overlap in at most one box. In both cases choose the sets of labels in the two deleted lines and the remaining $w$ boxes of a standard tableau of $\eta$. The orders in the lines are forced. The residual diagram has at most $f^\gamma$ tableaux by extending tableaux in a fixed order. This proves (4).

### 3. Bounds for the remaining disjoint moves

For $h\le(m+1)\log^2 n$, we have $(m+h)^2=o(n)$. The factorial ratios can be estimated by replacing each factor near $a$ or $b$ by $a$ or $b$, with relative error $o(1)$. Put $J=(P-D+1)/r$ for parallel moves and $J=n/r$ for mixed moves. In either case
$$
 \frac{f^\nu}{F f^\eta}\gg
 J\,\frac{b^h}{h!}\,e^{\tau(a-p)}\frac{f^\gamma}{f^\eta}. \tag{5}
$$
In (3) the factorials for $P,D$ differ from those for $p,q$ by three factors of order $n$, and $a+b-p-q=h+3$. In (1) there is one such factor and $a+b-p-q=h+1$.

We next check each range separately. A diagram with a combined jump and disjoint moves will cause no ambiguity. In any case where the disjoint contributions are negligible, a collision including a nonzero combined contribution implies (2) initially with error $o(1)$, by the triangle inequality. We will see that this places the first row after orientation beyond the reach of any disjoint moves, restoring the stated $O(m/n)$ accuracy.


### 4. Well-separated rows

Suppose $\delta\ge n^{3/4}$. We use the following two choices
$$
 C^-=(a+1,b-m-1,1^m),\qquad C^+=(a-m,b,1^m).
$$
If $\tau$ tends to a positive constant take $m$ sufficiently large but bounded. If $\tau\to0$ put $L=\log(1/\tau)$ and take $m$ in the interval $[1.5L,3.5L+2]$. Always impose the parity condition. Then $m\tau=O(1)$ and $3^m=o(n)$, since $\tau\gg n^{-1/4}$ and $0.875\log 3<1$. Here $A>n/2$, so **only one path** can occur.

For the two-row diagram with second row $j\le n/2$, the character is
$$
 [z^j](1-z)(1+z)^m(1+z^A)(1+z^B). \tag{6}
$$
By Young’s rule the character is the permutation character on $j$-subsets minus that on $(j-1)$-subsets. A fixed subset is a union of cycles. Thus $C_m=1$ in both tests, with target values $-1$ and $+1$ respectively. The disjoint paths with $h\ge1$ are negligible by (5), since $p\le a+O(m)$, $J\gg1$ and $b^h/h!\ge b$ throughout the small-$h$ range.

Only two-row diagrams, hooks and their transposes remain among disjoint moves. In (6) the small indices $j\le m+1$ have subexponential degree, and the other possible indices are $B\le j\le B+m+1$. The degrees
$$
 F_j=\binom nj\frac{n-2j+1}{n-j+1}
$$
are strictly increasing on this latter interval, as the ratio $F_{j+1}/F_j$ shows using $\delta^2\gg n^{3/2}$. Thus $C^-$ has no two-row competitor. For $C^+$, if $\tau\to0$, the degree ratios $F_j/F$ are all $1+o(1)$ since $m\tau+m/\delta=o(1)$. The only possible positive integer is one, attained just at $j=b$. The target transpose has opposite sign.

For a hook of leg $k\le(n-1)/2$, use the exterior power generating polynomial
$$
 (1+z)^{m-1}(1-(-z)^A)(1-(-z)^B).
$$
The small legs again have subexponential degree. The remaining candidates have $k=B+y$, $0\le y\le m-1$, with character of absolute value $\binom{m-1}y$ and degree $H_k=\binom{n-1}k$. Thus the two tests use disjoint intervals $[b-m-1,b-2]$ and $[b,b+m-1]$.

* If $\tau\to0$, all ratios between the $H_k$ in these two intervals are $1+o(1/m)$ by consecutive division and $m^2\tau+m^3/n=o(1)$. Distinct values among the binomial coefficients in the same row have relative gap at least $1/m$, again by consecutive division. A hook collision at both tests would force equal $H_k$ at two distinct legs strictly below the middle, which is impossible.
* Suppose $\tau\to\tau_0>0$. At $C^-$ the largest ratio $H_k/F$ is
$$
 \frac{H_{b-2}}F=\frac{b(b-1)}{n(\delta+1)},
$$
bounded independently of $m$. Choosing the lower bound on $m$ large, the interior binomial coefficients are all larger than this ratio, and $H_{b-m-1}/F<1$ by the geometric decay of consecutive factors. Thus only $H_{b-2}=F$ can cause a collision. This entails
$$
 a(a+1)=2b(b-1),\qquad a+1<\sqrt2\,b,\qquad a/b\to\sqrt2 .
$$
The strict inequality holds for large $b$, by the identity. Use $C^+$ in this case. For fixed $j=1,\ldots,m+1$, the ratio
$$
 \frac{F_{b+j}}F=\frac{r-2j}{r}\prod_{s=0}^{j-1}\frac{a+1-s}{b+1+s}
$$
tends to $(\sqrt2)^j$ strictly from below. It cannot be an integer for large $n$. For hooks $H_b/F=2$ whereas $y=0$ gives character of absolute value one. For $y\ge1$, $H_{b+y}/F=2\prod_{i=1}^y(a-i)/(b+i)$ tends to $(\sqrt2)^{y+2}$ strictly from below. This excludes the other hooks too. All these assertions are uniform over a fixed finite set of choices of $m$.

Thus at any of the indicated $m$ at least one test works unless (2) holds. That equation depends only on $m$, since the two target absolute values are one.

#### The last obstruction for separated rows

Suppose (2) holds for each $m$ we use. Put $d_m=b-k$. At $k=b$ the left side of (2) is positive of order $m\log n$, by expanding the $m+1$ factors near $a$ and using $m=O(\log n)$. Also $b<(n-m-1)/2$. Hence $k<b$, and each step down from $b$ decreases the expression by at least $\log((a-m)/b)\ge\tau/2$. Thus $d_m=O((\log n)^2/\tau)$. With $p=a+d_m-m-1$, expanding the factorials in (2) gives
$$
 d_m\tau=m\log n-\log(m!)+(m+1)\log(a/n)
 -\log\frac{r}{a+1}+O\left(\frac{(\log n)^4}{n\tau^2}\right). \tag{7}
$$
Indeed the expansion error in replacing the $a$- and $b$-factorials by powers is $O((m+d_m)^2/n)$.

Write $\Delta f(m)=f(m+2)-f(m)$ and $D_j(m)=|\Delta^j\log(m!)|$, $j\ge2$. For bounded choices in the case $\tau\to\tau_0>0$, take three consecutive admissible values $m,m+2,m+4$ starting sufficiently large that $0<D_2(m)<\tau_0/2$. This is possible since
$$
 D_2(m)=\log\frac{(m+3)(m+4)}{(m+1)(m+2)}\sim 4/m.
$$
The second difference of (7) then puts a nonzero integer multiple of $\tau$ strictly between $-\tau$ and $\tau$, a contradiction.

If $\tau\to0$, start at the first admissible $m\ge1.5L$ and take all values through $m+2\lfloor L\rfloor$. The elementary logarithm integral, applied to $\Delta\log(m!)=\log(m+1)+\log(m+2)$, gives
$$
 D_j(m)=\int_0^\infty
 \frac{e^{-(m+1)s}(1-e^{-2s})^j}{s(1-e^{-s})}\,ds .
$$
This positive moment sequence is log-convex by Cauchy–Schwarz. Consequently $D_{j+1}/D_j\ge D_3/D_2\sim2/m$, the last estimate following from the explicit formula for $D_2$. At $j=\lfloor L\rfloor$, bound the integrand by that for $D_2(1)$ times the maximum over $0\le z\le1$ of
$$
 z^{(m-1)/2}(1-z)^{j-2},\qquad z=e^{-2s}.
$$
This maximum is $\exp(-(\kappa+o(1))L)$, with $\kappa=-\tfrac34\log(3/7)-\log(4/7)>1$. As $D_2(m)\sim4/m$, the first $j$ with $D_j(m)\le\tau/2$ therefore satisfies $D_j(m)\gg\tau/m$. The error in the $j$-th difference of (7) is at most
$$
 O\left(\frac{2^j(\log n)^4}{n\tau^2}\right)=o(\tau/m),
$$
since $2^j\le\tau^{-\log 2}$, $\tau\gg n^{-1/4}$ and $3+\log 2<4$. The same integer contradiction follows. This finishes the separated range.


### 5. Closer rows and the choice of the two cycles

Assume now $\delta<n^{3/4}$. Use **three** values $m_0,m_0+2,m_0+4$ of the prescribed parity and the same odd $t$ throughout. Take $A=(n-m+t)/2$ and $B=(n-m-t)/2$.

Write $P_s(v)=\binom{s}{(s-v)/2}$ with value zero unless the lower index is an integer between zero and $s$. For a two-row diagram indexed by $q=n-2j+1>0$, the degree is $G(q)=qP_N(q)/N$. Its character, for $j>m+1$, is
$$
 \frac{(q-t)P_M(q-t)+(q+t)P_M(q+t)}{M},\qquad M=m+1. \tag{8}
$$
This follows from (6) using the consecutive difference of binomial coefficients. Smaller $j$ have subexponential degree and cannot collide. We will arrange that the absolute ratio at $q=r$ differs from every other two-row absolute ratio.

**Very close rows, $r\le n^{0.175}$.** Take $m_0=n^{0.36}+O(1)$ and $t=1$. By Pascal’s identity (8) becomes $qP_{m+2}(q)/(m+2)$. The positive ratios strictly decrease in $q$, since $P_s(q+2)/P_s(q)=(s-q)/(s+q+2)$ increases strictly in $s$. Here $r=o(\sqrt m)$, so Stirling’s formula gives
$$
 C_m=\frac r{m+2}P_{m+2}(r)\asymp r\,2^m/m^{3/2}. \tag{9}
$$

**Intermediate gaps, $n^{0.175}<r\le n^{3/4}+1$.** Place $r$ at a peak of one of the two lobes of (8) after dividing by degree. To control the other lobe and possible rounding ties, write
$$
 H_s(v)=\tfrac12\log\frac{(v+2)(s-v)}{v(s+v+2)}.
$$
On positive lattice indices of the prescribed parity this is the step-two logarithmic slope of $vP_s(v)$. Use the same expression for real $0<v<s$. Put $d=H_N(r)$, so $|d|=O(1/r+r/n)=o(n^{-0.17})$. Choose $\ell=n^{0.17}+O(1)$ of the same parity as $n$. Choose $M_0=m_0+1$ of that parity within one of
$$
 \frac{\ell^2}{1+\ell|d|}.
$$
Then $M=M_0,M_0+2,M_0+4$ all satisfy $M\sim n^{0.34}$, $\ell\sim\sqrt M$ and
$$
 1/\ell-\ell/M=-|d|+O(M^{-3/2}).
$$
Write $W=n^{0.17}\log n$. On $|v-r|\le 5W$, we have
$$
 H_N'(v)=-\frac{1}{v(v+2)}
 -\frac12\left(\frac1{N-v}+\frac1{N+v+2}\right).
$$
Its absolute value lies between $c_1(r^{-2}+n^{-1})$ and $c_2(r^{-2}+n^{-1})$ for positive constants $c_1,c_2$. In particular it is $o(1/M)$. Choose a sign $\sigma$ as follows.

* If $|d|>10c_2 W(r^{-2}+n^{-1})$, take $\sigma=\operatorname{sign}(d)$. Then $G$ is strictly monotone in this window, increasing in direction $\sigma$.
* Otherwise $r\asymp\sqrt n$. Indeed for $r/\sqrt n\to0$ or $\infty$ the formula gives $d\sim1/r$ or $d\sim-r/n$, contradicting the bound since $W=o(r)$. Now $d=O(W/n)=o(1/M)$. Take $\sigma=-\operatorname{sign}(d)$, using $-1$ at zero.

Set $t=r+\sigma\ell$, positive and odd. In both cases $\sigma d=|d|+o(1/M)$.

At positive $q$ the term with $q+t$ in (8) is uniformly negligible relative to the target, even after normalizing by $G(q)$. The term with $q-t$ is likewise negligible if $|q-t|>W$. More precisely each such term has normalized absolute value at most $O(n^{-K})$ times the leading normalized target term for every fixed $K$. Put $z=q+t$ or $|q-t|$ as appropriate. Then $z\ge W$ and $|q-r|\le z+\ell$. For $z\le M$, consecutive binomial ratios give
$$
 \frac{P_M(z)}{P_M(\ell)}\ll \exp(-c_3 z^2/M),\qquad
 \frac{P_N(r)}{P_N(q)}\le \exp\big(O((r+z)z/n)\big)
$$
for a constant $c_3>0$. For the first estimate sum the logarithms of $(M-v)/(M+v+2)$ up to $z$, using $\ell\asymp\sqrt M$. In the second all arguments are $o(n)$. Since $Mr/(nW)=o(1)$ and $M/n=o(1)$ the first exponential dominates, including any polynomial factors. For $z>M$ the numerator vanishes. In particular
$$
 C_m=\frac{\ell}{M}P_M(\ell)\big(1+O(n^{-K})\big)\asymp 2^m/m. \tag{10}
$$


For $0<z\le W$ consider first $q=t-\sigma z$, on the side of the target. The leading absolute ratio is proportional to $zP_M(z)/G(t-\sigma z)$. The step-two logarithmic slope is
$$
 H_M(z)+
 \begin{cases}
 H_N(q-2),&\sigma=1,\\
 -H_N(q),&\sigma=-1.
 \end{cases}
$$
This is strictly decreasing in $z$ since $H'_M(z)\le -1/(2M)$ and $|H'_N(q+O(1))|=o(1/M)$. At $z=\ell$ and $\ell-2$ the second term is $\sigma d+o(1/M)$, while direct expansion gives
$$
 H_M(\ell)=-|d|-2/M+o(1/M),\qquad
 H_M(\ell-2)=-|d|+2/M+o(1/M).
$$
Indeed the terms beyond $1/\ell-\ell/M$ in $H_M(\ell)$ are $-1/\ell^2-1/M+O(M^{-3/2})$. The maximum therefore occurs uniquely at $z=\ell$, with logarithmic separation $\gg1/M$ from all other positive $z$ on the lattice. At zero the leading term vanishes.

On the opposite side $q=t+\sigma z$ the leading numerator is the same. In the monotone case the denominator is larger, and for $z=\ell$ the logarithmic separation is at least a constant times $\ell |d|$, by summing the slopes. In the second case, over the entire window the logarithm of $G$ varies by $O(W^2/n)=o(1/M)$. Only $z=\ell$ needs attention. At that point $G(r+2\sigma\ell)$ is strictly **smaller** than $G(r)$, with logarithmic difference $\gg\ell^2/n$. This follows by summing the slopes from $r$ in direction $\sigma$, using $H'_N\le -c_1/n$. All these separations exceed the discarded errors, proving the desired distinction among two-row diagrams.

### 6. Excluding the other disjoint moves for closer rows

In both constructions $t=\delta+O(\sqrt m)$ and $\tau=O(n^{-1/4})$, so $\tau\sqrt m=o(1)$. We need the sharper form of (4) in (5). Write $x=u-i$ there. Since $A=a-m/2+O(\sqrt m)$,
$$
 a-p=m/2-u+i+O(\sqrt m).
$$
For $w\le\min(h,m)$, the binomial factors satisfy
$$
 \binom mw\binom{m-w}u e^{-\tau(a-p)}
 \ll \frac{2^m}{\sqrt m}\,m^h. \tag{11}
$$
Indeed $\binom mw\le m^h$ and $\binom{m-w}u\le\binom mu$. Stirling’s formula at the center and successive ratios give $\binom mu\ll 2^m m^{-1/2}\exp(-c_4(u-m/2)^2/m)$. The exponential tilt $\exp(\tau(u-m/2))$ costs a bounded factor by completing the square, since $m\tau^2=o(1)$.

For $h\le(m+1)\log^2 n$, (5) thus yields
$$
 \frac{C_m f^\nu}{F f^\eta}
 \gg J\,\frac{C_m\sqrt m}{2^m}\frac{(b/m)^h}{h!}. \tag{12}
$$
For mixed moves with $h=0$, this tends to infinity by (9) or (10), since $n/m\to\infty$ and $n/(r\sqrt m)\to\infty$, respectively. For $h\ge1$ the last factor is at least $b/m\gg n/m$ throughout the range. In (9), $J\ge1/r$ gives a lower bound of order $n/m^2$. In (10), if $r\le 10m$ we have $J\ge1/(10m)$, giving a bound of order $n/m^{5/2}$. For $r>10m$ and $h\le m$ one has $|x|,|y|\le 2m+3$ by their sum and upper bounds, so $P-D+1\gg r$ and $J\gg1$ in the parallel case. For $h>m$ the last factor in (12) exceeds every fixed power of $n$, since $h\le(m+1)\log^2 n$ and $m=O(n^{0.36})$. The parallel case $h=0$ is exactly the two-row case up to transposition, handled in Section 5.

It follows that a collision in this range requires a nonzero combined jump. In (2) even with the weaker $o(1)$ error, $k$ cannot be within any fixed multiple of $m$ of $b$. At $k=b$ the left side is of order $m\log n$ and positive, by factorial cancellation as in (7), allowing now $\log C_m=O(m)$ and $\log(m!)=m\log m+O(m)$. Within $O(m)$ the change is $O(m)$ by consecutive division. For $k>b$ up to the middle the left side can only increase. Hence $(b-k)/m\to\infty$ and $p=n-m-1-k$ exceeds $a$ by much more than $m$. All disjoint moves have both first row and first column at most $a+O(m)$, since the largest bead in either picture is at most $A+m-1$. The combined jump therefore occurs alone and (2) holds with its full accuracy.


### 7. A curvature test for the combined jump

Suppose (2) holds with respective integers $k_m$ for all three values of $m$. In (9) and (10), the main terms have the form $uP_s(u)/s$ with fixed $u$ and $s=m+2$ or $m+1$, respectively. The consecutive ratio as $s$ increases by two is
$$
 \frac{4s(s+1)}{(s+2)^2-u^2}.
$$
Its logarithm has derivative $O(1/m^2)$ over our interval since $u=O(\sqrt m)$. Consequently the affine interpolation $g$ of the endpoint values of $\log C_m$ has bounded slope and error $O(1/m^2)$ at the middle value, including the negligible correction in (10).

For real $m_0\le x\le m_0+4$ and $y$ in the range used below define
$$
 L(x,y)=\log\Gamma(n+1)-\log(n-x)-\log\Gamma(x+1)
 -\log\Gamma(y+1)-\log\Gamma(n-x-y)+g(x)-\log F .
$$
At $x=m$, $y=k_m$ this equals the left side of (2) up to $O(1/m^2)$. Write $M_*=m_0$ and
$$
 V=\delta/n+\sqrt{M_*\log n/n}.
$$
We give the estimates for the root $L(x,y(x))=0$ on the increasing branch. We use the classical bounds $\psi(z)=\log z+O(1/z)$ and $\psi'(z)=1/z+O(1/z^2)$ at positive large arguments, where $\psi=(\log\Gamma)'$, from [DLMF §5.11](https://dlmf.nist.gov/5.11) and [§5.15](https://dlmf.nist.gov/5.15).

Uniformly in $x$, $L(x,b)\asymp M_*\log n$ by the same expansion as at the end of Section 6. For $0\le s\le n/10$,
$$
 L_y(x,b-s)=\log\frac{a+s}{b-s}+O(M_*/n).
$$
Integrating, for $M_*\ll d\le n/10$ with $d/M_*\to\infty$,
$$
 L(x,b)-L(x,b-d)\asymp d(\delta+d)/n .
$$
Thus there is a unique root with $b-n/10<y(x)<b$ and $b-y(x)\gg M_*$, with the gap divided by $M_*$ tending to infinity. Indeed $L$ is strictly increasing in $y$ once $b-y$ is larger than a sufficiently large multiple of $M_*$, and stays positive closer to $b$. The same estimates apply to $k_m$ since the errors tend to zero and $L_y>0$ further to the left. At both the continuous and approximate roots we have
$$
 (b-y)(\delta+b-y)\asymp n M_*\log n,\qquad
 L_y\asymp (\delta+b-y)/n\asymp V .
$$
The derivative bound holds between these roots by monotonicity of $L_y$ in $y$. Hence
$$
 k_m=y(m)+O\big((M_*/n+M_*^{-2})/V\big). \tag{13}
$$

Along the continuous root, direct differentiation gives
$$
 L_x\asymp\log n,\qquad
 L_{xx}\sim-1/M_*,\qquad L_{xy}=O(1/n),\qquad -L_{yy}\asymp1/n .
$$
For example $L_x=1/(n-x)-\psi(x+1)+\psi(n-x-y)+g'(x)$. Hence $|y'|\asymp(\log n)/V$. The implicit second derivative satisfies
$$
 y''=-\frac{L_{xx}+2L_{xy}y'+L_{yy}(y')^2}{L_y}
 \asymp \frac{1/M_*+(y')^2/n}{V}.
$$
The mixed term is negligible compared with the sum of the two negative terms, by $M_*=o(n)$. In particular
$$
 \frac1{M_* V}\ll y''\ll\frac{\log n}{M_*V}=o(1),
$$
because $M_*V\ge M_*^{3/2}\sqrt{\log n/n}$ and $M_*\gg n^{0.34}$. Integrate twice over the step-two square $[0,2]^2$ to bound the second difference of $y$ between the same orders. The error in (13) is $o(1/(M_*V))$, since $M_*^2=o(n)$. It follows that
$$
 0<k_{m_0+4}-2k_{m_0+2}+k_{m_0}<1 ,
$$
which is impossible. This finishes the closer-row range and proves the theorem. $\square$

The estimates are asymptotic and give no explicit threshold. In particular the [finite verification through 72](proof.md) and this theorem leave an unchecked finite interval for two-row diagrams.

