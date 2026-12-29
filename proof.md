# Isolating irreducible characters of the symmetric group by one class sum

PythonProgrammer77 with Codex

## 1. Results

For a partition $\lambda$ of $n$, let $\chi^\lambda$ denote the irreducible complex character of $S_n$ indexed by $\lambda$, and let $f^\lambda=\chi^\lambda(1)$. Say that a cycle type $C$ **isolates** $\lambda$ if
$$
 \chi^\lambda(C)/f^\lambda\ne \chi^\nu(C)/f^\nu
 \quad\text{for every }\nu\ne\lambda\text{ of size }n.
$$
Multiplying by the class size gives the eigenvalue of the class sum. [Hjalmar Rosengren, MathOverflow 343742](https://mathoverflow.net/questions/343742) asks which irreducibles are isolated by some class. We obtain the following partial answers.

**Theorem 1.** Every hook in every degree is isolated by a class. In all sufficiently large degrees one needs only the full cycle and, for odd $n=2m+1$, the two classes $(m+1,m)$ and $(m+3,m-2)$ to cover all hooks.

**Theorem 2.** Put $L=\sqrt{\log n\log\log n}$ with natural logarithms. For all sufficiently large $n$ each of the following conclusions holds. A tail means the diagram remaining after deletion of the first row. Each conclusion applies also after transposition.

1. For every fixed $0<c<1$, each diagram with at most $\exp(cL)$ boxes in its tail is isolated by one even-length cycle with fixed points.
2. For $0<c<1/\sqrt2$, a **single** such cycle type isolates all these diagrams at once.
3. Let $D\ge1$ be fixed. If $0<\delta<1$ and $2D\rho(1/\delta)<1$, where $\rho$ is the Dickman function, then each diagram with a tail of size at most $n^\delta$ and Durfee rank at most $D$ is isolated by such a cycle. For $D=1$ this includes every fixed $\delta<e^{-1/2}$ in the indicated range.

In each assertion the comparisons are against **all** irreducibles of $S_n$. The threshold in $n$ may depend on the fixed parameters. The Durfee rank is the side of the largest square in the diagram.

**Theorem 3 (computer-assisted).** For $0\le n\le72$ every partition of $n$ can be isolated. The included lists of classes and deterministic verifier give certificates. The computation at $n=72$ covers 5,392,783 partitions.

We use the ordinary hook formula, Frobenius characteristic map, Giambelli identity and Murnaghan–Nakayama rule. In particular
$$
 s_\lambda=\sum_{\tau\vdash n}\chi^\lambda(\tau)\,p_\tau/z_\tau,
 \qquad z_\tau=\prod_{j\ge1}j^{m_j}m_j!
$$
where $m_j$ counts parts $j$ in $\tau$. For Frobenius coordinates $(a_1,\ldots,a_d\mid b_1,\ldots,b_d)$, Giambelli writes $s_\lambda$ as the determinant with entries $s_{(a_i\mid b_j)}$, the hook Schur functions. Extracting the coefficient of $p_1^n$ and using the Cauchy determinant gives
$$
 f^\lambda=
 \frac{n!\prod_{i<j}(a_i-a_j)(b_i-b_j)}
 {\prod_i a_i!b_i!\prod_{i,j}(a_i+b_j+1)}. \tag{1}
$$
These are classical identities. See Macdonald, *Symmetric Functions and Hall Polynomials*, Chapter I, and the [Murnaghan–Nakayama rule](https://www.symmetricfunctions.com/murnaghanNakayama.htm).

## 2. Hooks

A hook with leg $k$ has degree $\binom{n-1}k$. The generating polynomial of its character values, with exponent $k$, is
$$
 \sum_{k=0}^{n-1}\chi^{(n-k,1^k)}(\tau)z^k
 =\frac{\prod_{s\in\tau}(1-(-z)^s)}{1+z}.
$$
This follows from the exterior powers of the standard representation. At an $n$-cycle all nonhooks vanish and the hook values are $(-1)^k$. Binomial symmetry and strict increase up to the middle therefore settle even $n$ and the middle hook at odd $n$.

Suppose $n=2m+1$ with $m\ge 20$. Smaller cases follow from Theorem 3. At a class with two distinct cycle lengths $A>B$, hooks have absolute character one for $k<B$ or $k\ge A$ and zero otherwise. This follows immediately by extracting coefficients. Complementary legs have opposite values since the permutation is odd.

A contributing nonhook must have rank two by Giambelli. Write its Frobenius coordinates as $(a,b\mid c,d)$ with $a>b\ge0$ and $c>d\ge0$. The two cycle lengths must occur either as the straight pair $a+c+1,b+d+1$ or as the crossed pair $a+d+1,b+c+1$. These two unordered pairs are different, since the straight pair has strictly larger maximum. Each entry of the determinant must take exactly one cycle. Hence the value has absolute value one.

### First test

Take $(A,B)=(m+1,m)$. Only the crossed pair is possible since the straight pair differs by at least two. Transpose if necessary to have $a+d=m$, $b+c=m-1$. Put $j=m-1-b-d=c-d\ge1$, so $a-b=j+1$. With $H=\binom{2m}m$, (1) gives
$$
 \frac{f^\lambda}{H}=
 \binom{m}{d}\binom{m-1}{b}
 \frac{(2m+1)j(j+1)}
 {(m+1)(m+j+1)(m-j)}. \tag{2}
$$

If $j\ge2$, the binomial product is at least $\binom{m-1}j$, by counting subsets of size $b+d$ in an $(m-1)$-set with each subset first split into $b$ and $d$ members in some prescribed order. For $2\le j\le m-3$ this is at least $(m-1)(m-2)/2$. Using $(m+j+1)(m-j)\le m(m+1)$ in (2) gives a ratio greater than one. For $j=m-2$ or $m-1$ even the bound one for the binomial product gives a ratio greater than one, since $m-j\le2$.

If $j=1$ then $b+d=m-2$. For $d\ge1$ the product is at least $\binom m2$. Indeed for $d\ge2$ this follows already from the first factor, and for $d=1$ the product is $m\binom{m-1}2$. Substitution gives a ratio greater than one. The sole remaining case is $d=0$, hence $(a,b\mid c,d)=(m,m-2\mid1,0)$. This is $(m+1,m)$, of degree
$$
 F=\frac{2}{m+2}\binom{2m+1}{m}.
$$
Thus a noncentral hook can fail this test only if its degree is $F$.

### Second test

Since $F/H=2(2m+1)/((m+1)(m+2))$, which is less than $\binom{2m}{m-2}/H=m(m-1)/((m+1)(m+2))$, every remaining hook has smaller complementary leg below $m-2$. Take $(A,B)=(m+3,m-2)$. The hook value has absolute value one. We prove that no rank two contributor has degree $F$.

In the contributing pairing, let the arms be $u$ and $v$ on the hooks of lengths $A$ and $B$. Write $C,D$ for the two unpaired hook lengths, so $C+D=n$. By (1),
$$
 f^\lambda=\binom nB\binom{m+2}u\binom{m-3}v
 \frac{(a-b)(c-d)}{CD}.
$$
If $f^\lambda\le F$, then
$$
 \binom{m+2}u\binom{m-3}v(a-b)(c-d)
 \le m(m+1)\frac{F}{\binom n{m-2}}
 =\frac{2(m+1)(m+3)}{m-1}<3m.
$$
For $m\ge20$, $\binom{m-3}2>3m$. Thus both arms are within one of an endpoint of their respective intervals $[0,m+2]$ and $[0,m-3]$, and at least one is an endpoint. They must be near the same end, since opposite ends make both differences $a-b,c-d$ at least $m-5$. After transposition the legs are therefore 0 and 1 by distinctness. This gives a two-row diagram. Its only possibilities are $(m+1+j,m-j)$ for $j=1,2$, according to the pairing. The degree divided by $F$ is
$$
 \frac{(j+1)(m+2)}{m+2+j}
 \prod_{s=0}^{j-1}\frac{m-s}{m+2+s},
$$
greater than one for both choices. This contradiction proves Theorem 1. $\square$

## 3. A long cycle with fixed points

We now use the class $C_t=(n-t,1^t)$ with
$$
 n/20\le t\le n/10,\qquad t\equiv n\pmod2.
$$
The cycle has even length, so transposition negates all character ratios. Let $\lambda=(n-k,\mu)$ with $\mu\vdash k$ and $\ell=\ell(\mu)$. Put
$$
 S_\mu=\{0,\ldots,k-\ell-1\}\ \cup\
 \{k+\mu_i-i:1\le i\le\ell\}.
$$
The first interval is empty if $k=\ell$. These $k$ distinct nonnegative integers, all below $2k$ for $k>0$, determine $\mu$. Indeed after padding $\mu$ with zeros to length $k$ they are $k+\mu_i-i$ in decreasing order. Their sum is $\binom{k}{2}+k$. They differ from $\{0,\ldots,k-1\}$ by inserting and deleting exactly $d$ entries apiece, where $d$ is the Durfee rank of $\mu$.

The hook formula gives, for $x-k\ge\mu_1$,
$$
 f^{(x-k,\mu)}=\frac{f^\mu}{k!}\prod_{j\in S_\mu}(x-j).
$$
For example, use the Vandermonde form of the degree formula with $\ell+1$ rows. The factorial quotient involving $x$ gives the first interval and the differences involving the first row give the remaining factors. Empty tails use empty products.

For $k\le t/2$ the only removable strip of length $n-t$ is horizontal in the top row. It exists since $t-k\ge k$. Uniqueness also follows in general for lengths greater than $n/2$, since two movable beads on the abacus with that jump length would allow two successive moves and remove more than $n$ cells. By Murnaghan–Nakayama the character ratio is positive and equals
$$
 R_\mu(t)=\prod_{j\in S_\mu}\frac{t-j}{n-j}. \tag{3}
$$

**Lemma 5.** Uniformly over $k=o(n)$, for all sufficiently large $n$ and all allowed $t$, any collision with (3) must come from a partition with the same first row length.

**Proof.** Orient a competing diagram so that its first row is at least as long as its first column. This preserves the absolute value of its character. Let $h$ be its tail size. For $h\le t/2$ put $B_h=(t)_h/(n)_h$, with falling factorials. Formula (3) gives an upper bound $B_h$ since $j\mapsto(t-j)/(n-j)$ decreases. For $h<t/2$ the lower bound
$$
 R_\nu(t)\ge B_h\exp(-h/(t-2h))
$$
follows by shifting each base root $h-i$ to $h-i+\nu_i$ with total displacement $h$. The derivative of the logarithm of the factor has absolute value at most $1/(t-2h)$ throughout. As $B_{h+1}/B_h\le1/10$, the target lies strictly above every $B_h$ for $h>k$, and strictly below every other ratio with $h<k$, in this range. With $h=k$ the orientations give positive values, so reversing orientation cannot give equality.

For $h>t/2$ we can suppose a rim strip exists. Its length is at most the sum of first row and first column lengths minus one. Thus the first row length $a=n-h$ is at least $(n-t+1)/2$. Write $\nu$ for the competing tail and $\eta$ for the partition remaining after the removal. The character has absolute value $f^\eta$. The tail of $\eta$ is contained in $\nu$, hence has degree at most $f^\nu$ by extending tableaux. Choosing its labels in a tableau of $\eta$ gives $f^\eta\le2^t f^\nu$.

On the other hand the hook formula gives
$$
 f^{(a,\nu)}=\binom nh f^\nu
 \prod_{j=1}^a\left(1+\frac{\nu'_j}{a-j+1}\right)^{-1}
 \ge\binom nh f^\nu\exp(-h H_a/a),
$$
where $H_a=\sum_{j=1}^a1/j$. The inequality uses $\log(1+u)\le u$ and the reversed Chebyshev sum inequality since $\nu'_j$ is decreasing and $1/(a-j+1)$ increasing. Here $h/a<2$ and $\min(h,a)\ge t/2$, whence
$$
 \binom nh\ge\binom n{\lceil t/2\rceil}\ge
 (n/\lceil t/2\rceil)^{\lceil t/2\rceil}\ge 16^{t/2}
$$
for large $n$. The competing absolute ratio is at most $e^2 n^2 2^{-t}$. The target is at least $(1/25)^k$ for $k=o(n)$ by (3). This finishes the comparison. $\square$

## 4. Using prime divisors to distinguish the tails

Let $K=o(n)$ be a positive integer bound for $k$. Define a set of primes
$$
 \mathcal B=\{p:p\le 2K\}\cup
 \left\{p:p\mid\prod_{0\le j<2K}(n-j)\right\}.
$$
Say an index $j$ is detected if $t-j$ has a prime factor outside $\mathcal B$. Such a prime cannot divide any denominator in (3) and divides no other numerator factor with index in $[0,2K)$. Thus two equal ratios at the same tail size have identical root membership at every detected index.

Detecting all $2K$ indices suffices to isolate all tails at once by Lemma 5. To isolate **one** tail it suffices to detect the $2d$ indices of
$$
 S_\mu\mathbin{\triangle}\{0,\ldots,k-1\}.
$$
Indeed any remaining modification of its root set with the same cardinality must remove entries below $k$ and insert entries at least $k$, strictly increasing the root sum. This contradicts the fixed sum. This smaller list is why Theorem 2 has two different constants.

### A growing number of indices

Let $K=\lfloor\exp(cL)\rfloor$ for fixed $c>0$. Write $\Psi_{\mathcal B}(n)$ for the number of positive integers up to $n$ supported on the primes in $\mathcal B$. We have
$$
 \Psi_{\mathcal B}(n)\le n\exp\big(-(1/(2c)+o(1))L\big). \tag{4}
$$
Here are details of the estimate. There are $O(K\log n)$ primes in $\mathcal B$, so by the prime number theorem the same number of smallest primes are all below $Y=K(\log n)^3$ for large $n$. Put $\epsilon=(\log\log n)/(2\log Y)$, $\sigma=1-\epsilon$. By Rankin's elementary bound and monotonicity of the Euler factors,
$$
 \Psi_{\mathcal B}(n)\le n^\sigma\prod_{p\le Y}(1-p^{-\sigma})^{-1}.
$$
As $\sigma\to1$ the logarithm of the product is at most $O(1)+\sum_{p\le Y}p^{-\sigma}$. Partial summation and $\pi(x)\ll x/\log x$ bound the sum by
$$
 O\left(1+Y^\epsilon/\log Y+
 \int_{\log2}^{\log Y}\frac{e^{\epsilon s}}s\,ds\right)
 =O\big(1+\log(1/\epsilon)+Y^\epsilon\big)=o(L).
$$
For the integral, split at $1/\epsilon$ and use $1/s\le\epsilon$ above that point. Now $\epsilon\log n=(1/(2c)+o(1))L$, proving (4).

An index excludes at most $\Psi_{\mathcal B}(n)$ possible values of $t$. There are $n/40+O(1)$ candidates of the required parity. For a single target we need at most $2\sqrt K$ indices. This excludes $o(n)$ candidates if $c<1$. For simultaneous isolation the $2K$ indices exclude $o(n)$ candidates if $c<1/\sqrt2$. These prove parts 1 and 2.

### Bounded Durfee rank

Now let $K=\lfloor n^\delta\rfloor$ and $Y=K(\log n)^3$. For any fixed index in our list, at most $O(K\log n)\cdot n/Y=o(n)$ candidates have $t-j$ divisible by some prime of $\mathcal B$ exceeding $Y$. For the rest, failure of detection implies that $t-j$ is $Y$-smooth.

We use Dickman's theorem in the form $\Psi(X,X^{1/u})/X\to\rho(u)$ for each fixed $u\ge1$. Here $\Psi(X,y)$ counts the $y$-smooth positive integers at most $X$. See A. Granville, *Smooth numbers: computational number theory and beyond*, MSRI Publications 44 (2008), Section 1. By monotonicity and continuity the same limit holds when the exponent parameter tends to $u$. Both endpoints of our interval for $t-j$ are proportional to $n$, and $\log Y/\log n\to\delta$. Even smooth integers are twice smooth integers, in the sense that halving gives a bijection to the smooth integers in the halved interval. Subtracting for odd integers gives the same proportion. Thus for either parity the proportion of candidates lost is at most $\rho(1/\delta)+o(1)$, uniformly for $0\le j<2K$.

With at most $2D$ indices we retain a candidate if $2D\rho(1/\delta)<1$. Since $\rho(u)=1-\log u$ on $[1,2]$ and $\rho$ is nonincreasing, this includes the stated interval for $D=1$. This proves Theorem 2. $\square$

## 5. Finite verification

The program **verify.cpp** reads **classes.txt**. Each row gives $n$, the cycle lengths greater than one, a zero delimiter, the number of newly isolated partitions and the number still uncovered. Fixed points fill out the size. The verifier checks both counts and requires zero uncovered in the end. See **verified.txt** for the transcript.

For clarity, a partition with $h$ positive rows is encoded by beads at positions $\lambda_i+h-i$ for $1\le i\le h$, starting at position zero. A rim strip of length $s$ corresponds to moving a bead down $s$ positions into a vacant nonnegative position, with sign $(-1)$ to the number of intervening beads. Deleting all occupied initial positions and shifting the remaining positions down normalizes this encoding. The largest bead position is at most $n$. Thus 128 bits suffice throughout. The code enumerates decreasing parts recursively, checks the count against the partition recurrence and checks distinctness. Hashing serves only to locate entries, with exact key comparisons.

The degree column is built by the branching rule, equivalently successive one-step bead moves. Character columns use the same rule with the specified lengths. Calculations are modulo $2^{61}-1$, with full-width multiplication. The inverse of the product of the degrees is checked by multiplication, giving inverses for each degree by the prefix and suffix products. For every used column the squared norm is checked against $z_\tau$ modulo the same modulus. Equality of rational normalized characters implies equality modulo this modulus because both denominators are units. Consequently a singleton residue certifies a singleton rational value. Modular collisions can only make this test more demanding.

Run with assertions enabled using a compiler with unsigned 128-bit integers.

    g++ -O3 -std=c++20 -march=native verify.cpp -o verify
    ./verify 0 72

Both endpoints are inclusive. One can split the interval into smaller ranges. For the hook proof alone the range through 39 is sufficient. The finite computations build on the question's checks through eight and the earlier Murnaghan–Nakayama searches recorded at [Left to Solve](https://lefttosolve.com/p/mo-343742), including a reported bound of 38 in the shared failure archive. The program and lists here were generated independently.
