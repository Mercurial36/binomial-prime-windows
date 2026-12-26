# How often do binomial coefficients miss many primes just above half the column?

## 1. Question and answer

Fix a large integer $k$. For each integer $2k\le n<k^2$ put

$$
R_k(n;H)=\#\{p\text{ prime}:k/2<p\le k/2+H,\ p\nmid {n\choose k}\}.
$$

Call these primes *missed* by row $n$. We ask for the number and location of the rows with many misses. This refines the extremal problem in [IIS-N-00003](https://isitsolved.com/conjectures/IIS-N-00003). The tail question is formulated here. It is distinct from asking whether every row has a divisor.

**Theorem 1 (growing threshold, vanishing share).** Fix real numbers

$$
17/30<\theta<1,\qquad
\max(17/30,2\theta/3,2\theta-1)<\rho<\theta.
$$

Take $H=k^\theta$, $Y=k^\rho$, $\alpha=Y/H$ and

$$
\mathcal E_k=\{2k\le n<k^2:R_k(n;H)\ge Y/\log k\}.
$$

Then, as $k\to\infty$ through **all integers**,

$$
|\mathcal E_k|\sim \frac{2H^3}{3Y^2}.
$$

For each fixed $0\le z\le1$,

$$
\frac{\#\{n\in\mathcal E_k: \alpha n/k\le z\}}{|\mathcal E_k|}
\longrightarrow 3z^2-2z^3.
$$

Thus the scaled positions have the limiting Beta(2,2) law. No randomness of the primes is assumed. For example, $\theta=3/4,\rho=5/8$ gives a row count asymptotic to $2k/3$, on the scale $n\asymp k^{9/8}$. The threshold is a vanishing proportion of the available primes.

**Theorem 2 (fixed share).** With the same range for $\theta$ and any fixed $a>0$,

$$
\frac1H\#\{2k\le n<k^2:R_k(n;H)\ge aH/\log k\}
\longrightarrow
\sum_{j\ge4}j(1-ja/2)_+,
$$

where $x_+=\max(0,x)$. The sum is finite. The same assertion holds with $a$ times the actual number of window primes as threshold, by squeezing. This is an additive limit, including when its right side is zero.

### Related work

[Dev Singh, iis:2612.01011](https://isitsolved.com/journal/2612.01011/iis-n-00003-a-prime-in-k-2-k-2-sqrt-k-log-k-divides) already gives the strip criterion, the unique-multiple argument for small rows, the extremal dyadic shell formula in prime-rich windows in the range treated there, and a sharp half-window asymptotic. We use that geometry. The distribution across rows, including a threshold tending to zero as a proportion of all primes, is our target. A quantitative bound for the other rows will let us sum over a growing number of different multiples.

## 2. Exact geometry for small rows

In the proof take $k$ large, $H\to\infty$ and $H=o(k)$. For a prime in the window, $p<k<2p$. By Lucas's theorem a miss requires $n\bmod p\ge k-p$. This is equivalent to

$$
 n<jp\le n+2p-k \tag{1}
$$

for an integer $j$, necessarily $\lfloor n/p\rfloor+1$. If $n<p^2$ it is also sufficient, since the next digit of $n$ is then at least one and $k$ has no higher digits.

Put $N_0=k^2/(16H)$. For $2k\le n\le N_0$, every possible $j$ lies in

$$
\left(\frac{n}{k/2+H},\frac{n+2H}{k/2}\right].
$$

This interval has length at most $4nH/k^2+4H/k<1$. Its only possible integer is at least 4. Also $N_0<p^2$. Every row with a miss therefore has a unique index $j$ common to all its misses.

Write $v=p-k/2$ and $s=n-jk/2$. Condition (1) becomes

$$
(j-2)v\le s<jv.
$$

Hence $0<s<jH$ and the interval of missed offsets is exactly

$$
\left(s/j,\min(H,s/(j-2))\right].
$$

Conversely take any $j\ge4$ and integer $n$ in this small range with $0<s<jH$. The primes in this interval are all missed. If the interval contains even one prime, it describes all misses by uniqueness.

With $t=s/H$, the length divided by $H$ is the triangular function

$$
g_j(t)=\begin{cases}
2t/[j(j-2)]& 0\le t\le j-2,\\
1-t/j& j-2\le t\le j,\\
0&\text{otherwise}.
\end{cases}
$$

Its maximum is $2/j$. At level $b>0$ the set $g_j(t)\ge b$ is empty for $jb>2$, and otherwise is the interval

$$
[bj(j-2)/2,\ j(1-b)] . \tag{2}
$$

For each $j$ the variable $t$ advances by $1/H$ per integer row, with a possible half-integer shift in $s$. Thus the count in (2) is $Hj(1-jb/2)_++O(1)$ when $j\le2/b$ and the whole interval lies in the small range. The rounding error is uniform.

## 3. A quantitative bound outside the small range

**Lemma.** Uniformly for $N_0<n<k^2$,

$$
R_k(n;H)\ll H^{2/3}+H^2/k. \tag{3}
$$

We count all integer abscissas in the strip (1), ignoring primality. Write $w=n/k^2$.

If $w\le H^{-1/3}$ there are $O(1+wH)$ possible integers $j$ by the interval above. For a given $j$ there are $O(1+H/(wk))$ abscissas since $j\gg wk$ and $n<jp\le n+2H$. Multiply the bounds and use $w>1/(16H)$ to obtain (3).

Suppose now $w>H^{-1/3}$. Put $f(x)=n/x$ on the window. A point in (1) has $\|f(p)\|_{\mathbb R/\mathbb Z}\le 4H/k$. Set $M=\lfloor k/(16H)\rfloor$ and write $e(t)=\exp(2\pi i t)$. The Fejér kernel

$$
K_M(t)=\frac1M\left|\sum_{r=0}^{M-1}e(rt)\right|^2
$$

is $\gg M$ within distance $1/(4M)$ of an integer, by the geometric sum formula. This covers every point being counted. Expanding the square and bounding its Fourier coefficients by one gives

$$
R_k(n;H)\ll \frac{H}{M}+\frac1M\sum_{h=1}^{M-1}
\left|\sum_{k/2<m\le k/2+H}e(hf(m))\right|.
$$

The inner sum is over integers. Throughout this interval $(hf)''(x)=2hn/x^3\asymp hw/k$. The classical [van der Corput second derivative test, Theorem 2.2](https://assets.cambridge.org/97805213/39278/excerpt/9780521339278_excerpt.pdf) bounds the inner sum by

$$
O\left(H\sqrt{hw/k}+\sqrt{k/(hw)}\right).
$$

Averaging gives $O(H^2/k+\sqrt{Hw}+\sqrt{H/w})$ including the constant term. Since $H^{-1/3}<w<1$, this proves (3).

## 4. From length to prime count

For Theorem 1 write $b_0=Y/H=\alpha$. For Theorem 2 write $Y=aH$ and $b_0=a$. In either case (3) is $o(Y/\log k)$, so no row beyond $N_0$ reaches the threshold for large $k$.

Fix $0<\varepsilon<1/2$. Uniformly for subintervals of the prime window, lengths at least $(1+\varepsilon)Y$ contain at least $Y/\log k$ primes, and lengths at most $(1-\varepsilon)Y$ contain fewer. Indeed one can truncate or extend to the specified comparison length, even if extension goes outside the window. The starting points remain asymptotic to $k/2$. Apply [Guth and Maynard, Corollary 1.3](https://arxiv.org/pdf/2405.20552) with a fixed positive exponent margin above $17/30$. For lengths beyond its upper cutoff $x^{0.99}$, split the comparison interval into equal pieces of lengths between $k^{0.9}/2$ and $k^{0.9}$ and add the uniform estimates. Endpoint rounding costs at most a bounded error per piece. Only relative error $o(1)$ is needed.

Consequently every counted row lies in the model with $b=(1-\varepsilon)b_0$, and every row in the model with $b=(1+\varepsilon)b_0$ qualifies. Both models use only $j\le 2/b$. All their candidate rows satisfy

$$
2k\le n\le j(k/2+H)=O(k/b_0)=o(N_0)
$$

because $H^2/(kY)\to0$. Thus (2) is never cut short. There is no double counting even in the upper model: any candidate has a nonempty real interval of offsets satisfying (1), and the uniqueness proof for $j$ uses only real abscissas.

## 5. Summation and the distribution of positions

Let $S(b)=\sum_{j\ge4}j(1-jb/2)_+$. The model count is

$$
H S(b)+O(1+1/b).
$$

For fixed $a>0$, divide the two bounding counts by $H$, let $k$ grow, then let $\varepsilon$ decrease to zero. Continuity of $S$ at $a$ proves Theorem 2, including the breakpoints $2/j$. The actual prime count in the window is asymptotic to $H/\log k$ by the same prime estimate, which proves the alternative formulation.

For $b\to0$, summing the linear and quadratic terms, or using a Riemann sum with variable $x=jb/2$, gives

$$
b^2 S(b)\to 4\int_0^1 x(1-x)\,dx=\frac23.
$$

In particular $S(1/q)=(8q^3-74q+84)/(12q)$ for integers $q\ge2$. Taking $b=(1\pm\varepsilon)\alpha$ in the bounds and sending $\varepsilon$ to zero proves the count in Theorem 1.

For the location assertion, throughout either model,

$$
\alpha n/k=\alpha j/2+O(H/k),
$$

since $0\le s\le jH$ and $\alpha j=O(1)$. Thus an additional cutoff at $z$ is squeezed by cutoffs on $\alpha j/2$ differing from $z$ by $O(H/k)$. For fixed $c=1\pm\varepsilon$ and $b=c\alpha$, the model count with this cutoff, multiplied by $\alpha^2/H$, tends to

$$
4\int_0^z x(1-cx)_+\,dx.
$$

This uses mesh $\alpha/2$ and the summed rounding error contributes $O(\alpha/H)$. The moving endpoint has no effect because the integrand is bounded on compact intervals. Let $\varepsilon\to0$ and divide by $2/3$ to obtain the claimed distribution. At $z=1$ the limit is one, so no mass escapes.

## 6. Where the worst rows sit

The same argument shows that for every fixed $17/30<\theta<1$, **every** maximizing row for $R_k$ satisfies

$$
n=2k+2H+o(H).
$$

Indeed the $j=4$ peak is attained up to rounding by $s=2H+O(1)$ and misses $(1/2+o(1))H/\log k$ primes. All $j\ge5$ have interval length at most $2H/5$. The comparison argument excludes these and (3) excludes larger rows. The unique peak of $g_4$ forces $s/H\to2$.

For completeness, the associated exact rule from Singh's work also applies throughout this range for sufficiently large $k$. With $P$ the window primes and $u_p=2p-k$,

$$
\max_n R_k(n;H)=\max_{q\in P}\#\{p\in P:u_q/2<u_p\le u_q\}.
$$

For the largest missed offset $U$, the inequalities $(j-2)U\le 2s<ju_p$ imply $U<2u_p$ for every miss. Conversely take $n=2k+U$ and use $j=4$. These are the integer inequalities checked by the Lean file. There is no claim of a finite cutoff. For instance the supplied computation at $k=1000,H=63$ finds a row with six misses while the largest such cluster has only four.

## 7. The conjectured window, in density

**Theorem 3.** For a set of positive integers $k$ of natural density one, take $H=\sqrt{k}\log k$ and $Y=\sqrt{k}$. Then

$$
\#\{2k\le n<k^2:R_k(n;H)\ge \sqrt{k}/\log k\}
\sim \frac23\sqrt{k}\,(\log k)^3 .
$$

Among these rows $n/(k\log k)$ again has limiting distribution function $3z^2-2z^3$ on $[0,1]$. Theorem 2's fixed-share formula and the maximizing-row location of Section 6 also hold along this set for this $H$.

**Proof.** Here density one means that the number of omitted integers up to $X$ is $o(X)$. Work on dyadic blocks $K\le k<2K$. Put $L=\lfloor\sqrt K/\log K\rfloor$. Use consecutive cells of length $L$ starting at $\lfloor k/2\rfloor+iL$, with integers $0\le i\le \lceil 10(\log K)^2\rceil$. These cover the window for large $K$.

For each fixed index in this block, any integer starting point arises from at most two values of $k$. [Guth and Maynard, Corollary 1.4](https://arxiv.org/pdf/2405.20552), applied on $[K/2,K]$ and $[K,2K]$ at length $L$, excludes at most $O(K\exp(-c(\log K)^{1/4}))$ such $k$ per index for some $c>0$. The length has a fixed exponent margin above $2/15$. The union over the grid still omits only $o(K)$ values. The union of the good sets over the dyadic blocks has natural density one by summing the exceptional counts.

On each good block every cell has $(1+o(1))L/\log k$ primes uniformly, as its start is comparable to $k$. Sandwich any interval inside the window between its full and intersecting cells. Its count therefore equals its length times $(1+o(1))/\log k$, up to an additive $O(L/\log k)$, uniformly over intervals. Since $L=o(Y)$, this suffices for both threshold comparisons of Section 4. We still have $H^{2/3}+H^2/k=o(Y/\log k)$ and $H^2/(kY)=o(1)$. Now Sections 4–6 apply with $\alpha=1/\log k$. This gives all assertions without requiring a short-interval prime theorem at every starting point.
