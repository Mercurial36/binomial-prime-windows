# How often do binomial coefficients miss many nearby primes?

**A research note on the prime window in an Erdős #1094 variant.** [Read the proof](PROOF.md) · [Lean lemmas](Geometry.lean) · [Numerical checks](checks.txt)

Fix a column $k$ of Pascal's triangle and vary the row $2k\le n<k^2$. Look at primes between $k/2$ (excluded) and $k/2+H$ (included). A prime is missed when it does not divide $\binom nk$.

The [published window question](https://isitsolved.com/conjectures/IIS-N-00003) asks for at least one divisor in every row. This note asks a related distribution question of its own. **How many rows miss many primes, and where do those rows occur?**

## Main example

Take $H=k^{3/4}$. As $k$ grows, the number of rows missing at least $k^{5/8}/\log k$ primes is asymptotic to **two thirds of k**. Among those rows the fraction with $n\le z k^{9/8}$ tends to

$$
3z^2-2z^3\qquad (0\le z\le 1).
$$

For example, the first quarter of that scale contains a limiting share of $5/32$. This is the cumulative distribution function of a Beta(2,2) variable.

At the original width $H=\sqrt{k}\log k$, for a density-one set of columns, the count of rows missing at least $\sqrt{k}/\log k$ primes is asymptotic to $\frac23\sqrt{k}(\log k)^3$. In this case the same distribution applies on the scale $k\log k$.

## What gives rise to the constant?

A missed prime must lie very close to a multiple relation $jp\approx n$. For the rows that matter there is just one possible integer $j$. As the row varies, the length of the interval of missed primes rises and then falls linearly. Adding the widths above a threshold across all of these triangles gives the factor $2/3$. A separate exponential sum estimate bounds the rows for which multiple relations could compete.

[The paper](PROOF.md) gives the full exponent range, the fixed-share law and the proof. It builds on [Dev Singh's short-window analysis](https://isitsolved.com/journal/2612.01011/iis-n-00003-a-prime-in-k-2-k-2-sqrt-k-log-k-divides), including the earlier exact rule for the maximum in prime-rich windows. It uses [Guth and Maynard's prime interval estimates](https://arxiv.org/abs/2405.20552).

## Scope and verification

This is an AI-generated mathematical argument for independent review. No claim of priority is made. [Erdős #1094](https://www.erdosproblems.com/1094) and the all-columns assertion of IIS-N-00003 remain outside the result.

Run with Lean 4.36.0 and Node.js 24. No Mathlib or npm packages are needed.

    lean Geometry.lean
    node check.cjs

Lean checks the translation into integer intervals under the stated hypotheses, containment in a dyadic interval, its realization, and the exact polynomial identity for reciprocal-integer thresholds. It prints the axioms used. **The analytic proof is written mathematics.** It has not been formally verified or peer reviewed.

The program checks a sweep over Lucas intervals against direct factorial valuations on every eligible row for columns 32 through 140. It then sweeps six larger examples at H equal to the integer part of k to the power 0.6. The last table evaluates the limiting model separately. Its convergence tests the summation only. The raw finite examples need not obey asymptotic formulas.
