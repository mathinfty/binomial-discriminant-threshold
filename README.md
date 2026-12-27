# The first loss of total positivity for the reduced binomial discriminant

[Read the paper](sharp.pdf) · [TeX source](sharp.tex) · [Reproduce the checks](CHECKS.md) · [Literature and scope](LITERATURE.md)

For each degree $n$ let $N=\binom n2$, $L=\binom n3$, and write

$$
P_n(q)=\frac{\operatorname{disc}_X\sum_{k=0}^n\binom nk q^{\binom k2}X^k}
 {n^n q^{2L}(1-q)^N}=\sum_{j=0}^L d_j q^j.
$$

Extend $d_j$ by zero. Let $R_n$ be the largest order through which **every** minor of the Toeplitz matrix $(d_{b-a})_{a,b\in\mathbb Z}$ is nonnegative. An earlier [companion paper](https://github.com/mathinfty/binomial-discriminant-minors/tree/8f635a44edcddf79d7cfd4d9332a8cdb50dbbc5b) proves linear growth. This preprint determines the threshold to an error tending to zero **inside the floor**, then follows the signs of consecutive minors beyond it.

## The integer sequence

Let $\zeta=-2.3381074\ldots$ be the largest real Airy zero. Theorem 1.1 gives

$$
\begin{aligned}
s(n)={}&An+B\sqrt n-\zeta(An)^{1/3}+C\log n+D\\
 &-\frac{\zeta B}{3A^{2/3}}n^{-1/6}
  +\frac{2\zeta^2}{15A^{1/3}}n^{-1/3},\\
R_n={}&\left\lfloor s(n)+\frac{E\log n+O(1)}{\sqrt n}\right\rfloor .
\end{aligned}
$$

| Coefficient | Value | Source |
|---|---:|---|
| $A$ | 0.12209834880199… | Critical variance and first collision height |
| $B$ | 0.95967380035161… | First variation of the variance and the Fisher zero |
| $C$ | 0.80775774297929… | Quartic logarithmic term of the critical discriminant |
| $D$ | approximately −4.92826578845 | Regular part of the limiting determinant, numerical estimate |
| $E$ | 0.40755286492856… | Next logarithmic correction |

The paper gives analytic definitions for all five constants. Interval arithmetic verifies the displayed digits of $A,B,C,E$. The proof uses no assumption on the arithmetic nature of $A$.

* Each sufficiently large integer occurs **eight or nine times**. The limiting proportion of runs of length nine is $1/A-8$.
* The simpler rule $\lfloor s(n)\rfloor$ eventually misses only by one from below. The number of misses up to $X$ is asymptotic to $2E\sqrt X\log X$. Including the term with $E$ reduces the upper bound to $O(\sqrt X)$.
* Section 9 gives an expansion with constant coefficients through $n^{-5/6}$. Theorem 8.1 uses two finite arcsine averages to reduce the uncertainty inside the floor to $O(n^{-4/3}\log n)$.

## Which signs fail?

Write $\Delta_r(j)=\det(d_{j+a-b})_{0\le a,b<r}$ with $0\le j\le L$. Near the first failure, all negative indices form a single interval, possibly empty. At $r=R_n+1$, the count of negative indices divided by $n^{3/2}$ has the limiting distribution

$$
\frac{4}{y_*}\sqrt{U(1-U)},\qquad U\ \text{uniform on}\ [0,1],
$$

with $y_*=7.40415182\ldots$ in the normalization of the paper. Theorem 1.3 also gives the sign and width distributions on compact subintervals of $A<r/n<0.190596540897\ldots$. Failure of total positivity through an order need not be witnessed by a negative consecutive minor of exactly that order.

The argument removes the closest conjugate pair of zeros of the tilted transform before deforming the Fourier integral. The remaining insertion is a product of two characteristic polynomials in a Gaussian matrix integral. Controlling its expectation with signs is essential near the two neighboring Hermite zeros.

## Scope

All threshold statements are asymptotic. There is no explicit starting degree, and a floor with a vanishing error may still have two possible values near an integer. The exact table in the companion paper ends at degree 64. The finite approximation in Theorem 8.1 disagrees with that table in ten small degrees, listed in [CHECKS.md](CHECKS.md).

[Sokal's Conjecture 2](https://semflajolet.math.cnrs.fr/wp-content/uploads/2022/03/Sokal-slides-IHP.pdf#page=34) asks for strict log-concavity for every degree. This paper gives a substantially stronger property in sufficiently large degree. It leaves the all-degree question open. Coefficientwise Hankel total positivity across different polynomials is a separate conjecture.

This is an AI-assisted mathematical preprint. It has not been peer reviewed or formally verified. The paper specifies its dependencies on the companion manuscripts, including the [critical limit](https://github.com/mathinfty/pearcey-collision-divisor/tree/bfcb5c521cd32cafbe094ec9c91424851d33dd06) and the [collision levels](https://github.com/mathinfty/pearcey-collision-levels/tree/4c0ba0b2f6bbeca38ee3978112d391b91ef84442).
