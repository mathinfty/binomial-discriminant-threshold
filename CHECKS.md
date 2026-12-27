# Reproduction and scope of the checks

The manuscript is the source of the mathematical arguments. The scripts check different parts of the calculation. No finite test certifies a theorem about all sufficiently large degrees.

The recorded runs used Python 3.11.0, python-flint 0.9.0, SymPy 1.14.0 and mpmath 1.3.0. Use ordinary Python with assertions enabled. Build the paper with Tectonic. From the repository directory run

```sh
python -m pip install python-flint==0.9.0 sympy==1.14.0 mpmath==1.3.0
python constants.py
python algebra.py
python contour.py
python contacts.py
python constant_term.py 128 192 270
python correction.py 96 128
python finite.py
tectonic sharp.tex
```

The two runs with more than 90 spatial zeros can take several minutes. The scripts use local arithmetic only. The PDF and TeX in this revision were built and inspected together.

## Interval arithmetic and exact identities

**constants.py** works at 320 bits. Section 11 derives the Fourier quadrature error, the bisection for the positive zero of the real auxiliary function and the Taylor remainder for the zero-field integral. The last step contracts a complex ball at the first Fisher zero. Identification as the closest collision uses the cited strip classification. The check for the second height uses the enclosure from the [separate integer certificate](https://github.com/mathinfty/pearcey-collision-levels/tree/4c0ba0b2f6bbeca38ee3978112d391b91ef84442). A few digits of the resulting enclosures are

```text
V       0.00890879881739624480289…
V1      0.00481161554345680988773…
A       0.12209834880199364354275…
B       0.95967380035161122845199…
C       0.80775774297929160205324…
E       0.40755286492856443590534…
A_diam  0.19059654089700 +/- 9.61e-16
```

**algebra.py** checks the inverse phase correction by solving its two linear equations, expands the log amplitudes independently, and checks the field variation at a simple zero. It generates the first three displacements of the Fisher zero from the Stirling series, verifies the coefficient $E$, substitutes into the fourth Airy equation, inverts both contact equations through degree six, and checks the signed functional on a generating function. The comparisons use symbolic identities.

## Numerical diagnostics

**contour.py** checks the Gaussian determinant normalization using moments through matrix size 20. It also checks real and complex Hermite estimates by recurrence through size 4096 and independently solves a nonquadratic contour problem by collocation. Recorded relative error in the moment comparison was below $2\cdot10^{-48}$. The edge residual was below $3\cdot10^{-19}$ and the slope difference below $3\cdot10^{-12}$.

**contacts.py** works directly with the Gaussian recurrence and perturbations of the original integration weight. It checks the two optimal phases and the coefficient

$$\Lambda_*=\frac{3\zeta^3}{175}-\frac{9}{560}\simeq -0.235188684827409.$$

At size 16384 the two finite inversion values were −0.2349064255 and −0.2349064370. The five cubic or quartic perturbation tests at that size had absolute residuals below 0.039. These are convergence checks.

**constant_term.py** uses the three input finite parts $E_2,E_3,E_4^*$ computed in [the critical discriminant paper](https://github.com/mathinfty/pearcey-collision-divisor/tree/bfcb5c521cd32cafbe094ec9c91424851d33dd06), using 112 real zeros and order 10 in that paper's `critical_pearcey.py`. It starts each positive spatial root by Newton iteration in the even power series and propagates Taylor coefficients via $w'=p$ and $p'=-3w/64-3Zp/32-2p^3$. For the coefficient of order $j$ in $p^2$ the tail is fitted with powers starting at $K^{-(j-3)/2}$ in the number $K$ of labels. Degrees above 21 use the raw partial sums. The script also checks the vanishing trace of Section 3 at powers 6 through 21.

At 128 labels, cutoff 192 and 270 working decimal places the order-12 fit gave $D$ near −4.92826578845326 by direct summation and −4.92826578845337 after mapping the strip to the unit disk. Both methods use the same input coefficients. A direct power series at zero alone would require an adequate disk of convergence. The strip map avoids this assumption. The tail fit and truncation errors are uncontrolled.

**correction.py** estimates the regular next term of Section 9. It subtracts the continuous cell integrals before extrapolation. At cutoff $K$, the quantities subtracted from the four sums of first variations of $L_j$ are, in order,

$$
\frac23K^{3/2} A'_1+2\sqrt K B'_1,\quad
K A'_2+B'_2\log K,\quad
2\sqrt K A'_3,\quad
A'_4\log K,
$$

with all derivatives at zero. The two terms of exponent $-1$ include the constant $-2C'(0)$ from the moving lower cutoff. For the two terms of exponent $-3/2$ we separately add the finite parts of $b_2$ and $a_4$, about 0.001491202516925 and 0.011425173708138. At 96 labels and degree 128 the fitted values were

| Fit size | $E_0$ | $\Re M_2$ | $\Im M_2$ |
|---:|---:|---:|---:|
| 6 | 1.65940492678 | −2.43799955078 | −3.25617297212 |
| 9 | 1.65940492682 | −2.43799955078 | −3.25617297211 |
| 12 | 1.65940492682 | −2.43799955078 | −3.25617297211 |

**finite.py** obtains the critical zero by Newton iteration on the finite sum. It reduces the reciprocal polynomial at complex arguments to a polynomial in $X+1/X$ and propagates second derivative data through the Euclidean algorithm for the discriminant. The same midpoint quadrature with 24 and 48 angular nodes, at two bit precisions, gave changes of at most $3.6\cdot10^{-15}$ in the floating-point thresholds over degrees 4 through 64.

The reference orders in the script are copied from [orders.txt](https://github.com/mathinfty/binomial-discriminant-minors/blob/8f635a44edcddf79d7cfd4d9332a8cdb50dbbc5b/orders.txt). Their original certification used an independent coefficient reconstruction, ball computations of the minors and selected exact determinants. The new floor comparison disagrees at $4,6,8,10,12,15,18,21,28,48$, always one too small. None of these comparisons sets a lower limit on the validity of the asymptotic theorems.

The following larger-degree runs computed the finite averages only. For a single row, for example, run `python -c "import finite; finite.run(512,32,4400)"`. These rows give no certificate for the exact orders.

| Degree | Bits | Nodes | $H_n$ | $\widehat S_n$ |
|---:|---:|---:|---:|---:|
| 192 | 1440 | 32 | 37.81354958 | 44.41634661 |
| 256 | 2048 | 32 | 47.89212446 | 55.10903711 |
| 384 | 3500 | 32 | 67.26709103 | 75.46685206 |
| 512 | 4400 | 32 | 86.01695196 | 95.00755414 |
