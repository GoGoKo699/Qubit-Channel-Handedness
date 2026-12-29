# Optimal product probes with full joint readout

Consider one three-call block of the shared-axis example with equal priors and predetermined product inputs. Write $`D`$ for the difference of the two rotation-averaged output density matrices in units of $`t^3/40`$. Then ideal storage achieves

```math
P_{\mathrm{id}}=\frac12+\frac{t^3}{20}A,\qquad
A=\max_{0\le r\le1}\left(4\sqrt{r(1-r)}+\sqrt{r(37-34r)}\right)
\approx 5.168263928.
```

Indeed the ideal measurement projects onto the positive and negative spectral subspaces of $`D`$, with arbitrary guesses on its kernel. The objective is $`\lVert D\rVert_1/8`$. Convexity in each probe restricts attention to unit Bloch vectors. The optimal three vectors have equal mutual dot products, a conclusion derived below without a symmetry assumption on the probes.

## A family that attains the result

Give the three probes a common height $`\sqrt{1-r}`$ and azimuths spaced by 120 degrees. Their mutual dot product is $`C=1-3r/2`$. Put $`L=\sqrt{r(1-r)}`$ and $`E=\sqrt{r(37-34r)}`$. The four nonnegative eigenvalue magnitudes, counting one from each opposite pair, are

```math
8L,\quad 8L,\quad 2E+10L,\quad 2E-10L.
```

The [exact calculation](../verification/verify_ideal.py) verifies the characteristic polynomial. The last entry is nonnegative since $`4E^2-100L^2=12r(4-3r)`$. Hence the objective is $`4L+E`$. Strict concavity gives a unique maximizer. Its derivative changes sign between $`1/2`$ and $`37/68`$, where the two square roots have derivatives of opposite sign. Squaring the stationary equation on this interval gives

```math
816r^3-1704r^2+1163r-259=0.
```

The root lies between 0.52525 and 0.52526. In particular $`427\lt (4A)^2\lt428`$, by bounding the two radicals separately.

## A certificate covering arbitrary triples

Let $`a,b,c`$ denote the three pairwise dot products. Introduce the symmetric coordinates

```math
C=\frac{a+b+c}{3},\qquad V=\frac{(a-C)^2+(b-C)^2+(c-C)^2}{6},
\qquad W=\frac{(a-C)(b-C)(c-C)}2.
```

The Gram matrix gives $`-1/2\le C\le 1`$ by testing the all-ones vector. Its compression to the perpendicular plane has eigenvalues $`1-C\pm 2\sqrt V`$, as follows from the trace and determinant in the basis proportional to $`(1,-1,0),(1,1,-2)`$. The centered dots are the roots of $`z^3-3Vz-2W`$, so its discriminant gives

```math
|W|\le V^{3/2}\le (1-C)V/2.
```

Every term of $`D`$ contains three Pauli matrices. Simultaneous spin reversal, conjugation followed by $`Y^{\otimes 3}`$, negates $`D`$. Write the eigenvalues as $`\pm x_i`$ with $`x_i\ge0`$, for $`i=1,\ldots,4`$. Let $`m_j`$ be the elementary symmetric functions of $`x_i^2`$, and $`d=\prod_i x_i`$. The following two identities follow by expanding the characteristic polynomial as described below. Here $`G`$ denotes the Gram matrix.

```math
\begin{aligned}
m_1&=\tfrac{32}{3}(14+11C-25C^2-11V),\\
d&=\tfrac{1024}{9}(1+2C)\big(\det G+(1-C)^2-4V\big).
\end{aligned}
```

The second expression is nonnegative by the compression bound, which fixes the square root of $`m_4`$. Define

```math
\begin{aligned}
U&=(S-m_1)^2/4-m_2+2d,\\
B&=m_3+(S-m_1)d,\qquad Q=U^2-4SB.
\end{aligned}
```

Expansion factors $`16Q`$ into four monic linear factors in $`S`$, one for each root

```math
(x_1+i x_2+j x_3+ij x_4)^2,\qquad i,j\in\{-1,1\}.
```

The largest root is the squared sum of the four magnitudes. Every other root is at most $`2m_1\lt427`$ by Cauchy–Schwarz on the larger of the two pair sums. Therefore at $`S=(4A)^2`$ it suffices to prove $`Q\ge0`$.

Fix $`C,S`$. The polynomial $`U`$ is affine in $`V,W`$, and the only terms of degree above one in $`B`$ are

```math
-\tfrac{409600}{729}\big(3(11C+7)V-4W\big)^2.
```

Thus $`Q`$ is convex in those two variables. Write $`g_V,g_W`$ for its partial derivatives at $`V=W=0`$. Throughout the rectangle $`-1/2\le C\le1`$, $`427\le S\le428`$, both polynomials

```math
g_V\pm(1-C)g_W/2
```

are positive. The exact coefficient check below proves this. Consequently $`g_V V+g_W W\ge0`$ by the centered-dot inequality. The tangent plane bounds $`Q`$ below by its value for equal mutual dots at the same $`C`$. That value is nonnegative by the explicit family, as required.

## Exact polynomial checks

The [SymPy script](../verification/verify_ideal.py) starts from the Pauli tensor and uses rational arithmetic. Each $`m_j`$ is an orthogonal invariant. Proper rotations conjugate all three outputs, and negating all probes leaves every bilinear term unchanged. A polynomial invariant of three real vectors under orthogonal transformations is a polynomial in their pairwise scalar products. This also follows by averaging each monomial over orthogonal frames and pairing indices. Each $`m_j`$ uses $`2j`$ factors of $`D`$, hence has degree at most $`2j`$ in the dot products after setting the three lengths to one. Permuting the probes permutes the output registers. The elementary symmetric polynomials in the dots have degrees one, two and three and are polynomials in $`C,V,W`$ of those same weighted degrees. Thus the 41 monomials $`C^i V^j W^k`$ with $`i+2j+3k\le8`$ suffice for every coefficient.

The script evaluates rational unit triples and verifies rank 41 over the rationals. Full rank makes interpolation an identity check. It then checks the regular spectrum, the formulas for $`m_1,d^2`$, the signed-sum factorization and the affine and quadratic terms. For the two derivative polynomials it substitutes $`C=(3u-1)/2,S=427+v`$ and uses the Bernstein basis of degrees six and three on the unit square. The monomial $`u^k v^\ell`$ contributes coefficient

```math
\frac{\binom{i}{k}\binom{j}{\ell}}{\binom{6}{k}\binom{3}{\ell}}
```

at index $`(i,j)`$, with zero contribution when an upper index is too small. The two minimum coefficients are $`34950867704/45`$ and $`2803909432/5`$. The basis functions are nonnegative and sum to one. This proves positivity on the entire rectangle.
