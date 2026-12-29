# The best classical record at the first gap

Use three fixed product probes with Bloch vectors $`x,y,z`$ of length at most one. Allow an arbitrary measurement on the first output, classical side information and joint measurement of the last two outputs. In the shared-frame three-call example with equal priors the best success probability in this class is

```math
\frac12+\frac9{40}t^3.
```

A separate Pauli measurement at every slot attains the bound. The upper bound also covers entangling measurements at the last step.

## Rotation average

Strip off the scale $`t`$ and use $`S=e_1 e_2^{\mathsf T}+e_2 e_1^{\mathsf T}`$, $`a=e_1`$, $`v=e_2`$. Rotate all three objects by the same Haar rotation, conjugating the matrix. The two output Bloch vectors for input $`x`$ are $`t(Sx+a\times x\pm v)`$ in this rotated notation. Terms linear and quadratic in $`t`$ cancel in the averaged difference. Indeed $`v`$ averages to zero, $`va^{\mathsf T}`$ averages to zero by orthogonality, and the third-rank average of $`v`$ with symmetric $`S`$ vanishes. At cubic order only terms containing one of each of $`v,a,S`$ survive. A half-turn about $`e_1`$ negates $`v,S`$ and preserves $`a`$, killing all remaining odd terms.

The isotropic fourth-rank moment is

```math
\mathbb E[v_i a_l S_{jm}]
=\frac1{10}\left(\delta_{ij}\delta_{lm}+\delta_{im}\delta_{lj}
-\frac23\delta_{il}\delta_{jm}\right).
```

For example, average first over $`v`$ in the plane perpendicular to $`a`$. Its second moment there is $`(I-aa^{\mathsf T})/2`$. Substitute $`S=av^{\mathsf T}+va^{\mathsf T}`$ and use the uniform unit vector moments of $`a`$ of orders two and four, respectively the identity divided by three and the sum of three pairings divided by fifteen.

Write $`\Delta`$ for the difference of the two averaged three-qubit states in plus-minus order. With repeated indices summed,

```math
\begin{aligned}
\Delta&=\frac{t^3}{60}T_{ijk}\,\sigma_i\otimes\sigma_j\otimes\sigma_k,\\
T_{ijk}&=\sum_{\mathrm{cyc}}\varepsilon_{jkq}
\left[3(z_i y_q-y_i z_q)+x_i(z_q-y_q)\right].
\end{aligned}
```

Cycle the pairs $`(i,x),(j,y),(k,z)`$ together. To check the contraction, the placement of $`v`$ in the first slot contributes to the odd Bloch moment, before the state normalization, the expression

```math
\frac15\varepsilon_{jkq}(z_i y_q-y_i z_q)
-\frac1{15}(y_j\varepsilon_{kiq}z_q-z_k\varepsilon_{ijq}y_q).
```

Add its cycles and multiply by $`2t^3/8`$ to form the state difference.

## An attaining experiment

Choose trine unit vectors $`u,v,w`$ in the plane normal to a unit vector $`r`$. Here $`v`$ denotes a readout direction. Each pair has dot product $`-1/2`$. Prepare

```math
x=(r+r\times u)/\sqrt2,\quad
y=(r+r\times v)/\sqrt2,\quad
z=(r+r\times w)/\sqrt2 .
```

Measure the three output spins along $`u,v,w`$ respectively and report the product of the three signs. The input pair overlaps in Bloch coordinates are all $`1/4`$. In the contraction $`T(u,v,w)=T_{ijk}u_i v_j w_k`$, the terms involving $`u\cdot x`$ and its cycles vanish. Each remaining contribution is

```math
3(x\times y)\cdot\big[v(w\cdot u)-u(w\cdot v)\big]
=\frac34\lVert u-v\rVert^2=\frac94.
```

Thus $`T(u,v,w)=27/4`$. Taking one quarter of the expectation difference for this binary observable gives the claimed gain.

## Reduction to two quadratic forms

Write a first outcome effect as $`\tau(I+u\cdot\sigma)/2`$, with $`\lVert u\rVert\le1`$ and the traces $`\tau`$ summing or integrating to two. In that branch the unnormalized difference is $`\tau t^3/60`$ times the two-qubit correlation operator with matrix $`C_{jk}=u_i T_{ijk}`$. If $`s_1\ge s_2\ge s_3`$ are the singular values of $`C`$, then

```math
\left\lVert C_{jk}\sigma_j\otimes\sigma_k\right\rVert_1
=4\max\{s_1,(s_1+s_2+s_3)/2\}.
```

Indeed, proper rotations give a signed singular value decomposition. The four Bell eigenvalues are signed sums with one fixed sign parity. Their absolute values are independent of that parity, giving the displayed formula. Convexity allows unit $`u`$. We must bound both terms, because a bound on product readout alone could miss an advantage of joint readout.

Let $`X=(x^{\mathsf T},y^{\mathsf T},z^{\mathsf T})^{\mathsf T}`$ and define $`E(d)_{ij}=\varepsilon_{ijk}d_k`$. Build a symmetric nine-dimensional matrix $`H(u,v,w)`$ with zero diagonal blocks. Its block in position $`(1,2)`$ is

```math
(w\times u)v^{\mathsf T}-u(v\times w)^{\mathsf T}
+3E\big(v(w\cdot u)-u(w\cdot v)\big).
```

Use cycles for blocks $`(2,3),(3,1)`$ and transposes opposite them. Collecting terms containing $`x,y`$ and the two other pairs gives $`T(u,v,w)=X^{\mathsf T}H(u,v,w)X/2`$.

For $`s_1`$ take the absolute contraction with arbitrary unit $`v,w`$. For half the singular value sum take half the absolute contraction of $`C`$ with a proper rotation $`W`$, maximized over rotations. This follows by singular value decomposition since an overall sign covers the other determinant in three dimensions. In either case, the quantity inside the maximization is $`|X^{\mathsf T}hX|/4`$, where

```math
h=2H(u,v,w)
\quad\text{or}\quad
h=\sum_{j=1}^3 H(u,e_j,W_j).
```

Here $`W_j`$ is row $`j`$ written as a vector. We show $`\lVert h\rVert_{\mathrm{op}}\le9`$ in both cases. As $`\lVert X\rVert^2\le3`$, this bounds both terms by $`27/4`$. Summing branch norms and using the equal-prior Helstrom factor $`1/4`$ proves the upper bound.

## Integer certificate for the two matrix inequalities

The [verification script](../verification/check_classical.py) establishes the finite coefficient signs below by exact arithmetic. The following reduction explains why they cover the continuum.

Use these unnormalized representatives for the two cases, dividing the resulting $`h`$ by $`d=(1+a^2)\sqrt{1+b^2+c^2}`$.

- For the product contraction choose $`u=(a,1,0)`$, $`v=(a,-1,0)`$, $`w=(b,c,1)`$. Choose axes along the bisectors of the first two directions and their normal. The absolute value allows either sign for the third vector. Collinear first directions and coplanar triples follow by limits.
- For the rotation contraction set $`c=0`$, $`u=(b,0,1)`$ and
  $`W=\begin{pmatrix}a^2-1&2a&0\\-2a&a^2-1&0\\0&0&a^2+1\end{pmatrix}`$.
  This is the axis-angle parametrization up to the factor $`1+a^2`$, with the axis along the third coordinate. Rotate around this axis to put $`u`$ in the first and third coordinates and choose its overall sign. Orthogonal $`u`$ and the identity rotation follow by limits.

In each case put $`D=\det(81d^2 I_9-h^2)`$. Each variable enters evenly. To see this, a common orthogonal change of axes gives orthogonal similarity on $`h`$ up to its determinant sign, and swapping slots permutes blocks. Flipping one output vector changes only the global sign. In the product case reflect the second coordinate and swap the first two slots to flip $`c`$. Reflect the first coordinate and swap and negate the first two vectors to flip $`b`$. Reflecting just the first coordinate then gives evenness in $`a`$. In the rotation case reflect the first coordinate to flip both $`a,b`$ and the second coordinate to flip only $`a`$.

Consequently $`D`$ is a polynomial in $`A=a^2,B=b^2,C=c^2`$ of separate degrees at most $`18,9,9`$. Indeed, entries of $`h`$ have separate degrees at most $`2,1,1`$ before squaring and the determinant has size nine. Interpolate at squares of integers from zero through the respective degree, using only zero in the omitted coordinate. Bareiss elimination computes the determinants and also gives positive leading principal minors at the origin. Lagrange interpolation with positive common denominators cleared gives the following coefficient signs.

1. In the rotation case all coefficients in $`A,B`$ are positive.
2. In the product case replace each power $`A^i`$ by $`A^i R^{18-i}`$. For each substitution below every coefficient in $`U,V,B,C`$ is nonnegative, and all coefficients of $`U^{18-j}V^j`$ independent of $`B,C`$ are positive.

```math
(A,R)=(V,U+3V),\ (U+V,3U+V),\ (U+3V,U+V),\ (3U+V,U).
```

With nonnegative $`U,V`$ and $`R\gt0`$ these substitutions cover ratios $`A/R`$ in the four successive intervals cut by $`1/3,1,3`$ on the positive half-line, including zero. Thus $`D\gt0`$ for every finite parameter choice. At the origin the matrix is positive definite by its leading minors. No eigenvalue can cross zero along a segment from there, proving the bound after normalization. Continuity supplies the excluded limiting directions, including the trine equality case.
