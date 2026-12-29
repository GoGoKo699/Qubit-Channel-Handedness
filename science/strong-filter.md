# Closing the classical endpoint

Write $`D=40\Delta/t^3`$, using the tensor $`T`$ so $`D=(2/3)T_{ijk}\sigma_i\otimes\sigma_j\otimes\sigma_k`$. Consider pure probes and a normalized first-stage branch with filter strength $`q`$, axis $`n`$ and memory visibility $`\lambda`$. Use the following coordinates in radians.

```math
\begin{aligned}
y,z&=(\pm\sin a,0,\cos a),\\
x&=(\sin b,\cos b\sin c,\cos b\cos c),\\
n&=(\cos d,\sin d\sin e,\sin d\cos e).
\end{aligned}
```

Set $`a_0=\arcsin\sqrt{3/8}`$ and $`c_0=\arctan 3`$. For $`0.88\le q\le1`$, $`0\le\lambda\le7/8`$ and

```math
\max\{|a-a_0|,|b|,|c-c_0|,|d|\}\le0.079
```

the trace norm of the branch difference in $`D`$ units, divided by eight, is at most $`9/2`$, uniformly in $`e`$. The bound also holds near $`-c_0`$ by reflection of the second coordinate. Such a reflection conjugates all three qubits complexly up to local unitaries and an overall sign on the difference. Negating the filter axis leaves the norm unchanged by spin reversal of all three qubits.

## Cost of retaining some coherence

Contract the first index of $`D`$ with the frame $`n,n_1,n_2`$ to obtain three Hermitian operators $`A,B,C`$ on the last two qubits, with $`n_1\times n_2=n`$. In the eigenbasis along $`n`$ the branch difference is $`L+E`$ with

```math
L=\begin{pmatrix}(q+\lambda)A&0\\0&(q-\lambda)A\end{pmatrix},
\qquad
E=\lambda\sqrt{1-q^2}\begin{pmatrix}0&B-\mathrm i C\\ B+\mathrm i C&0\end{pmatrix}.
```

The classical-first-gap bound gives $`\lVert L\rVert_1/8\le(9/2)q`$. In an eigenbasis of $`L`$ respecting the blocks, write its eigenvalues as $`l_i`$. Take Hermitian involutions $`P=\mathrm{sign}(L+E)`$ and $`F=\mathrm{sign}(L)`$, assigning either sign on a zero eigenspace. Then

```math
\mathrm{Tr}((F-P)L)
=\frac14\sum_{ij}(|l_i|+|l_j|)|P_{ij}-F_{ij}|^2.
```

This follows from the unit row and column norms. Since $`\mathrm{Tr}(FE)=0`$, completing the square in each entry of $`P-F`$ gives

```math
\lVert L+E\rVert_1-\lVert L\rVert_1
\le\sum_{ij}\frac{|E_{ij}|^2}{|l_i|+|l_j|}.
```

We prove below that $`A`$ is invertible here. Drop from each denominator the contribution of the second block. The pair operators are real symmetric in the singlet and Cartesian triplet basis, so the resulting sum of squared moduli gives

```math
\frac{\lVert L+E\rVert_1-\lVert L\rVert_1}{8}
\le (1-q)\frac{(1+q)\lambda^2}{4(q+\lambda)}
\,\mathrm{Tr}\big[|A|^{-1}(B^2+C^2)\big].
```

The trace is less than $`21.9`$ throughout the box. Multiplying by the prefactor after $`1-q`$, which increases in $`\lambda`$ and decreases in $`q`$, gives less than $`4.491`$ at $`q=0.88,\lambda=7/8`$. This proves the claim and gives strict slack for $`q\lt1`$.

## Certificate for the trace

The [integer check](../verification/check_endpoint.py) uses five rational coordinates. Take $`\alpha=2\arctan(171/500)`$, $`\gamma=2\arctan(18019/25000)`$, $`x_*=(0,\sin\gamma,\cos\gamma)`$ and $`h=(0,\cos\gamma,-\sin\gamma)`$. Let

```math
a=\alpha+2\arctan p,\qquad
x=\frac{(1-r^2-s^2)x_*+2r e_1+2s h}{1+r^2+s^2}.
```

Use as frame rows $`n,n_1,n_2`$ the rows of

```math
\frac{1}{1+u^2+v^2}
\begin{pmatrix}
1-u^2-v^2&2u&2v\\
-2u&1-u^2+v^2&-2uv\\
-2v&-2uv&1+u^2-v^2
\end{pmatrix}.
```

The whole angular box maps into $`[-0.04,0.04]^5`$ in $`p,r,s,u,v`$. Indeed the two center-angle errors are less than $`10^{-5}`$ by the half-angle formulas. Thus $`|p|`$ and $`\sqrt{u^2+v^2}`$ are at most $`\tan(0.07901/2)\lt0.04`$. The two stereographic coordinates $`r,s`$ are projections of $`x`$ on $`e_1,h`$ divided by $`1+x\cdot x_* = 1+\cos b\cos(c-\gamma)`$. Each has absolute value at most $`0.07901/[1+(1-0.07901^2/2)^2]\lt0.04`$.

For a two-qubit Pauli correlation matrix $`M`$, use the singlet $`|s_0\rangle`$ followed by $`-\mathrm i(\sigma_j\otimes I)|s_0\rangle`$. Direct multiplication gives its operator in this basis as

```math
\begin{pmatrix}
-\mathrm{Tr}M & w^{\mathsf T}\\ w&(\mathrm{Tr}M)I_3-M-M^{\mathsf T}
\end{pmatrix},\qquad w_i=\varepsilon_{ijk}M_{jk}.
```

With common denominator proportional to $`(1+p^2)^2(1+r^2+s^2)(1+u^2+v^2)`$, the three matrices and their denominator have numerator and denominator degrees at most $`(4,2,2,2,2)`$ in the five coordinates. Bisect each coordinate at zero. On each smaller box the script converts these polynomials to tensor-product Bernstein form by exact interpolation on equispaced nodes in each variable. All denominator coefficients are positive. Hence $`(A,B,C)`$ is a convex combination of the coefficient triples $`(A_j,B_j,C_j)`$ after division by the corresponding denominator coefficient. The weights are the Bernstein basis products times those denominator coefficients, normalized to sum to one.

Fix $`A_*`$ at the center of the smaller box. For each of the $`32\cdot5\cdot3^4=12960`$ triples, the script finds a symmetric rational matrix $`Y_j`$ satisfying

```math
\begin{aligned}
Y_j&\succ0,\qquad A_*A_j+A_j A_*-A_*^2-Y_j^2\succ0,\\
\mathrm{Tr}\big[Y_j^{-1}(B_j^2+C_j^2)\big]&\lt219/10.
\end{aligned}
```

A floating-point square root supplies a candidate. The proof uses only the integer checks after denominators are cleared, by successive Schur complements for positivity and Cramer's rule for the trace.

Take the same convex combination $`Y`$ of the $`Y_j`$. Operator convexity of the square gives $`Y^2\preceq A_* A+A A_*-A_*^2\preceq A^2`$, the last inequality by $`(A-A_*)^2\succeq0`$. Thus $`0\prec Y\preceq|A|`$ by monotonicity of the matrix square root. In particular $`A`$ is invertible. The trace with $`|A|^{-1}`$ is at most that with $`Y^{-1}`$. The latter trace is jointly convex in $`Y,B,C`$, since each summand is a sum over columns of expressions $`b^{\mathsf T}Y^{-1}b=\max_z(2b^{\mathsf T}z-z^{\mathsf T}Yz)`$. The vertex inequalities therefore imply the asserted uniform bound.
