# The cost of reliable discrimination

A nonzero signed volume can be extremely small. We ask for two-thirds success for every known nominal channel at [orbit distance](README.md) at least $`\delta`$, allowing the receiver to depend on that channel. Count full blocks of $`b`$ uses. The constants below are independent of the separation promise. All asymptotics concern sufficiently small positive $`\delta`$.

## Results

Let $`d=6`$ for shared frames and $`d=9`$ for independent frames. For $`b\lt d`$ the worst-case number of blocks is infinite. For any **fixed** $`b\ge d`$ it is

```math
N(b,\delta)=\Theta_b(\delta^{-2d}).
```

For independent frames, or for shared frames restricted to channels with symmetric $`M`$, there is a sharper, **uniform** statement for every $`b\ge d`$,

```math
N(b,\delta)=\Theta\!\left(\max\{1,(b\delta^2)^{-d}\}\right).
```

The latter shared-frame minimax quantity ranges only over the symmetric subclass. We do not infer the same uniform upper bound for general nonsymmetric shared-frame channels.

## A guaranteed signal for fixed blocks

The orbit distance changes by at most twice the size of a perturbation, by the triangle inequality and orthogonality of both frame action and mirror. This fact holds in the ambient real coordinate space. Thus a point at distance at least $`\delta`$ lies at least $`\delta/2`$ from any point whose mirror can be obtained by rotations.

For independent axes, use the [signed singular basis](thresholds.md#independent-axes). Setting one component of $`v`$ to zero makes the two orbits coincide. So does making two singular values equal in magnitude by changing one signed entry. Hence every component magnitude and every gap of singular values is at least $`\delta/2`$. A gap of their squares is at least the square of the gap. The product formula gives $`|P_9|\ge(\delta/2)^9`$. The same reasoning with ordinary eigenvalues gives $`|P_6|\ge(\delta/2)^6`$ on symmetric shared-frame channels. None of the perturbations used for this distance argument need be physically implemented.

In general shared frames, write $`A=\lVert a\rVert`$ and $`V=\lVert v\rVert`$ as in the [classification](thresholds.md#shared-axes). We have $`V\ge\delta/2`$ by the identity rotation. If $`A\le\delta/(4\sqrt2)`$, removing the skew part costs $`\sqrt2 A`$ and leaves distance at least $`\delta/2`$. Thus $`P_6(S,v)`$ still has magnitude at least $`(\delta/4)^6`$.

Otherwise both $`A,V`$ are bounded below by constants times $`\delta`$. Suppose all three lower-degree witnesses have magnitude at most $`\delta^6`$. Put $`w=a\times Sa`$. Decomposing along and perpendicular to $`v`$ and applying the vector triple-product identity gives

```math
V\lVert w\rVert
\le |p_4|+|p_2|\lVert Sa\rVert+|p_3| A.
```

The channel maps the unit ball into itself, so $`\lVert M\rVert_{\mathrm{op}}\le 1`$ by testing antipodal inputs. In particular $`A`$ and the norm of $`S`$ are bounded. Write $`n=a/A`$. The component of $`Sn`$ perpendicular to $`n`$ has norm $`\lVert w\rVert/A^2=O(\delta^3)`$, and $`|n\cdot v|=|p_2|/A=O(\delta^5)`$. A half-turn about $`n`$ fixes the skew part. In coordinates separating $`n`$ from its plane, it reverses only the off-diagonal blocks of $`S`$. It therefore matches the mirror within $`O(\delta^3)`$, contradicting the separation for sufficiently small $`\delta`$.

At least one of the fixed list of witnesses consequently has magnitude bounded below by a constant times $`\delta^d`$. Choose it using the known template. Average its bounded [Pauli scores](receiver.md) from the first $`d`$ slots of independent blocks and take the sign. Chebyshev's inequality gives the fixed-block upper bound.

## More slots in the same frame

Consider either the independent-frame determinant on all $`(M,v)`$ or the shared-frame determinant on $`(S,v)`$ with $`S`$ symmetric. Call the polynomial $`P`$. Its Euclidean Laplacian on this space commutes with the rotations and the mirror. The Laplacian is therefore an odd invariant of degree at most $`d-2`$. The divisibility proofs in the [threshold theorems](thresholds.md) force it to vanish. In particular $`P`$ is harmonic. For symmetric matrices the Euclidean metric here is the Frobenius metric, counting both off-diagonal entries.

Orient $`P`$ to be positive at the nominal point $`x`$. The zero-set characterization and orbit distance give positivity in the open ball of radius $`\delta/2`$ about $`x`$. For any point $`z`$ within $`\delta/4`$ of $`x`$, its ball of radius $`\delta/4`$ lies in the larger ball up to the boundary. By the harmonic mean value property, integrating the positive polynomial over these balls gives

```math
0\lt P(z)\le 2^m P(x),
```

where $`m`$ is the dimension of the real parameter space. The coefficient norm and supremum norm on the unit ball are equivalent for polynomials of degree at most $`d`$ in fixed dimension. Apply this to $`P(x+\delta u/4)`$. Every derivative tensor of order $`j`$ at the center has norm at most $`C P(x)\delta^{-j}`$. The same absolute bound holds at every rotated point of either sign. The estimate stays valid near repeated eigenvalues.

Split the slots as evenly as possible into $`d`$ groups. Let $`z_i`$ denote the average Pauli estimate in group $`i`$, symmetrizing matrices for the symmetric case. Conditional on the current point $`z`$, the errors $`e_i=z_i-z`$ are independent with zero mean and second moments at most $`C/b`$, since group sizes are at least $`b/(2d)`$. Use the symmetric multilinear form $`B`$ with diagonal $`B(z,\ldots,z)=P(z)`$. It is obtained by averaging the monomial assignment in the receiver over all slot-group permutations.

The estimate $`B(z_1,\ldots,z_d)`$ has conditional mean $`P(z)`$. For a given subset of $`j`$ error slots, its expansion contains a contraction of those errors with the $`j`$th derivative tensor at $`z`$ divided by $`d!/(d-j)!`$. This follows by differentiating the diagonal identity. Independence and the derivative bound show that its second moment is at most $`C P(x)^2(b\delta^2)^{-j}`$. Different subsets are orthogonal in expectation since an unpaired error has mean zero. Accordingly,

```math
\mathrm{Var}(B(z_1,\ldots,z_d))
\le C P(x)^2\sum_{j=1}^{d}(b\delta^2)^{-j}.
```

The conditional mean is constant under rotation, so averaging the frame contributes no extra variance. Taking the sign after averaging independent blocks proves the stated uniform upper bound.

## Why a quantum memory cannot improve the worst-case order

Take the last [example](thresholds.md#physical-examples) with unscaled coordinates $`x_0`$. The two orbit distances at this real point are strictly positive. For each model choose $`t=\delta/\Delta(x_0)`$. Homogeneity gives exactly the target distance, and small enough $`\delta`$ makes the entire family physical. The [degree argument](thresholds.md#degree-counts-calls) proves blindness below $`d`$. To handle many blocks we give the tester even more information than the black box supplies.

Number the twelve real channel coordinates by $`j`$. Fix small $`r\gt0`$ so that each affine point $`\pm r e_j`$ is a channel. Such a choice exists by the positive-definite depolarizing Choi matrix. At any rotated point $`z`$ of either template, choose a classical label and apply the corresponding fixed channel,

```math
\Pr(j,s\mid z)=\frac{1+12s z_j/r}{24},
\qquad s=\pm 1,\qquad \mathcal E_{s r e_j}.
```

All probabilities are positive for small enough $`\delta`$. The mean of the label vectors $`s r e_j`$ is exactly $`z`$, so this mixture implements the channel on arbitrary entangled inputs. Draw the labels independently conditional on each block's point. Given the full label transcript the tester can be simulated by known operations. Even a coherent adaptive circuit can have no greater discrimination power than access to the labels themselves.

Compare the two one-block label laws with the uniform product law. Their densities are

```math
L_\pm=\mathbb E_{\pm}\prod_{i=1}^{b}(1+u_i),
\qquad u_i=12 s_i z_{j_i}/r.
```

Expectation averages the frame draw at the indicated sign. Each $`u_i`$ has magnitude at most $`C\delta`$ and zero mean over its uniform label for a fixed frame. It also has zero mean over the frame for a fixed label. Indeed the displacement averages to zero, and in the shared case the diagonal template has trace zero. Independent rotations give zero matrix mean directly. Jensen's inequality for the exponential and $`\log(1+u)\ge u-Cu^2`$ for small $`u`$ give $`L_\pm\ge\exp(-C b\delta^2)`$ pointwise.

Expand each product over subsets of slots. Terms indexed by different subsets are orthogonal under the uniform product law by averaging any unpaired label. The two expansions agree on subsets smaller than $`d`$ by moment matching. Each size-$`k`$ term is bounded in magnitude by $`(C\delta)^k`$. When $`b\delta^2\le1`$ this gives

```math
\mathbb E_{\mathrm{unif}}(L_+-L_-)^2
\le4\sum_{k=d}^b \binom{b}{k}(C\delta^2)^k
\le C'(b\delta^2)^d.
```

For the last step use $`\binom{b}{k}\le b^k/k!`$ and sum the exponential tail. The density floor bounds the chi-square divergence $`\mathbb E_{\mathrm{unif}}[(L_+-L_-)^2/L_-]`$ by the same order. For $`N`$ independent blocks, one plus this divergence raises to the $`N`$th power by multiplying likelihood ratios. Total variation is at most half the square root of the resulting divergence, by Cauchy–Schwarz. Two-thirds success needs total variation at least one third. This forces $`N=\Omega((b\delta^2)^{-d})`$ in the indicated regime. Otherwise at least one block is necessary.

The lower bound applies even to the symmetric subclass under shared frames. For each fixed admissible length the bounds therefore match in both models. For growing lengths they match in the two settings covered by the harmonic argument.
