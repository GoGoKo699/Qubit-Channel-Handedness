# Excluding an advantage from partial measurement

This is the computer-assisted step in the [visibility theorem](visibility.md). At $`\lambda=9/(2A)`$ let $`M`$ be the maximum of $`\lVert Y\rVert_1/8`$. To exclude a value above $`9/2`$, we bound the loss on moving from a hypothetical maximizer to a corner of its box. We fix the decision observable at the maximum. This avoids differentiating eigenvalues through degeneracies.

## Six coordinates

Use radians and set

```math
\begin{aligned}
x&=(\sin b,\cos b\sin c,\cos b\cos c),\\
y,z&=(\pm\sin a,0,\cos a),\\
n&=(\cos d,\sin d\sin e,\sin d\cos e),\qquad q=\sin f.
\end{aligned}
```

Take $`a,b,d,f`$ in $`[0,\pi/2]`$, $`c`$ in $`[0,\pi]`$ and $`e`$ in $`[0,2\pi]`$. Use the difference and sum of the last two probes as coordinate axes. Swapping those slots and reflecting the first coordinate if needed makes the first component of $`x`$ nonnegative. Reflecting the second coordinate makes its second component nonnegative. Proper frame changes give unitary conjugations. Improper ones give antiunitary conjugations with an additional overall minus sign from the alternating tensor. Both preserve the norm. The hemispherical restriction on $`n`$ follows from spin reversal. Coincident or opposite last probes follow by continuity.

The search starts with $`4\times2\times4\times1\times1\times8`$ equal boxes in coordinate order. Two types of boxes need no vertex checks.

- [Plain storage](small-filter.md) covers $`f\lt0.025`$, $`0.669\lt a\lt0.688`$, $`b\lt0.0099`$, $`1.285\lt c\lt1.304`$. The center angles are approximately 0.678526 and 1.294833.
- [Immediate measurement](strong-filter.md) covers $`f\gt1.08`$, $`0.582\lt a\lt0.736`$, $`b,d\lt0.078`$, $`1.172\lt c\lt1.327`$. Here $`\sin(1.08)\gt0.88`$.

Only boxes entirely inside the indicated regions are omitted.

## Moving a maximum to a corner

Suppose $`M\gt9/2`$. Choose an attaining tuple by compactness and fix a Hermitian contraction $`H`$ giving $`F=\mathrm{Tr}(HY)/8=M`$ there. Everywhere else $`|F|\le M`$, even on the full periodic extensions of the angles. In the formula for $`Y`$, use $`\cos f`$ as the signed transverse multiplier. A negative cosine implements an extra memory half-turn about $`n`$. A negative sine reverses the filter axis. Both give allowed norms.

Put $`r=1-\cos f`$ in this proof. At fixed probes, write

```math
F=\lambda\cos f\,F_D+q\,L(n)+\lambda r\,Q(n),
```

where the terms come from $`D,S_n,T_n`$ respectively. The function $`L`$ is linear. Extend the quadratic $`Q`$ homogeneously off the sphere. For a unit vector, $`T_n`$ is the first Pauli along $`n`$ tensored with the corresponding contraction of $`D`$. The classical bound gives $`|Q(u)|\le(9/2)\lVert u\rVert^2`$.

For fixed $`n`$ the scalar is a constant plus one sinusoid in $`f`$, with amplitude at most $`M`$. At a maximum its sine coefficient equals the amplitude times $`\sin f`$. Hence $`|q L(n)|\le Mq^2`$. Stationarity on the full sphere makes the gradient in $`n`$ parallel to $`n`$, with multiplier $`qL(n)+2\lambda r Q(n)`$. For another unit direction $`n'`$, put $`u=n'-n`$. Using $`n\cdot u=-\lVert u\rVert^2/2`$ in the exact quadratic expansion gives

```math
F(n)-F(n')\le \tfrac M2(q^2+4\lambda r)\lVert u\rVert^2.
```

Let $`h_j`$ denote angular **half** widths and a plus subscript the upper endpoint. Round $`d,e`$ to their nearest endpoints. The squared chord is at most $`h_d^2+\sin^2(d_+)h_e^2`$, by bounding the length of the path which interpolates both angles linearly.

At this rounded direction, interpolate successively in $`a,b,c,f`$. A scalar with second derivative bounded in modulus by $`K`$ lies at most $`Kh^2/2`$ above its linear interpolant on an interval of half width $`h`$. The trigonometric degrees are respectively $`2,1,1,1`$, by the pairwise form of $`D`$. Thus the derivative bounds are $`4M,M,M,M`$. For degree one use the amplitude. For degree two use

```math
F''(x)=F(x+\pi/2)+F(x-\pi/2)-\tfrac12F(x+\pi)-\tfrac32 F(x).
```

Consequently some corner has norm score at least $`M(1-B)`$, where

```math
\begin{aligned}
K_+&=\sin^2 f_++4\lambda(1-\cos f_+),\\
2B&=4h_a^2+h_b^2+h_c^2+h_f^2
+K_+(h_d^2+\sin^2 d_+\,h_e^2).
\end{aligned}
```

The [program](../verification/cover.cpp) discards a box when every corner score is strictly below $`4.5(1-B)`$. Otherwise it bisects the interval with the largest contribution. It stops with an error if the angle grid runs out. Every split preserves coverage. Caching identifies identical vertices, the periodic seam, the polar angle degeneracy and the direction-independent case $`q=0`$.

## Verifying a corner

The code forms the matrix in [the branch formula](visibility.md#arbitrary-early-information). The complex Givens and real QR steps merely propose a basis $`U`$. No eigenvalue accuracy or convergence assumption enters the bound. Recompute the transformed matrix and orthogonality defect from the proposed entries. With $`\epsilon=\lVert U^\dagger U-I\rVert_F\lt1`$,

```math
\frac{\lVert Y\rVert_1}{8}
\le \frac{\sum_{ij}|(U^\dagger YU)_{ij}|}{8(1-\epsilon)} .
```

The entry sum dominates the trace norm by the triangle inequality, and the squared inverse operator norm of $`U`$ is at most $`1/(1-\epsilon)`$.

Here are explicit arithmetic allowances for the [specified build](../verification/README.md#three-call-visibility). Use round-to-nearest binary64 with unit roundoff below $`1.12\times10^{-16}`$, gradual underflow and correctly rounded square root. The comparison adds $`10^{-7}`$ to the computed corner value.

1. The [isolating cubic](ideal.md) puts the root between 0.525252973172761 and 0.525252973172763 by substitution. Bounding the radicals gives a visibility error below $`10^{-13}`$. Angles are integer multiples of $`2\pi/2^{18}`$. Quadrant reduction is exact in integer units. On the reduced interval the Taylor remainders are at most $`0.786^{20}/20!`$. Each Horner path has fewer than 50 rounded operations, and the absolute series sums are below 2. Including argument error, each sine and cosine error is below $`2\times10^{-14}`$. Substituting these errors in the six width terms changes $`4.5(1-B)`$ by less than $`10^{-9}`$. The angle tests have slack above $`10^{-6}`$ in their underlying analytic hypotheses, including $`0.025-\sin(0.025)\gt 2\times10^{-6}`$.
2. Coordinate errors are below $`5\times10^{-14}`$. Each tensor entry adds at most three expressions of the form $`2(z_i y_l-y_i z_l)+(2/3)x_i(z_l-y_l)`$, of magnitude below 6 and error below $`10^{-12}`$ each. Allow $`4\times10^{-12}`$ per entry. The axis contraction has error below $`2\times10^{-11}`$ and magnitude below 55. Each filtered Pauli component has error below $`5\times10^{-11}`$. Adding at most nine terms, each using at most two such components, gives entry error below $`2\times10^{-9}`$ in the input to `certify`. This perturbs trace norm divided by eight by less than $`6\times10^{-9}`$ by the Frobenius bound.
3. The program checks entry magnitudes in the proposed basis and computed input against 2 and 40. Allow 2.01 and 40.01. For each real or imaginary part of a complex dot product of length eight, the error is bounded by 32 units of roundoff times the sum of absolute real products, plus $`10^{-300}`$ for underflow. Thus Gram entry errors are below $`10^{-12}`$. Its computed squared defect is below $`10^{-20}`$, giving $`\epsilon\lt2\times10^{-10}`$. The two matrix products in the numerator have total error below $`10^{-9}`$ per final complex entry. Indeed the absolute real products in the first multiplication sum to at most $`16(2.01)(40.01)`$. Propagate that error through the second multiplication and use the same dot product bound with intermediate magnitudes below 650. Summing 64 magnitudes and dividing by eight costs less than $`10^{-8}`$ including rounding. On an accepting comparison the computed score is below 4.5, so the inverse defect factor costs less than $`2\times10^{-9}`$.

The combined error is below the margin. A complete run visited 1,253,764 boxes, evaluated 2,990,938 vertices including repeats across initial boxes and used the analytic estimates on 11,287 boxes. Every remaining leaf passed the corner inequality. This excludes the assumed maximizer.
