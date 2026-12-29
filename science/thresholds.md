# The first informative block

Use the [channel experiment](README.md). A single sign labels every block. Within each block the axes are stable, so products of observations can reveal information absent from every individual observation.

## Degree counts calls

Call a real polynomial in $`(M,v)`$ **odd** if reversing $`v`$ negates its value. Call it **invariant** if it is unchanged under the allowed rotations. A known pair has a positive decision advantage in a block of $`b`$ calls if and only if some odd invariant of degree at most $`b`$ is nonzero on the nominal channel.

To see necessity, write the channel on the identity and Pauli coefficients as a matrix

```math
L(x)=\begin{pmatrix}1&0\\ v&M\end{pmatrix}.
```

The unnormalized outcome probabilities of an adaptive circuit are multilinear in the channel matrices at the slots. Each slot acts once and the known channels and instruments between slots are linear. Summing over records preserves this representation. Stopping early amounts to discarding outputs at unused slots. The argument holds with arbitrary ancillas because one may expand a system–memory operator in the four system basis matrices with memory operators as coefficients.

Average $`L(gx)^{\otimes b}`$ over a block's frame $`g`$. Every entry is an invariant polynomial of degree at most $`b`$. Half the difference of this entry at $`x`$ and $`x^-`$ is odd and still invariant, since the sign flip commutes with rotations. If all these differences vanish, the two averaged tensors agree. Independence across blocks gives identical products of these tensors, even when the tester contracts them through a persistent quantum memory. No number of blocks of this length helps.

For sufficiency the [Pauli receiver](receiver.md) estimates each monomial using distinct slots in one block. Its bounded output can be converted into one bit with a strictly positive bias. This also proves that the degree test requires no coherent black-box controls.

## Independent axes

**Theorem 1.** With independently rotated ports a pair is separated exactly when the polynomial

```math
P_9=\det[v,Hv,H^2v],\qquad H=MM^{\mathsf T}
```

is nonzero. Every separated pair first gives information at nine calls.

The three columns transform by the same output rotation. Their determinant is odd, of degree $`1+3+5=9`$. Up to normalization in the Choi state this is [Makhlin's local invariant](../references/RELATED_WORK.md#the-ninth-degree-invariant) on the output side.

Choose proper left and right singular bases so that $`M`$ becomes diagonal with signed entries $`d_i`$. Any determinant signs of the orthogonal basis changes can be absorbed into these entries. Write $`v_i`$ in that left basis. Factoring the rows gives

```math
P_9=v_1v_2v_3\prod_{i\lt j}(d_j^2-d_i^2).
```

If a component is zero, simultaneously turn each frame by π about the corresponding coordinate axis. The rotations preserve the diagonal matrix and reverse the displacement. For a repeated singular value, choose a unit vector perpendicular to $`v`$ in the repeated left singular subspace. It can be the first vector of a new singular basis. For a nonzero repeated value, match the right basis using the transpose of the matrix divided by the singular value. At zero, choose the right null basis freely. Adjust signs for proper rotations as before. This reduces to the zero-component case. Thus every zero of the polynomial gives equal orbits. This reasoning also holds for real matrices outside the channel set.

Any odd invariant restricted to a diagonal matrix must therefore vanish on each of the hyperplanes

```math
v_i=0,\qquad d_i=d_j,\qquad d_i=-d_j
\quad(i\ne j\text{ for the last two}).
```

Vanishing identically on a hyperplane implies divisibility by its linear equation. The nine distinct linear factors are pairwise nonassociate primes in the real polynomial ring. Their product divides the restricted polynomial. A polynomial of smaller degree consequently vanishes on all diagonal representatives and hence everywhere. This excludes every shorter adaptive test.

## Shared axes

Decompose $`M=S+[a]_\times`$ into its symmetric part and a skew part acting as $`[a]_\times u=a\times u`$. Under a simultaneous proper rotation, $`S`$ changes by conjugation and $`a,v`$ rotate together. Use the four polynomials

```math
\begin{aligned}
p_2&=v\cdot a,& p_3&=v\cdot Sa,\\
p_4&=\det[v,a,Sa],& P_6&=\det[v,Sv,S^2v].
\end{aligned}
```

All four are invariant and odd. Their subscripts give their degrees in the channel entries.

**Theorem 2.** Read the following table from the top. The first satisfied condition gives the exact number of calls needed for any advantage.

| Condition | First informative length |
|---|---:|
| $`p_2\ne0`$ | 2 |
| $`p_3\ne0`$ | 3 |
| $`p_4\ne0`$ | 4 |
| $`P_6\ne0`$ | 6 |
| All four vanish | Orbits coincide |

First assume $`a\ne0`$. If $`v=0`$ the orbits coincide. Otherwise vanishing of the first two tests puts $`a,Sa`$ in the plane perpendicular to $`v`$. Vanishing of the third makes them dependent. Then $`a`$ is an eigenvector of $`S`$. A half-turn about $`a`$ commutes with $`S`$, fixes the skew part and sends $`v`$ to its negative.

To exclude earlier tests, inspect possible invariant terms through degree three. Distinct degrees in each of $`v,a,S`$ can be treated separately since scaling any one variable commutes with rotations. A pure odd term in $`v`$ vanishes by a half-turn. A term linear in $`v`$ using only $`S`$ as the other variable vanishes upon diagonalizing $`S`$ and applying the three diagonal half-turns. A term linear in $`v`$ with only $`a`$ as the other variable has coefficient parallel to $`a`$ by rotations around that axis. At first degree in $`a`$ it is a multiple of $`v\cdot a`$, and at second degree it vanishes since reversing $`a`$ by a proper rotation reverses this parallel vector.

The remaining trilinear type has one factor each of $`v,a,S`$. Diagonalize $`S`$ with eigenvalues $`\lambda_i`$. The half-turns force the indices of $`v_i a_j`$ to agree. Signed permutations of the axes then permit only a common multiple of $`\lambda_i`$ and a common multiple of the trace as coefficients of $`v_i a_i`$. This yields $`p_3`$ and $`p_2\mathrm{Tr}(S)`$. These facts prove all lower bounds through four calls.

Finally, if $`a=0`$, diagonalize $`S`$ in a proper basis. Now

```math
P_6=v_1v_2v_3\prod_{i\lt j}(\lambda_j-\lambda_i).
```

A repeated eigenvalue again supplies an eigenvector perpendicular to $`v`$, as does a vanishing component. The corresponding half-turn fixes $`S`$ and flips $`v`$. The same divisibility argument as in Theorem 1 forces every odd invariant on this symmetric subspace to have all six linear factors or to vanish. This also rules out a first advantage at five calls.

## Physical examples

Take unit Cartesian vectors $`e_i`$. Write $`B=e_{1} e_{2}^{\mathsf T}+e_{2} e_{1}^{\mathsf T}`$. Multiply all three entries of each row by a common positive scale $`t`$.

| Symmetric part | Skew vector | Displacement | First shared-frame advantage |
|---|---|---|---:|
| 0 | $`e_1`$ | $`e_1`$ | 2 |
| $`B`$ | $`e_1`$ | $`e_2`$ | 3 |
| $`B`$ | $`e_1`$ | $`e_3`$ | 4 |
| $`\mathrm{diag}(-3,1,2)`$ | 0 | $`(1,1,1)^{\mathsf T}`$ | 6 |

Every row is a channel at sufficiently small scale. In output-first convention the normalized Choi matrix is

```math
J=\tfrac14\left(I\otimes I+
\sum_i v_i\sigma_i\otimes I+
\sum_{i,j}M_{ij}\sigma_i\otimes\sigma_j^{\mathsf T}\right).
```

The input marginal is maximally mixed. The sum of absolute coefficients of the perturbation inside the parentheses is at most $`9t`$ in each row, so $`0\lt t\le 1/10`$ ensures positive definiteness. In fact these channels are entanglement breaking. The state is a convex combination of the maximally mixed state and states $`(I\otimes I\pm A\otimes B')/4`$ with local Hermitian Pauli factors or identity. Each such state is diagonal in a product basis, hence separable. A separable Choi decomposition $`\sum_j q_j\rho_j\otimes\tau_j`$ implements the channel by effects $`2q_j\tau_j^{\mathsf T}`$ followed by preparation of $`\rho_j`$.

The last row yields $`P_6=20t^6`$ and $`P_9=120t^9`$. Thus the two thresholds can occur in the very same physical device. The [precision lower bound](precision.md#why-a-quantum-memory-cannot-improve-the-worst-case-order) uses this row in a neighborhood of complete depolarization.
