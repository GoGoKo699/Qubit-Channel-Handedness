# When is the first output worth storing?

For one three-call block, the receiver can either measure the first output or keep it in a noisy qubit. A weak measurement could do some of both. The best choice switches at **visibility 0.870698568**, to nine decimal places. The probes which win on opposite sides of the switch have slightly different angles.

## Experiment and answer

Take the [three-call example](thresholds.md#physical-examples). Write $`S=e_1e_2^{\mathsf T}+e_2e_1^{\mathsf T}`$, $`a=e_1`$, $`v=e_2`$ before the frame draw. A common Haar rotation acts on both vectors and conjugates the matrix. With these rotated symbols a call sends a Bloch vector $`x`$ to

```math
t(Sx+a\times x\pm v).
```

The signs have equal priors. The rotation is hidden and shared by all three calls. Choose three product inputs before the calls, without retained quantum references. Classical randomization is free. Only a classical record and one qubit can cross the first gap. That qubit passes through depolarization with Bloch multiplier $`0\le\lambda\le1`$, with no environment access or bypass. Joint measurement with both later outputs is allowed. Return a sign on every run.

**Theorem.** The exact optimum for the physical example (in particular $`0\lt t\le1/10`$) is

```math
\begin{aligned}
P^\star&=\frac12+\frac{t^3}{20}\max\{9/2,\lambda A\},\\
A&=\max_{0\le r\le1}\left(4\sqrt{r(1-r)}+\sqrt{r(37-34r)}\right).
\end{aligned}
```

Thus the noisy qubit helps exactly when $`\lambda\gt9/(2A)`$. Equality gives a tie. There are no higher-order corrections. At zero scale the two hypotheses coincide.

| Strategy | Pairwise Bloch dot products of the probes | Coefficient of $`t^3`$ |
|---|---:|---:|
| Measure immediately | $`1/4`$ | $`9/40=0.225`$ |
| Store directly, then measure jointly | $`1-3r_\star/2\approx0.21212054`$ | $`\lambda A/20\approx0.2584131964\lambda`$ |

For either row, use three pure probes equally spaced in azimuth at height $`\sqrt{1-r}`$ above the equator. In the first row use $`r=1/2`$, measure along three equatorial directions obtained by turning the azimuths back by a quarter turn, and report the product of the signs. In the second row use the [maximizer](ideal.md) $`r_\star\approx0.5252529732`$. Send the first output directly through memory. Measure the sign of the Hermitian matrix $`D`$ below, assigning either decision to its kernel.

## Which signal survives averaging?

The [rotation calculation](classical.md#rotation-average) gives the state difference $`\Delta=t^3D/40`$, with

```math
\begin{aligned}
D&=\frac23\sum_{ijk}T_{ijk}\,\sigma_i\otimes\sigma_j\otimes\sigma_k,\\
T_{ijk}&=\sum_{\mathrm{cyc}}\sum_l\varepsilon_{jkl}
\left[3(z_i y_l-y_i z_l)+x_i(z_l-y_l)\right].
\end{aligned}
```

Cycle the three slot-index pairs together. Inputs $`x,y,z`$ are in the laboratory frame. Contracting $`T`$ with $`\varepsilon`$ gives zero. The skew terms have zero trace and the other terms sum to $`2\sum_{\mathrm{cyc}} x\cdot(z-y)=0`$. Consequently a scalar chirality readout is blind. Equal probes also give zero. Even the best collinear probes lose to immediate trine readout. Convexity reduces a line to its two pure ends. For two equal probes and one opposite, substituting $`e_3,e_3,-e_3`$ gives two eigenvalues each of $`\pm8\sqrt2/3`$ and four zeros. Even ideal joint access gives only $`\lVert D\rVert_1/8=4\sqrt2/3`$ in the table's units before dividing by 20.

[Quantum Chirality Receiver](https://github.com/GoGoKo699/Quantum-Chirality-Receiver/blob/173c484abc7d04a25fbae59ffa320a340d5380e4/science/converse.md) supplies the first-instrument reduction and the classical-record norm accounting. Its mirror **states** rotate together and give a purely alternating difference. Here the probes stay fixed while the **device** rotates. This distinction explains why the visibility $`1/\sqrt3`$ from that state experiment does not apply.

## Arbitrary early information

After the frame average, every allowed strategy acts on the three-output difference above because the inputs are fixed. For a fixed instrument, equal-prior success is one half plus one quarter of the sum of the unnormalized branch trace norms. Refining the record to one Kraus matrix $`K`$ per branch can only increase this sum. A classical branch can prepare a fixed qubit. Use the polar decomposition

```math
K=\sqrt{s}\,U\sqrt{I+q\, n\cdot\sigma},\qquad
s=\mathrm{Tr}(K^\dagger K)/2,\quad \sum s=1.
```

Here $`0\le q\le1`$ and $`n`$ is a unit vector. Sums can be integrals. The output unitary commutes through depolarization and drops out of the norm. The axis relative to the probes must still be optimized. Write $`Z=(n\cdot\sigma)\otimes I_4`$ and define

```math
S_n=(DZ+ZD)/2,\qquad T_n=(D+ZDZ)/2.
```

Filtering sends a longitudinal Pauli to itself plus $`qI`$ and multiplies a transverse one by $`\sqrt{1-q^2}`$. The memory then scales the traceless part. The normalized branch is

```math
Y=qS_n+\lambda T_n+\lambda\sqrt{1-q^2}(D-T_n).
```

The objective in units of $`t^3/20`$ is the weighted average of $`\lVert Y\rVert_1/8`$. Conversely, every single branch value is attainable. Use the two positive filters with effects $`(I\pm q n\cdot\sigma)/2`$, retain their labels and measure the corresponding signs. Simultaneous spin reversal on all three registers maps $`Y(n)`$ to $`-Y(-n)`$, so the two norms agree. There is no physical spin reversal in this protocol.

## Why the crossing settles the entire curve

The [classical bound](classical.md) gives $`9/2`$ even for a joint measurement on the last pair. The [ideal bound](ideal.md) gives $`A`$ for arbitrary product probes, hence also bounds all preprocessing by trace-norm contraction. Direct storage multiplies the difference by $`\lambda`$. At zero visibility any quantum output of the memory is a fresh maximally mixed qubit, so the classical bound applies.

For each fixed strategy its success is affine in visibility. The optimized value is convex. It suffices to bound it by the classical score at $`\lambda_\star=9/(2A)`$. The chords to zero and one then coincide with the two achievable scores on the respective intervals.

The last step is a [computer-assisted bound at the crossing](cover.md). It combines analytic bounds [near plain storage](small-filter.md) and [near immediate measurement](strong-filter.md) with a finite covering argument. The covering checks all pure triples, all filter directions and all strengths outside those neighborhoods. Convexity in each input and averaging over any known random setting cover mixed and randomized product probes. The [verification guide](../verification/README.md#three-call-visibility) gives the code and arithmetic assumptions. The result leaves adaptive inputs, entangled probes and restricted second-gap measurements outside this optimization.
