# A channel and its mirror

Turning a device in space preserves handedness. Reflecting it changes handedness. For a quantum process the analogous question is whether the same changes of coordinates can explain all the observed input-output relations of a channel and its complex conjugate.

## The experiment

Write a memoryless qubit channel in real Bloch coordinates,

```math
\rho(r)=(I+r\cdot\sigma)/2,\qquad
\mathcal E(\rho(r))=\rho(Mr+v).
```

Here $`\sigma=(X,Y,Z)`$, $`M`$ is real and $`v`$ is the displacement of the maximally mixed state. The nominal channel is known and completely positive and trace preserving. Its complex conjugate acts by $`\rho\mapsto\overline{\mathcal E(\overline\rho)}`$ in the specified basis. This is a physical channel with conjugated Kraus operators. It need not reverse the dynamics.

Conjugating a density matrix reverses its Y component. Put $`F=\mathrm{diag}(1,-1,1)`$. Thus the two alternatives have coordinates $`(M,v)`$ and $`(FMF,Fv)`$. Since $`-F`$ is a proper rotation, rotating both ports of the second alternative by $`-F`$ yields $`(M,-v)`$. This change is invisible under either frame law below. We call these representatives $`x`$ and $`x^-`$.

One equally likely sign is chosen for the entire experiment. A block has $`b`$ ordinary channel slots with announced boundaries. In each block the laboratory sees the representative transformed by

```math
(M,v)\longmapsto (R M Q^{\mathsf T},Rv).
```

- In a **shared frame**, $`R=Q`$ is one Haar-uniform proper rotation.
- With **independent frames**, $`R`$ and $`Q`$ are independent Haar-uniform proper rotations.

A frame is fixed within a block. All draws in different blocks are independent. The laboratory has its own stable axes, arbitrary known operations, ancillas, entanglement, classical feedback and persistent quantum memory. Calls occur in causal order. There is no label for a frame, access to a dilation, controlled use of the unknown operation, or inverse oracle. We charge a whole block even if some slots are unused. The tester gives a binary answer in every run.

An orbit consists of the points obtained by the allowed rotations. With $`G`$ the stated group, define

```math
\Delta(x)=\min_{g\in G}\lVert x-gx^-\rVert,\qquad
\lVert x\rVert^2=\lVert M\rVert_F^2+\lVert v\rVert^2 .
```

The minimum exists by compactness. Zero distance means the two orbits coincide. Their Haar laws then agree at all block lengths. This is why the question of first advantage concerns **separated** orbits. In particular, every unital qubit channel has zero distance, even if it differs from its conjugate in a calibrated basis. Using diamond distance between the channel orbits changes norm constants only, since both norms on differences of these finite-dimensional maps are equivalent.

## Two operational questions

**First advantage.** For a given separated pair, find the least $`b`$ permitting success above one half. The [classification](thresholds.md) gives exactly 2, 3, 4 or 6 with shared axes and exactly 9 with independent axes. The [receiver](receiver.md) shows how to use that many slots without quantum storage.

**Constant confidence.** For given $`b,\delta`$ let $`N(b,\delta)`$ be the worst, over known nominal channels with $`\Delta(x)\ge\delta`$, of the minimum number of blocks for success at least two thirds. The receiver may depend on the known channel. For each fixed $`b`$ at or above the worst-case threshold $`d`$, the [precision theorem](precision.md) gives

```math
N(b,\delta)=\Theta_b(\delta^{-2d}),\qquad
d=6\ \text{or}\ 9,
\qquad \delta\downarrow0.
```

It also gives a bound uniform in growing block length for independent frames and for the shared-frame subclass with symmetric linear part. The threshold describes when information first appears. The precision bound measures how faint that information can be.

The [comparison](../references/RELATED_WORK.md) identifies the existing two-qubit invariant behind the independent-frame test and the separate roles of moment matching, channel simulation and estimation.

## One-block success

The [three-call visibility theorem](visibility.md) asks how large the first advantage can be in a particular shared-frame block. Fix product probes in advance and compare a classical first record with one noisy qubit plus classical records. Both receivers may keep the second output. The calculation combines the [classical optimum](classical.md), [ideal optimum](ideal.md) and the [bound for arbitrary filters](cover.md). Its restriction on probes applies only to this comparison.
