# Reading an odd invariant with Pauli probes

The channel is fixed within one [announced block](README.md). Its parameters in the receiver's laboratory are unknown. Each call gives an unbiased estimate of the whole affine map with a single preparation and measurement.

## A score from one call

Choose an input axis $`j`$ and output axis $`i`$ uniformly and independently among the three Pauli axes. Choose a fair sign $`s`$. Send the eigenstate of $`\sigma_j`$ with eigenvalue $`s`$ and measure $`\sigma_i`$ at the output, obtaining $`y\in\{-1,1\}`$. In the current frame the conditional expectation is

```math
\mathbb E[y\mid i,j,s]=v_i+s M_{ij}.
```

Record the sparse vector and matrix

```math
\widehat v=3y e_i,\qquad
\widehat M=9sy e_i e_j^{\mathsf T}.
```

Summing first over $`s`$ and then over the equiprobable axes gives expectations $`v`$ and $`M`$. Fresh random choices in different slots give independent estimates conditional on the frame and sign. The receiver never needs the hidden rotations.

## Estimating products

For a degree-$`k`$ monomial, take the first coordinate factor from the first slot's estimate, the second from the second slot and so on. This estimates the monomial even if some coordinate labels repeat. Multiplying several entries of one sparse estimate would in general give the wrong answer. Use the same slot records across different monomials and add their estimates with the polynomial's coefficients. Correlations between summands do not affect unbiasedness.

For example, for symmetric linear part and a shared frame let $`\widehat S_j`$ be the symmetrized estimate in slot $`j`$. Six calls give the scalar

```math
Y=\det[\widehat v_1,\ 
\widehat S_2\widehat v_3,\ 
\widehat S_4\widehat S_5\widehat v_6].
```

The conditional mean is $`P_6`$ by multilinearity in the six independent estimates. For independent frames form each factor $`H`$ as a product of a fresh matrix estimate and another fresh transposed estimate. The three columns then cost one, three and five slots. Transposing a classical estimate requires no physical transpose operation.

## Turning the score into one bit

Choose any nonzero test from the [threshold theorems](thresholds.md) and orient its sign so that its nominal value $`p(x)`$ is positive. Invariance makes the score's mean $`p(x)`$ on one orbit and $`-p(x)`$ on the other. For a polynomial with monomial coefficients $`c_\alpha`$ and degrees $`k_\alpha`$, the score obeys

```math
|Y|\le L=\sum_\alpha |c_\alpha|9^{k_\alpha}.
```

Report the nominal sign with probability $`(1+Y/L)/2`$. Both conditional success probabilities equal $`1/2+p(x)/(2L)`$. Alternatively retain the full scores and compare their average over blocks with zero. This is the starting point of the [precision analysis](precision.md).

The protocol needs ordinary qubit sources, Pauli measurements, local randomness and classical storage. It uses no entanglement and no quantum memory. The optimal advantage at a given number of calls could have a better constant.

The [three-call experiment](visibility.md) gives an exact example. Fix three tilted probes and measure the three outputs on equatorial axes separated by 120 degrees. This already saturates the classical first-gap bound, even against an arbitrary joint readout of the last pair.
