# What each comparison establishes

## The ninth-degree invariant

[Makhlin, Table I](https://arxiv.org/pdf/quant-ph/0002045) gives a complete collection of local-unitary invariants for two-qubit states. To see the connection, take the normalized Choi state in [output-first order](../science/thresholds.md#physical-examples). In the convention of Pauli expectation values, the first Bloch vector is the displacement, the second is zero and the correlation matrix is the channel matrix with its second column negated by transposition. Multiplying the correlation matrix by its transpose therefore gives exactly the output Gram matrix used in the nine-call test.

The determinant is Makhlin's first-side triple product I10, after conversion of normalization conventions. [Bartkiewicz and Chimczak, Section III](https://arxiv.org/abs/1708.00356) discuss multicopy interferometric measurements of local invariants. We credit this determinant and its state-classification role to that literature. The [threshold proof](../science/thresholds.md) derives its necessity for **every** separated qubit-channel mirror pair with independent axes, including adaptive experiments. Sharing the axes changes the symmetry group and admits a different list of first informative orders.

## Conjugation and reference frames

[Luo, Ye, Bai and Zhou](https://arxiv.org/abs/2612.26831) use the discrimination profile of a channel and its conjugate in a specified basis to analyze dynamical imaginarity and one-shot conversion. A phase gate may be distinguishable in that setting. Here all unital qubit channels coincide with their mirrors up to the permitted rotations. Our test makes no claim about resource conversion.

[Bartlett, Rudolph and Spekkens](https://arxiv.org/abs/quant-ph/0610030) explain state and channel twirling. [Fernandes et al.](https://arxiv.org/abs/2403.15066) use unitary invariants to witness imaginarity of state collections. [Li, Wagner and Zhang](https://arxiv.org/abs/2507.14878) identify coplanarity as the relevant qubit criterion for a set of states. In the channel experiment, three freely supplied vectors are unavailable. Reading the volume requires constructing the vectors from the action of one device before its axes reset.

## Estimation and adaptive testing

[Bandeira et al.](https://arxiv.org/abs/1712.10163) relate invariant degree to sample complexity for orbit recovery with additive Gaussian noise. We use the same underlying principle of matching low moments. In this model the laboratory chooses inputs, observes quantum outputs and can keep quantum side information. The [lower bound](../science/precision.md) implements the channel by a finite classical mixture, so even an adaptive tester is limited by classical transcript discrimination. The uniform upper bound in the two determinant settings uses derivative control from harmonicity and distance to the identical-orbit set.

Three related experiments help locate the resource differences.

- [Quantum Spectral Handedness](https://github.com/GoGoKo699/Quantum-Spectral-Handedness/blob/db230e2bc3693095f89f041cb7d3ef5e0813bdf5/science/query-threshold.md) uses adaptive polynomial averaging for a unitary and its inverse with a fixed hidden eigenbasis. Its spectral phase information is absent in our unital qubit case.
- [Entanglement-Breaking Query Threshold](https://github.com/GoGoKo699/Entanglement-Breaking-Query-Threshold/blob/0e702687d3b732d181da8215a438060d46ed9226/science/theorem.md) also uses local-unitary moment matching against unrestricted adaptive tests. The alternatives there differ in their ability to preserve entanglement. Here both alternatives can break entanglement.
- [Quantum Holonomy Readout](https://github.com/GoGoKo699/Quantum-Holonomy-Readout/blob/f7f0d9447ffc3bfa73019c588d8b916589523c86/science/robustness.md) studies weak visibility in photonic states with local frames and a graph-dependent threshold. The comparison here uses a callable affine channel, two port conventions and separation across the full class of qubit mirror pairs.

These comparisons identify the ingredients used in the proofs and the scope of the operational claims. The [bibliography](references.bib) gives the paper records.

## A product-probe experiment with noisy storage

The [ordered-state converse](https://github.com/GoGoKo699/Quantum-Chirality-Receiver/blob/173c484abc7d04a25fbae59ffa320a340d5380e4/science/converse.md) refines first-stage records to individual Kraus operators. It uses a singlet–triplet identity for a purely alternating signal. [Wehner, Schaffner and Terhal](https://arxiv.org/abs/0711.2895) compare early measurements and noisy storage when a basis is revealed later. Here the side information consists of two further channel outputs. The probe axes influence the averaged difference. The [three-call theorem](../science/visibility.md) optimizes the probes together with the instrument and includes a separate bound on partial measurements.
