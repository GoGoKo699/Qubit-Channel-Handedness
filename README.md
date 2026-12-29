# Qubit Channel Handedness

**How long must a qubit device keep the same hidden axes before we can tell it from its complex conjugate?**

The two candidate channels are known. The laboratory can choose its inputs and measurements, but the device draws fresh random axes every block. Some channels look exactly like their conjugates after a rotation. For the rest, the answer depends on whether the device uses the same axes at its two ports.

| Hidden axes | Calls in one block needed for any advantage | Blocks for constant confidence at the worst-case threshold |
|---|---|---|
| Shared by input and output | 2, 3, 4 or 6, depending on the channel | Order δ⁻¹² at six calls |
| Independent at the two ports | Exactly 9 | Order δ⁻¹⁸ at nine calls |

Here δ is the minimum allowed distance between the two sets of rotated channels. The last column gives the worst case as δ decreases to zero. **Below the required block length, even an unlimited number of blocks carries no information about the sign.** At the threshold, single-qubit Pauli probes and a classical record suffice. The converse allows entangled probes, adaptive controls and quantum memory across blocks.

The same noisy device can require six calls with a shared frame and nine with independent frames. Its displacement from the center of the Bloch ball supplies a direction. With a shared frame, two successive applications of the linear part turn that direction into a measurable oriented volume. Independent frames force the receiver to compare directions on the same side of the device, which costs more calls.

## When storing the first output helps

For the [three-call shared-frame example](science/visibility.md), fix product probes before the calls and allow joint readout at the end. Measuring each output separately attains the best classical first record, with success $`1/2+9t^3/40`$. A depolarizing qubit across the first gap improves this score only above **0.870698568** visibility (rounded). The optimal probes tilt slightly when storage wins.

[Quantum Chirality Receiver](https://github.com/GoGoKo699/Quantum-Chirality-Receiver) supplies the reduction to a first measurement with a retained qubit. Its rotating state triples give a different threshold. With a rotating device and fixed probes the scalar chirality measurement is blind. The [proof and computational checks](science/cover.md) include weak measurements before storage.

## Read the result

| Question | Start here |
|---|---|
| What changes between blocks, and what can the tester do? | [Experiment and results](science/README.md) |
| Why can the first informative block take exactly six or nine calls? | [Thresholds and physical examples](science/thresholds.md) |
| How does a laboratory read the sign? | [Pauli receiver](science/receiver.md) |
| How many blocks give a reliable answer? | [Precision bounds](science/precision.md) |
| Which invariants and methods come from earlier work? | [Related work](references/RELATED_WORK.md) |
| How do rotation averages lead to the experiment? | [Learning bridge](learning/README.md) · [30 milestones](learning/MILESTONES.md) |

## Reproduce the examples

```sh
python -m pip install -r verification/requirements.txt
python verification/check.py
```

The [verification guide](verification/README.md) separates the matrix checks and exact arithmetic from the general proofs.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
