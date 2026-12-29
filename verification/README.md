# Reproduce the finite checks

Use Python 3.10 or later with [NumPy](requirements.txt). From the repository root run

```sh
python -m pip install -r verification/requirements.txt
python verification/check.py
```

The [script](check.py) runs locally without network access after installation. The expected output is

```text
First nonzero shared degrees 2, 3, 4, 6. Physicality and conjugation passed.
Signed volumes 20 and 120. All 576 frame pairs and repeated singular values passed.
Born probabilities and the 24-symbol channel mixture passed.
Both polynomial Laplacians vanished at 16 integer points each.
```

- For the four [examples](../science/thresholds.md#physical-examples), the tests check the first nonzero witness, Choi positivity, trace preservation and the complex-conjugation convention at scale 0.1.
- Each of 24 proper signed permutations acts on each port. The two reported volumes are unscaled. A signed diagonal example with entries −1, 1, 2 tests the exact loss of distinguishability on changing the frame model.
- Enumerating all Pauli settings and outcomes from the Choi state checks the [sparse estimates](../science/receiver.md). Summing the channel mixture at a smaller scale tests the probability normalization and the implemented channel in the [precision converse](../science/precision.md).
- The second-derivative stencil is exact for the degree of each individual variable. The integer test accounts for the two entries of each off-diagonal symmetric coordinate. It checks 16 points per determinant with seed 780.

Floating-point comparisons use absolute tolerance 10⁻¹². The signed permutations are a test set. Replacing Haar averaging by this finite set at arbitrary degrees would require a separate argument. The proofs of universality, blindness and sample complexity are in the [scientific account](../science/README.md).
