# Reproduce the finite checks

Use Python 3.10 or later with [NumPy and SymPy](requirements.txt). From the repository root run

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

## Three-call visibility

The [threshold](../science/visibility.md) uses a computer-assisted proof. Run from the repository root with the listed Python dependencies, assertions enabled, and a C++17 compiler with OpenMP. The covering calculation uses IEEE binary64 in round-to-nearest mode. Use the flags shown, with no fast math.

```sh
python verification/check_classical.py
python verification/verify_ideal.py
python verification/check_endpoint.py
g++ -std=c++17 -O3 -fopenmp -ffp-contract=off -fno-math-errno -fcx-limited-range verification/cover.cpp -o /tmp/channel-cover
OMP_NUM_THREADS=4 /tmp/channel-cover
```

| Check | What passes |
|---|---|
| [Classical](check_classical.py) | Exact integer coefficient tests for both [matrix bounds](../science/classical.md) |
| [Ideal](verify_ideal.py) | Rank 41 interpolation and rational Bernstein certificates for the [ideal norm](../science/ideal.md) |
| [Strong filter](check_endpoint.py) | 12,960 triples checked by integer arithmetic after a numerical proposal, giving the [strong measurement estimate](../science/strong-filter.md) |
| [Cover](cover.cpp) | All boxes pass the [corner inequality](../science/cover.md) or lie inside one of the two proven endpoint regions |

The covering proof also uses the [weak measurement estimate](../science/small-filter.md). A reference run reports 1,253,764 visited cells, 2,990,938 vertex evaluations and 11,287 cells covered by the endpoint bounds. Timing and subdivision counts are diagnostic. A successful run must finish all initial boxes without aborting. The QR calculation proposes bases only. Every score bound uses the recomputed transformed matrix, the measured orthogonality defect and the explicit roundoff margin.
