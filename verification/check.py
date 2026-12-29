"""Deterministic matrix, measurement, and polynomial checks. Run with Python 3.10+."""
from itertools import product, permutations

import numpy as np


I = np.eye(2)
PAULI = (np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]),
         np.diag([1, -1]))
E = np.eye(3, dtype=int)
D = np.diag([-3, 1, 2])
V = np.ones(3, dtype=int)
TOL = 1e-12


def close(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=TOL, rtol=0)


def volume(M, v):
    return v @ np.cross(M @ v, M @ M @ v)


def witnesses(S, a, v):
    return np.array([v @ a, v @ S @ a, v @ np.cross(a, S @ a), volume(S, v)])


def choi(M, v):
    J = np.eye(4, dtype=complex)
    for i, A in enumerate(PAULI):
        J += v[i] * np.kron(A, I)
        for j, B in enumerate(PAULI):
            J += M[i, j] * np.kron(A, B.T)
    return J/4


def check_examples():
    B = np.outer(E[0], E[1]) + np.outer(E[1], E[0])
    rows = [(np.zeros_like(B), E[0], E[0]), (B, E[0], E[1]),
            (B, E[0], E[2]), (D, 0*E[0], V)]
    for k, (S, a, v) in enumerate(rows):
        w = witnesses(S, a, v)
        np.testing.assert_array_equal(w, np.eye(4, dtype=int)[k]*[1, 1, 1, 20])
        np.testing.assert_array_equal(witnesses(S, a, -v), -w)
        M = (S + np.cross(a, E).T)/10
        J = choi(M, v/10)
        assert np.linalg.eigvalsh(J)[0] > 0
        close(np.trace(J.reshape(2, 2, 2, 2), axis1=0, axis2=2), I/2)
        F = np.diag([1, -1, 1])
        close(J.conj(), choi(F @ M @ F, F @ v/10))
    print("First nonzero shared degrees 2, 3, 4, 6. Physicality and conjugation passed.")


def check_rotations():
    rotations = [R for p in permutations(range(3)) for s in product([-1, 1], repeat=3)
                 if np.linalg.det(R := E[list(p)] * s) > 0]
    assert len(rotations) == 24
    for R in rotations:
        assert volume(R @ D @ R.T, R @ V) == 20
        for Q in rotations:
            M = R @ D @ Q.T
            assert volume(M @ M.T, R @ V) == 120
            assert volume(M @ M.T, -R @ V) == -120
    # A simple spectrum can have coincident singular values.
    M = np.diag([-1, 1, 2])
    assert volume(M, V) != 0 and volume(M @ M.T, V) == 0
    R = np.array([[0, -1, 0], [-1, 0, 0], [0, 0, -1]])
    Q = np.diag([-1, 1, 1]) @ R @ np.diag([-1, 1, 1])
    assert np.linalg.det(R) > 0 and np.linalg.det(Q) > 0
    np.testing.assert_array_equal(R @ M @ Q.T, M)
    np.testing.assert_array_equal(R @ V, -V)
    print("Signed volumes 20 and 120. All 576 frame pairs and repeated singular values passed.")


def check_probes():
    # Recover the expected sparse estimates directly from Born probabilities.
    J = choi(D/10, V/10)
    M, v = np.zeros((3, 3)), np.zeros(3)
    for i, j, s, y in product(range(3), range(3), (-1, 1), (-1, 1)):
        rho = (I + s * PAULI[j])/2
        effect = (I + y * PAULI[i])/2
        probability = 2 * np.trace(J @ np.kron(effect, rho.T)).real / 18
        v[i] += probability * 3*y
        M[i, j] += probability * 9*s*y
    close(M, D/10)
    close(v, V/10)
    close(volume(M, v), 20/10**6)
    close(volume(M @ M.T, v), 120/10**9)
    # Recover the channel from the 24-symbol mixture near depolarization.
    x = np.r_[M.ravel(), v] / 100
    r = .5
    mixture = np.zeros_like(J)
    for z, e in zip(x, np.eye(12)):
        for s in (-1, 1):
            p = (1 + 12*s*z/r)/24
            assert p > 0
            A = s*r*e
            fixed = choi(A[:9].reshape(3, 3), A[9:])
            assert np.linalg.eigvalsh(fixed)[0] > 0
            mixture += p * fixed
    close(mixture, choi(M/100, v/100))
    print("Born probabilities and the 24-symbol channel mixture passed.")


def check_laplacian():
    # Exact centered second derivative times 180. Each variable has degree at most six.
    weights = (2, -27, 270, -490, 270, -27, 2)
    rng = np.random.default_rng(780)
    for symmetric in (False, True):
        for _ in range(16):
            M = rng.integers(-2, 3, size=(3, 3))
            if symmetric:
                M = M + M.T
            v = rng.integers(-2, 3, size=3)
            def P(A, u):
                return volume(A if symmetric else A @ A.T, u)
            total = 0
            for h, w in zip(range(-3, 4), weights):
                for i in range(3):
                    total += 2*w*P(M, v+h*E[i])
                    for j in range(i if symmetric else 0, 3):
                        shift = np.outer(E[i], E[j])
                        if symmetric and i != j:
                            # Off-diagonal basis has squared Frobenius length two.
                            total += w*P(M+h*(shift+shift.T), v)
                        else:
                            total += 2*w*P(M+h*shift, v)
            assert total == 0
    print("Both polynomial Laplacians vanished at 16 integer points each.")


if __name__ == "__main__":
    check_examples()
    check_rotations()
    check_probes()
    check_laplacian()
