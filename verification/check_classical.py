"""Exact determinant certificates for the classical first-gap bound.

The interpolation nodes are squares of small integers. All arrays used
in arithmetic contain Python integers. Run without Python's -O flag.
"""

from math import comb, factorial

import numpy as np


def vec(x, y, z):
    return np.array([x, y, z], dtype=object)


def cross(u, v):
    x, y, z = u
    a, b, c = v
    return vec(y*c-z*b, z*a-x*c, x*b-y*a)


def block(u, v, w):
    x, y, z = v * (u @ w) - u * (v @ w)
    skew = np.array([[0, z, -y], [-z, 0, x], [y, -x, 0]], dtype=object)
    return np.outer(cross(w, u), v) - np.outer(u, cross(v, w)) + 3 * skew


def H(u, v, w):
    A, B, C = block(u, v, w), block(v, w, u), block(w, u, v)
    O = np.zeros_like(A)
    return np.block([[O, A, C.T], [A.T, O, B], [C, B.T, O]])


def product(a, b, c):
    return 2 * H(vec(a, 1, 0), vec(a, -1, 0), vec(b, c, 1))


def rotation(a, b, c):
    assert c == 0
    W = [vec(a*a-1, 2*a, 0), vec(-2*a, a*a-1, 0), vec(0, 0, a*a+1)]
    return sum(H(vec(b, 0, 1), v, w) for v, w in zip(np.eye(3, dtype=object), W))


def value(case, a, b, c):
    h = case(a, b, c)
    weight = (1+a*a)**2 * (1+b*b+c*c)
    M = (81 * weight * np.eye(9, dtype=object) - h @ h).tolist()
    # Bareiss elimination. Pivots are successive leading principal minors.
    previous = 1
    for k in range(9):
        pivot = M[k][k]
        assert type(pivot) is int and pivot > 0  # Includes the origin.
        for i in range(k+1, 9):
            for j in range(k+1, 9):
                M[i][j], rem = divmod(pivot*M[i][j]-M[i][k]*M[k][j], previous)
                assert rem == 0
        previous = pivot
    return previous


def inverse(n):
    # Column i is the ith Lagrange polynomial on 0^2,...,n^2
    # multiplied by (2n)! to keep all coefficients integral.
    J = np.empty((n+1, n+1), dtype=object)
    for i in range(n+1):
        p = np.array([1], dtype=object)
        d = 1
        for j in range(n+1):
            if j != i:
                p = np.convolve(p, np.array([-j*j, 1], dtype=object))
                d *= i*i-j*j
        scale, rem = divmod(factorial(2*n), d)
        assert rem == 0
        J[:, i] = p * scale
    return J


def coefficients(case):
    sizes = (19, 10, 10 if case is product else 1)
    D = np.empty(sizes, dtype=object)
    for node in np.ndindex(sizes):
        D[node] = value(case, *map(int, node))
    for m in sizes:
        # Convert the first axis into monomial coefficients and move it last.
        D = np.tensordot(D, inverse(m-1).T, axes=(0, 0))
    assert all(type(t) is int for t in D.flat)
    return D  # Up to the same positive multiplier on every coefficient.


def powers(n, x, y):
    return np.array([comb(n, j)*x**(n-j)*y**j for j in range(n+1)], dtype=object)


def transform(x, y, z, w):
    # Column i represents (xU+yV)^i (zU+wV)^(18-i), in increasing powers of V.
    return np.column_stack([np.convolve(powers(i, x, y), powers(18-i, z, w))
                            for i in range(19)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    D = coefficients(product)
    for patch in [(0, 1, 1, 3), (1, 1, 3, 1), (1, 3, 1, 1), (3, 1, 1, 0)]:
        P = np.tensordot(transform(*patch), D, axes=(1, 0))
        assert np.all(P >= 0) and np.all(P[:, 0, 0] > 0)
    assert np.all(coefficients(rotation) > 0)
    print("Both classical bounds certified by exact integer arithmetic.")
