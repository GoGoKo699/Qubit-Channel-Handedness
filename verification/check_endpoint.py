"""Positive-matrix certificate near the optimal classical experiment.

Only the proposal of a lower square-root bound uses floating point.
Every sign needed by the proof is checked with Python integers.
"""
from fractions import Fraction
from itertools import product, permutations
from math import comb, lcm
import numpy as np


def arr(data):
    return np.array(data, dtype=object)


I = np.eye(4, dtype=object)
E = arr([[[int((i-j)%3 == 2) - int((i-j)%3 == 1)
           if len({i, j, k}) == 3 else 0 for k in range(3)]
          for j in range(3)] for i in range(3)])
PERMS = [(t, (-1)**sum(t[i] > t[j] for i in range(4) for j in range(i+1, 4)))
         for t in permutations(range(4))]


def det(M):
    return sum(sign*M[0,i]*M[1,j]*M[2,k]*M[3,l] for (i,j,k,l),sign in PERMS)


def positive(M):
    assert all(type(a) is int for a in M.flat) and np.all(M == M.T)
    for _ in range(3):
        assert M[0,0] > 0
        M = M[1:,1:]*M[0,0] - np.outer(M[1:,0], M[0,1:])
    assert M[0,0] > 0


def magic(X):
    t = X.trace()
    Y = np.zeros((4,4), dtype=object)
    Y[0,0] = -t
    Y[0,1:] = Y[1:,0] = [X[1,2]-X[2,1], X[2,0]-X[0,2], X[0,1]-X[1,0]]
    Y[1:,1:] = t*I[:3,:3] - X - X.T
    return Y


def data(p, r, s, u, v, D=1000):
    # Offsets are the five arguments divided by D.
    i, j, k, l = 171, 500, 18019, 25000
    H = (D*D+p*p)*(i*i+j*j)
    G = (D*D+r*r+s*s)*(k*k+l*l)
    J = D*D+u*u+v*v
    h = D*D-p*p
    g = D*D-r*r-s*s
    y = arr([2*i*j*h+2*D*p*(j*j-i*i), 0, h*(j*j-i*i)-4*i*j*D*p])
    z = y * arr([-1,1,1])
    x = arr([2*r*D*(k*k+l*l), 2*k*l*g+2*s*D*(l*l-k*k), g*(l*l-k*k)-4*k*l*s*D])
    R = arr([[D*D-u*u-v*v,2*D*u,2*D*v],
             [-2*D*u,D*D-u*u+v*v,-2*u*v],[-2*D*v,-2*u*v,D*D+u*u-v*v]])
    # The three antisymmetric terms and three products in T, denominator G H^2.
    T = np.zeros((3,3,3), dtype=object)
    for a,b,c,L,M,N,perm in [(x,y,z,G,H,H,(0,1,2)), (y,z,x,H,H,G,(2,0,1)), (z,x,y,H,G,H,(1,2,0))]:
        K = 3*L*(np.outer(c,b)-np.outer(b,c)) + np.outer(a,M*c-N*b)
        T += (K@E.reshape(3,9)).reshape(3,3,3).transpose(perm)
    blocks = [magic(X) for X in (2*R@T.reshape(3,9)).reshape(3,3,3)]
    return np.append(np.stack(blocks).ravel(), arr([3*G*H*H*J]))


def convert(n):
    # Values at 0,1/n,...,1 to Bernstein coefficients of degree n.
    B = arr([[Fraction(comb(n,k)*j**k*(n-j)**(n-k), n**n)
              for k in range(n+1)] for j in range(n+1)])
    A = np.hstack((B, np.eye(n+1, dtype=object)))
    for k in range(n+1):
        A[k] = A[k] / A[k,k]
        for j in range(n+1):
            if j != k:
                A[j] -= A[j,k]*A[k]
    M = A[:,n+1:]
    weight = lcm(*(x.denominator for x in M.flat))
    C = arr([[int(weight*x) for x in row] for row in M])
    assert np.all(C @ B == weight*np.eye(n+1, dtype=object))
    return C


def unpack(raw):
    assert raw[-1] > 0 and all(type(z) is int for z in raw)
    return (*raw[:-1].reshape(3,4,4), raw[-1])


def certify(raw, A0, d0):
    A, B, C, d = unpack(raw)
    L = (A0@A+A@A0)*d0 - (A0@A0)*d
    f = d*d0*d0
    # Candidate Y/g below the square root of L/f.
    e, V = np.linalg.eigh(np.asarray(L/f, dtype=float))
    assert e.min() > 0
    g = 1000000
    Z = np.rint(g*(V*np.sqrt(e))@V.T)
    Y = arr([[int(z) for z in row] for row in Z]) - 100*I
    Y = np.triu(Y)+np.triu(Y,1).T
    positive(Y)
    positive(g*g*L - f*(Y@Y))
    # tr[Y^{-1}(B^2+C^2)] by Cramer's rule.
    S = B@B+C@C
    t = 0
    for j in range(4):
        U = Y.copy()
        U[:,j] = S[:,j]
        t += det(U)
    assert 10*g*t < 219*d*d*det(Y)


def vertices(radius=40, count=2):
    assert radius % (2*count)==0
    sizes = (5,3,3,3,3)
    transforms = [convert(n-1) for n in sizes]
    for box in product(range(count), repeat=5):
        A0,_,_,d0 = unpack(data(*[-radius + radius*(2*b+1)//count for b in box]))
        M = np.empty(sizes+(49,), dtype=object)
        for loc in np.ndindex(sizes):
            pt = [int(-radius + 2*radius*((n-1)*b+j)//((n-1)*count))
                  for n,b,j in zip(sizes,box,loc)]
            M[loc] = data(*pt)
        for T in transforms:
            M = np.tensordot(M,T.T,axes=(0,0))
        for vec in M.reshape(49,-1).T:
            yield vec, A0, d0


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    for i, vector in enumerate(vertices()):
        certify(*vector)
    assert i+1 == 12960
    print("Passed all", i+1, "vertices.")
