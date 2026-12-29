"""Exact product-probe optimum with ideal storage. Requires only SymPy."""
from itertools import combinations, product
from random import Random

import sympy as sp

C, V, W, S, r, X = sp.symbols("C V W S r X")
axes = range(3)
x = (1, 0, 0)
sigma = tuple(map(sp.Matrix, ([[0, 1], [1, 0]], [[0, -sp.I], [sp.I, 0]],
                              [[1, 0], [0, -1]])))
paulis = {ijk: sp.kronecker_product(*(sigma[i] for i in ijk))
          for ijk in product(axes, repeat=3)}
eps = {ijk: int(sp.LeviCivita(*ijk)) for ijk in paulis}


def cross(u, v, i):
    return u[(i+1) % 3]*v[(i+2) % 3] - u[(i+2) % 3]*v[(i+1) % 3]


def three_pair(i, j, k, y, z):
    """Three times the displacement-in-first-slot tensor for D."""
    return (3*((i == j)*cross(y, z, k) - (i == k)*cross(y, z, j))
            + sum((3*y[i]*eps[k, j, l] - 2*y[j]*eps[k, i, l])*z[l]
                  + (3*z[i]*eps[j, k, l] - 2*z[k]*eps[j, i, l])*y[l]
                  for l in axes))


def sample(rng):
    """An integer matrix 3fg D from two rational points on the unit sphere."""
    def point():
        a, b = rng.choices(range(-7, 8), k=2)
        return (2*a, 2*b, 1-a*a-b*b), 1+a*a+b*b

    y, f = point()
    z, g = point()
    dots = [sp.Rational(y[0], f), sp.Rational(z[0], g),
            sp.Rational(sum(i*j for i, j in zip(y, z)), f*g)]
    c = sum(dots)/3
    v = sum((u-c)**2 for u in dots)/6
    w = sp.prod(u-c for u in dots)/2
    D = sp.zeros(8)
    for (i, j, k), p in paulis.items():
        D += p*(three_pair(i, j, k, y, z)
                + f*three_pair(j, k, i, z, x) + g*three_pair(k, i, j, x, y))
    coeff = D.charpoly().all_coeffs()
    m = [(-1)**i*coeff[2*i]/(3*f*g)**(2*i) for i in range(1, 5)]
    return (c, v, w), m


def moments():
    """Interpolate invariant polynomials on a certified full-rank grid."""
    basis = [(i, j, k) for k in range(3) for j in range(5)
             for i in range(9) if i+2*j+3*k <= 8]
    rng = Random(66)
    rows = []
    for _ in range(len(basis)+8):
        (c, v, w), m = sample(rng)
        rows.append([c**i*v**j*w**k for i, j, k in basis]+m)
    table, pivots = sp.Matrix(rows).rref()
    assert len(basis) == 41 and pivots == tuple(range(41))
    return [sp.factor(sum(C**i*V**j*W**k*table[h, col]
                          for h, (i, j, k) in enumerate(basis)))
            for col in range(41, 45)]


def bernstein_min(poly):
    """Tensor Bernstein coefficients of degree (6,3) on the stated box."""
    u, v = sp.symbols("u v")
    q = sp.Poly(poly.subs({C: (3*u-1)/2, S: 427+v}), u, v)
    assert q.degree_list() == (6, 3)
    def entry(i, j):
        return sum(z*sp.binomial(i, k)*sp.binomial(j, l)
                   / (sp.binomial(6, k)*sp.binomial(3, l))
                   for (k, l), z in q.terms() if k <= i and l <= j)
    return min(entry(i, j) for i in range(7) for j in range(4))


def signed_identity():
    xs = sp.symbols("x1:5")
    def moment(k):
        return sum(sp.prod(group)**2 for group in combinations(xs, k))
    d = sp.prod(xs)
    a = (S-moment(1))**2/4-moment(2)+2*d
    b = moment(3)+(S-moment(1))*d
    roots = [(xs[0]+i*xs[1]+j*xs[2]+i*j*xs[3])**2
             for i, j in product((-1, 1), repeat=2)]
    assert sp.expand(16*(a**2-4*S*b)-sp.prod(S-q for q in roots)) == 0


def main():
    signed_identity()
    m1, m2, m3, m4 = moments()
    det = (1-C)**2*(1+2*C)-6*(1+C)*V+4*W
    d = 1024*(1+2*C)*(det+(1-C)**2-4*V)/9
    assert sp.expand(m4-d**2) == 0
    assert sp.expand(m1-32*(14+11*C-25*C**2-11*V)/3) == 0
    # The quartic in the squared signed sums.
    a = (S-m1)**2/4-m2+2*d
    b = m3+(S-m1)*d
    assert sp.Poly(a, V, W).total_degree() <= 1
    curvature = 409600*(3*(11*C+7)*V-4*W)**2/729
    assert sp.Poly(b+curvature, V, W).total_degree() <= 1
    q = sp.Poly(a**2-4*S*b, V, W)
    gv, gw = q.coeff_monomial(V), q.coeff_monomial(W)
    low = [bernstein_min(gv+sign*(1-C)*gw/2) for sign in (-1, 1)]
    assert min(low) > 560_000_000
    print("Exact Bernstein minima", low)
    # Regular spectrum, with X counting squared eigenvalues.
    L2, E2 = r*(1-r), r*(37-34*r)
    regular = (X**4-m1*X**3+m2*X**2-m3*X+m4).subs(
        {C: 1-3*r/2, V: 0, W: 0})
    assert sp.expand(regular-(X-64*L2)**2*((X-4*E2-100*L2)**2
                                          -1600*E2*L2)) == 0
    cubic = 816*r**3-1704*r**2+1163*r-259
    assert sp.expand(16*sp.diff(L2, r)**2*E2-sp.diff(E2, r)**2*L2-3*r*cubic) == 0
    lo, hi = sp.Rational(52525, 100000), sp.Rational(52526, 100000)
    assert cubic.subs(r, lo) < 0 < cubic.subs(r, hi)
    # L decreases and E increases in the isolating interval.
    def compare(l, e2, s):
        return 64*l*e2 - (sp.Rational(s, 16)-16*l-e2)**2
    assert compare(L2.subs(r, hi), E2.subs(r, lo), 427) > 0
    assert compare(L2.subs(r, lo), E2.subs(r, hi), 428) < 0
    print("Ideal storage identities and maximum verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    main()
