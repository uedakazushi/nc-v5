#!/usr/bin/env python3
"""Exact finite numerical identities used in the Wronski geometry section.

Finite-flatness, Cohen--Macaulayness and the nullcone support statements
are proved in the manuscript. These checks certify the representation
projection, all monomial vanishing orders, Hilbert numerator and tableau
counts. They also check all nine unstable-pencil normal forms by applying
the actual SL2 substitution on binary sextics, redoing monic row reduction
and centering, and calculating the residual torus action on every wedge
coefficient. They do not compute an invariant-theoretic nullcone ideal,
the algebraic tensor-to-nullcone isomorphism, or AS exactness.
"""
from functools import lru_cache
from itertools import combinations
from math import factorial

import sympy as s


@lru_cache(None)
def tableaux(outer, inner):
    if outer == inner:
        return 1
    total = 0
    for i in range(len(outer)):
        if outer[i] <= inner[i]:
            continue
        if i + 1 < len(outer) and outer[i] <= outer[i + 1]:
            continue
        smaller = list(outer)
        smaller[i] -= 1
        total += tableaux(tuple(smaller), inner)
    return total


def check_unstable_normal_forms():
    """Check normal forms through binary-sextic substitutions over QQ."""
    x, y, z, u = s.symbols('x y z u')
    t = s.symbols('t', nonzero=True)
    pairs = [(5, 0), (4, 1), (3, 2), (4, 0), (3, 1),
             (3, 0), (2, 1), (2, 0), (1, 0)]
    # Derive allowed degree pairs from all unstable vanishing sequences.
    allowed = {(6-a, 6-b) for a, b in combinations(range(7), 2)
               if a+b >= 7}
    assert set(pairs) == allowed
    expected_dimensions = [3, 3, 3, 2, 2, 1, 1, 0, 0]
    expected_mu = [1, 1, 1, 2, 2, 3, 3, 4, 5]
    # Coordinates here are ordered by increasing powers of z in F, then G.
    expected_weights = [[0, 0, 0], [0, 0, 0], [0, 0, 0],
                        [1, 0], [1, 1], [1], [1], [], []]
    summaries = []
    for index, (m, n) in enumerate(pairs):
        f_indices = [i for i in range(m) if i != n
                     and not (m > n+1 and i == m-1)]
        g_indices = [j for j in range(n)
                     if not (m == n+1 and n >= 1 and j == n-1)]
        av = {i: s.Symbol('a'+str(i)) for i in f_indices}
        bv = {j: s.Symbol('b'+str(j)) for j in g_indices}
        f = z**m + sum(c*z**i for i, c in av.items())
        g = z**n + sum(c*z**j for j, c in bv.items())
        binary_f = s.expand(y**6*f.subs(z, x/y))
        binary_g = s.expand(y**6*g.subs(z, x/y))

        def reduced(ff, gg):
            ff, gg = s.expand(ff), s.expand(gg)
            ff /= ff.coeff(z, m)
            gg /= gg.coeff(z, n)
            return s.expand(ff-ff.coeff(z, n)*gg), s.expand(gg)

        # Use the unipotent SL2 substitution, not a prescribed coefficient rule.
        fp = s.expand(binary_f.subs(x, x+u*y).subs(y, 1).subs(x, z))
        gp = s.expand(binary_g.subs(x, x+u*y).subs(y, 1).subs(x, z))
        fp, gp = reduced(fp, gp)
        if m > n+1:
            shift = -fp.coeff(z, m-1)/m
        elif n >= 1:
            shift = -gp.coeff(z, n-1)/n
        else:
            shift = 0
        fq, gq = reduced(fp.subs(z, z+shift), gp.subs(z, z+shift))
        assert s.expand(fq-f) == 0 and s.expand(gq-g) == 0
        assert s.simplify(shift) == (-u if (m, n) != (1, 0) else 0)

        # Binary Wronskian determines the actual infinity vanishing order.
        wr = s.Poly(s.expand((s.diff(binary_f, x)*s.diff(binary_g, y)
                             - s.diff(binary_f, y)*s.diff(binary_g, x))/6),
                    x, y)
        infinity_order = min(powers[1] for powers, coeff in wr.terms()
                             if coeff != 0)
        assert infinity_order == 11-m-n >= 6
        assert wr.coeff_monomial(x**(m+n-1)*y**(11-m-n)) == m-n

        # Diagonal SL2 action on sextics: x -> t*x, y -> y/t.
        ft = s.expand(binary_f.subs({x: t*x, y: y/t}, simultaneous=True)
                      .subs(y, 1).subs(x, z))
        gt = s.expand(binary_g.subs({x: t*x, y: y/t}, simultaneous=True)
                      .subs(y, 1).subs(x, z))
        amplitude = s.simplify(ft.coeff(z, m)*gt.coeff(z, n))
        k = 6-m-n
        assert amplitude == t**(-2*k)
        ft, gt = reduced(ft, gt)
        weights = []
        for poly, coefficients in ((ft, av), (gt, bv)):
            for degree, parameter in coefficients.items():
                multiplier = s.simplify(s.diff(poly.coeff(z, degree), parameter))
                exponent = multiplier.as_powers_dict().get(t, 0)
                assert exponent % 2 == 0
                weights.append(int(exponent//2) % k)
        assert weights == expected_weights[index]

        # Compare every exterior-square coefficient before/after normalization.
        for i, j in combinations(range(7), 2):
            original = f.coeff(z, i)*g.coeff(z, j)-f.coeff(z, j)*g.coeff(z, i)
            normalized = (ft.coeff(z, i)*gt.coeff(z, j)
                          - ft.coeff(z, j)*gt.coeff(z, i))
            assert s.simplify(amplitude*normalized
                              - original*t**(2*(i+j-6))) == 0
        dimension = len(av)+len(bv)
        assert dimension == expected_dimensions[index]
        assert k == expected_mu[index]
        summaries.append(((m, n), (6-m, 6-n), dimension, k, weights))
    print('All nine normal forms: SL2 translations, monic reduction, '
          'Wronskian orders and all21 torus wedge coefficients verified.')
    print('Rows (degrees, vanishing sequence, parameter count, mu-order, weights):')
    for row in summaries:
        print(' ', row)


def main():
    x, y, d = s.symbols('x y d')
    basis = [x**(6-i)*y**i for i in range(7)]
    columns = []
    for a, b in combinations(range(7), 2):
        f, g = basis[a], basis[b]
        wr = s.expand((s.diff(f, x)*s.diff(g, y)
                       - s.diff(f, y)*s.diff(g, x))/6)
        assert wr == (b-a)*x**(11-a-b)*y**(a+b-1)
        columns.append(s.Matrix([wr.coeff(x, 10-i).coeff(y, i)
                                 for i in range(11)]))
    assert s.Matrix.hstack(*columns).rank() == 11

    dimension = (s.prod(d+j for j in range(2, 7))
                 * s.prod(d+j for j in range(1, 6))
                 / (factorial(6)*factorial(5)))
    h = (1, 10, 20, 10, 1)
    series_coefficient = sum(
        h[j]*s.prod(d+10-j-k for k in range(10))/factorial(10)
        for j in range(5))
    assert s.expand(dimension-series_coefficient) == 0
    assert tableaux((5, 5), (0, 0)) == sum(h) == 42
    shapes = ((5, 1), (4, 2), (3, 3))
    multiplicities = [tableaux(shape, (0, 0)) for shape in shapes]
    residual_degrees = [tableaux((5, 5), shape) for shape in shapes]
    assert multiplicities == [5, 9, 5]
    assert residual_degrees == [1, 3, 2]
    assert sum(m*n for m, n in zip(multiplicities, residual_degrees)) == 42
    unstable = [(a, b) for a, b in combinations(range(7), 2) if a+b >= 7]
    minimal = [(a, b) for a, b in unstable
               if not any(c <= a and e <= b and (c, e) != (a, b)
                          for c, e in unstable)]
    assert minimal == [(1, 6), (2, 5), (3, 4)]
    print('Wronski projection: rank11; all21 monomial formulas exact over QQ.')
    print('Grassmann Hilbert numerator:', h, '; degree:', sum(h))
    print('Minimal unstable vanishing sequences:', minimal)
    print('Fixed sixfold-root cycle multiplicities:', multiplicities)
    print('Reduced Schubert degrees:', residual_degrees, '; weighted degree42.')
    check_unstable_normal_forms()


if __name__ == '__main__':
    main()
