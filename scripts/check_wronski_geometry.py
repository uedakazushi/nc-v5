#!/usr/bin/env python3
"""Exact finite numerical identities used in the Wronski geometry section.

Finite-flatness, Cohen--Macaulayness and the nullcone support statements
are proved in the manuscript. These checks certify the representation
projection, all monomial vanishing orders, Hilbert numerator and tableau
counts; they do not compute an invariant-theoretic nullcone ideal.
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


if __name__ == '__main__':
    main()
