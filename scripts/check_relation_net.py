#!/usr/bin/env python3
"""The determinant of the first relation net gives 21 tangent coordinates.

2026-12-05 / v0.2. All ranks and polynomial identities are over QQ.
The determinant is a local coordinate construction, not a global invariant
classifying every AS-regular algebra of V5 type.
"""

from functools import reduce
from itertools import combinations_with_replacement
from math import gcd
import json

import sympy as s

from check_classical_tensor import transvectant_coefficient as transvectant
from check_classical_tensor import tensor_entries, flattening
from check_tensor_obstruction import (build_linear_data, matrix_rank,
                                      flatten_direction, pivot_columns)

Z = s.symbols('z0:3')
MONOMIALS5 = tuple(Z[0]**a * Z[1]**b * Z[2]**(5-a-b)
                   for a in range(6) for b in range(6-a))
NET_POSITIONS = tuple((i, j, a) for i in range(5)
                      for j in range(3) for a in range(5))


def classical_net():
    matrices = [s.Matrix(5, 5, lambda i, a:
                 transvectant(4, 2, 1, i, j)
                 * transvectant(4, 4, 4, i+j-1, a)
                 if 0 <= i+j-1 <= 4 else 0) for j in range(3)]
    scale = reduce(gcd, [int(v) for m in matrices for v in m if v])
    return tuple(m/scale for m in matrices)


def polynomial_net(matrices):
    return sum((z*m for z, m in zip(Z, matrices)), s.zeros(5))


def net_from_relations(relations):
    return tuple(s.Matrix(5, 5, lambda i, a: relations[3*i+j, a])
                 for j in range(3))


def determinant_derivative(matrices):
    adj = polynomial_net(matrices).adjugate().applyfunc(s.expand)
    columns = [s.Poly(Z[j]*adj[a, i], *Z)
               for i, j, a in NET_POSITIONS]
    return s.Matrix([[p.coeff_monomial(m) for p in columns]
                     for m in MONOMIALS5])


def net_gauge(matrices):
    columns = []
    for side in (0, 1):
        for p in range(5):
            for q in range(5):
                unit = s.zeros(5)
                unit[p, q] = 1
                variation = [unit*m if side == 0 else m*unit for m in matrices]
                columns.append(s.Matrix([variation[j][i, a]
                                         for i, j, a in NET_POSITIONS]))
    for p in range(3):
        for q in range(3):
            columns.append(s.Matrix([matrices[q][i, a] if j == p else 0
                                     for i, j, a in NET_POSITIONS]))
    return s.Matrix.hstack(*columns)


def tensor_slice_determinant(data):
    chart = data['charts'][0]
    pc = chart['pivot_columns']
    relations = chart['M'][:, pc]
    matrices = net_from_relations(relations)
    derivative = determinant_derivative(matrices)
    S = data['S']
    variations = []
    for a in range(S.cols):
        relation_variation = flatten_direction(chart, S[:, a])[:, pc]
        variations.append(s.Matrix(list(relation_variation)))
    coordinate_change = derivative*s.Matrix.hstack(*variations)
    assert coordinate_change.shape == (21, 21)
    assert matrix_rank(coordinate_change) == 21
    # The same map on the full ambient tensor annihilates every gauge tangent.
    P = chart['positions']
    extraction = s.SparseMatrix(75, 525,
        {(5*r+a, int(P[r, pc[a]])): 1 for r in range(15) for a in range(5)})
    assert derivative*extraction*data['J'] == s.zeros(21, 108)
    return coordinate_change


def main():
    matrices = classical_net()
    M = polynomial_net(matrices)
    assert M + M.T == s.zeros(5)
    assert M.det() == 0
    z0, z1, z2 = Z
    q = s.Matrix([z0**2, 2*z0*z1, 2*z0*z2+z1**2, 2*z1*z2, z2**2])
    assert M.adjugate().applyfunc(s.expand) == (64*q*q.T).applyfunc(s.expand)

    monomials4 = tuple(z0**a*z1**b*z2**(4-a-b)
                       for a in range(5) for b in range(5-a))
    products = [s.Poly(q[i]*q[j], *Z)
                for i, j in combinations_with_replacement(range(5), 2)]
    quartic_product = s.Matrix([[p.coeff_monomial(m) for p in products]
                                for m in monomials4])
    assert matrix_rank(quartic_product) == 15
    derivative, gauge = determinant_derivative(matrices), net_gauge(matrices)
    assert derivative.shape == (21, 75)
    assert gauge.shape == (75, 59)
    assert matrix_rank(derivative) == 21
    assert matrix_rank(gauge) == 54
    pc = pivot_columns(gauge)
    pr = pivot_columns(gauge[:, pc].T)
    assert gauge.extract(pr, pc).det() == -2**90
    assert derivative*gauge == s.zeros(21, 59)

    relations = s.Matrix([[matrices[j][i, a] for a in range(5)]
                          for i in range(5) for j in range(3)])
    original = flattening(tensor_entries()[0], (0, 1))
    assert matrix_rank(relations) == 5
    assert matrix_rank(relations.row_join(original)) == 5
    coordinate_change = tensor_slice_determinant(build_linear_data())
    print(json.dumps({
        'field': 'QQ',
        'classical_net_skew_and_singular': True,
        'adjugate_identity': 'adj(M)=64*q*q^T',
        'quartic_product_rank': 15,
        'determinant_derivative_rank': 21,
        'net_gauge_rank': 54,
        'deterministic_gauge_minor': '-2^90',
        'net_gauge_in_derivative_kernel': True,
        'matches_classical_first_relation_space': True,
        'tensor_slice_to_quintics_rank': matrix_rank(coordinate_change),
    }, indent=2))


if __name__ == '__main__':
    main()
