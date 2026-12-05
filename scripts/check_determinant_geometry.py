#!/usr/bin/env python3
"""Exact determinant/Bezoutian comparison for the V5 tangent space.

2026-12-05 / v0.4. All identities are over QQ. The comparison concerns the
first nonzero determinant coefficient at the classical tensor. It does not
identify arbitrary finite deformations with Poncelet curves.
"""

from itertools import combinations
import json

import sympy as s

from check_relation_net import Z, MONOMIALS5, tensor_slice_determinant
from check_tensor_obstruction import (build_linear_data, exterior_action,
                                      irreducible_basis, pivot_columns,
                                      tensor_action)


WEDGE_PAIRS = tuple(combinations(range(7), 2))
DELTA = 4*Z[0]*Z[2]-Z[1]**2


def laplacian(p):
    return s.diff(p, Z[0], Z[2])-s.diff(p, Z[1], 2)


def harmonic_transform(p):
    return s.expand(p-DELTA*laplacian(p)/24)


def harmonic_inverse(p):
    return s.expand(p+DELTA*laplacian(p)/6
                    -DELTA**2*laplacian(laplacian(p))/24)


def polynomial_vector(p):
    poly = s.Poly(p, *Z)
    return s.Matrix([poly.coeff_monomial(m) for m in MONOMIALS5])


def polynomial_of(vector):
    return s.expand(sum(a*m for a, m in zip(vector, MONOMIALS5)))


def bezout_matrix():
    """B(f wedge g)(uv,-u-v,1)=(f(1,u)g(1,v)-f(1,v)g(1,u))/(v-u)."""
    u, v = s.symbols('u v')
    monomials = tuple(u**i*v**j for i in range(6) for j in range(6))
    substitution = {Z[0]: u*v, Z[1]: -u-v, Z[2]: 1}
    evaluations = [s.Poly(m.subs(substitution), u, v) for m in MONOMIALS5]
    descent = s.Matrix([[p.coeff_monomial(m) for p in evaluations]
                        for m in monomials])
    inputs = []
    for i, j in WEDGE_PAIRS:
        p = s.Poly(s.cancel((u**i*v**j-u**j*v**i)/(v-u)), u, v)
        inputs.append(s.Matrix([p.coeff_monomial(m) for m in monomials]))
    inputs = s.Matrix.hstack(*inputs)
    rows = pivot_columns(descent.T)
    result = descent[rows, :].inv()*inputs[rows, :]
    assert descent*result == inputs
    assert result.det() != 0
    return result


def slice_to_wedge(data):
    tangent = data['G'].row_join(data['S'])
    rows = pivot_columns(tangent.T)
    projection = tangent[rows, :].inv()[-21:, :]
    actions = {
        kind: projection*(tensor_action(tuple(range(4)), kind)*data['S'])[rows, :]
        for kind in ('h', 'e', 'f')
    }
    tensor_basis = irreducible_basis(actions, [10, 6, 2])
    wedge_basis = irreducible_basis({
        kind: exterior_action(6, 2, kind) for kind in ('h', 'e', 'f')
    }, [10, 6, 2])
    # This is the source scaling certified in compare_plucker(), not an
    # arbitrary identification of the three multiplicity-one summands.
    scaling = s.diag(*([1]*11+[s.Rational(8, 3)]*7+[2]*3))
    return tensor_basis*scaling.inv()*wedge_basis.inv(), wedge_basis


def skew_matrix(vector):
    matrix = s.zeros(7)
    for coefficient, (i, j) in zip(vector, WEDGE_PAIRS):
        matrix[i, j], matrix[j, i] = coefficient, -coefficient
    return matrix


def main():
    data = build_linear_data()
    change, wedge_basis = slice_to_wedge(data)
    determinant = tensor_slice_determinant(data)*change
    bezout = bezout_matrix()
    transform = s.Matrix.hstack(*[
        polynomial_vector(harmonic_transform(m)) for m in MONOMIALS5
    ])
    inverse = s.Matrix.hstack(*[
        polynomial_vector(harmonic_inverse(m)) for m in MONOMIALS5
    ])
    assert inverse*transform == s.eye(21)
    assert transform*inverse == s.eye(21)
    assert determinant == -1296000*transform*bezout
    irreducible = wedge_basis.inv()*bezout.inv()*determinant*wedge_basis
    expected = [-1296000]*11+[-324000]*7+[216000]*3
    assert irreducible == s.diag(*expected)

    index = WEDGE_PAIRS.index((0, 3))
    source = s.eye(21)[:, index]
    p = polynomial_of(bezout*source)
    assert p == s.expand(Z[2]**3*(Z[1]**2-Z[0]*Z[2]))
    transformed = harmonic_transform(p)
    assert transformed == 3*Z[1]**2*Z[2]**3/4
    uncorrected = bezout.inv()*polynomial_vector(transformed)
    expected_wedge = s.zeros(21, 1)
    expected_wedge[index] = s.Rational(3, 4)
    expected_wedge[WEDGE_PAIRS.index((1, 2))] = s.Rational(3, 4)
    assert uncorrected == expected_wedge
    assert skew_matrix(source).rank() == 2
    assert skew_matrix(uncorrected).rank() == 4
    assert bezout.inv()*inverse*polynomial_vector(transformed) == source

    print(json.dumps({
        'field': 'QQ (exact)',
        'comparison_matrix': [21, 21],
        'all_determinant_coefficients_verified': True,
        'determinant_to_bezout_scalar': -1296000,
        'irreducible_multipliers_F10_F6_F2': [-1296000, -324000, 216000],
        'normalized_harmonic_multipliers': ['1', '1/4', '-1/6'],
        'transform': 'T=1-Delta*L/24',
        'inverse': 'T^(-1)=1+Delta*L/6-Delta^2*L^2/24',
        'uncorrected_example_wedge_rank': 4,
        'corrected_example_wedge_rank': 2,
        'scope': 'tangent determinant and integrable first-order directions',
    }, indent=2))


if __name__ == '__main__':
    main()
