#!/usr/bin/env python3
"""Exact rank checks for four-component quadratic kernels opposite a linear kernel."""

from itertools import product

import sympy as s

from check_linear_kernel_extensions import (
    JORDAN_Q, K, SPLIT_Q, U, V, W, VARIABLES, jordan_lift, split_lift,
)
from check_paired_linear_kernels import contract, projected_map


def pivot(matrix, parameters):
    columns = matrix.rref()[1]
    rows = matrix[:, columns].T.rref()[1]
    submatrix = matrix[rows, columns]
    numerator, denominator = s.cancel(submatrix.det()).as_numer_denom()
    for polynomial in (numerator, denominator):
        if parameters:
            assert len(s.Poly(polynomial, *parameters).terms()) == 1 and polynomial != 0
        else:
            assert polynomial != 0
    return rows, columns, submatrix


def quadratic_edges(line):
    u, v = [z for z in VARIABLES if z != line]
    return [s.Matrix([s.diff(f, z)/2 for z in VARIABLES]) for f in (u**2, u*v, v**2)]


def check_case(kind, a, b):
    parameters = tuple(x for x in (a, b) if x != 0)
    if kind == 'Jordan':
        quotient, extension, p, h = JORDAN_Q, jordan_lift(U*V, a*U**2+b*U*V), V, U
    else:
        quotient, extension, p, h = SPLIT_Q, split_lift(V*W, a*U**2+b*U*W), W, V
    matrix = K.row_join(extension).col_join(s.zeros(2, 3).row_join(quotient))
    middle = contract(matrix, K)
    rank_two = contract(matrix, s.Matrix([[p]]))
    rank_three = contract(matrix, s.Matrix([[h]]))
    rows, columns, submatrix = pivot(middle, parameters)
    assert len(rows) == 13
    assert len(pivot(rank_two, parameters)[0]) == 2
    assert len(pivot(rank_three, parameters)[0]) == 3

    right_middle = s.Matrix.hstack(*middle.nullspace())
    left_middle = s.Matrix.hstack(*middle.T.nullspace()).T
    left_two = s.Matrix.hstack(*rank_two.T.nullspace()).T
    left_three = s.Matrix.hstack(*rank_three.T.nullspace()).T
    right_two = s.Matrix.hstack(*rank_two.nullspace())

    first_at_two = projected_map(
        [edge.T for edge in quadratic_edges(p)],
        lambda edge: left_two * contract(matrix, edge) * right_middle,
    )
    assert len(pivot(first_at_two, parameters)[0]) == 3

    first_basis = [edge.T for edge in quadratic_edges(h)]
    last_basis = quadratic_edges(p)
    first_map = projected_map(
        first_basis, lambda edge: left_three * contract(matrix, edge) * right_middle
    )
    last_map = projected_map(
        last_basis, lambda edge: left_middle * contract(matrix, edge) * right_two
    )
    assert len(pivot(first_map, parameters)[0]) == len(pivot(last_map, parameters)[0]) == 2
    first_coefficients, = first_map.nullspace()
    last_coefficients, = last_map.nullspace()
    c, d, x, y, z = s.symbols('c d x y z')
    first_edge = c * sum((coef * edge for coef, edge in zip(first_coefficients, first_basis)),
                         s.zeros(1, 3))
    last_edge = d * sum((coef * edge for coef, edge in zip(last_coefficients, last_basis)),
                        s.zeros(3, 1))
    if kind == 'Jordan':
        assert first_edge == s.Matrix([[0, c*V, 0]])
        assert last_edge == s.Matrix([d*U, 0, 0])
    else:
        assert first_edge == s.Matrix([[0, 0, c*W]])
        assert last_edge == s.Matrix([d*V/2, d*U/2, 0])

    inverse_on_pivots = s.zeros(15)
    inverse = submatrix.inv()
    for i, column in enumerate(columns):
        for j, row in enumerate(rows):
            inverse_on_pivots[column, row] = inverse[i, j]
    corner = left_three * (
        contract(matrix, s.Matrix([[x*U+y*V+z*W]]))
        - contract(matrix, first_edge) * inverse_on_pivots * contract(matrix, last_edge)
    ) * right_two
    if kind == 'Jordan':
        expected = (s.Matrix([[z/a, z, -c*d/a], [0, 0, z]]) if a != 0
                    else s.Matrix([[-z, 0, c*d], [0, 0, z]]))
    else:
        expected = s.Matrix([[-x, c*d, 0], [0, x, 0]])
    assert (corner - expected).applyfunc(s.cancel) == s.zeros(2, 3)


if __name__ == '__main__':
    a, b = s.symbols('a b')
    for kind, a_value, b_value in product(('Jordan', 'split'), (0, a), (0, b)):
        check_case(kind, a_value, b_value)
    print('Eight coefficient strata: pivot units, edge restrictions, and corner identities verified.')
