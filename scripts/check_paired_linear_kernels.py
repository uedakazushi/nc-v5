#!/usr/bin/env python3
"""Exact block certificates for pairs of linear primitive kernels."""

from itertools import product

import sympy as s

from check_linear_kernel_extensions import (
    J, JORDAN_Q, K, SPLIT_Q, U, V, W, VARIABLES, jordan_lift, split_lift,
)


def contract(first, second):
    return sum(
        (s.kronecker_product(first.diff(z), second.diff(z)) for z in VARIABLES),
        s.zeros(first.rows * second.rows, first.cols * second.cols),
    )


def extension_basis(kind, coordinates):
    u, v, w = VARIABLES
    if kind == 'Jordan':
        first = second = (u**2, u*v, v**2)
        lift = jordan_lift
    else:
        first, second = (v**2, v*w, w**2), (u**2, u*w, w**2)
        lift = split_lift
    basis = [lift(f, 0) for f in first] + [lift(0, g) for g in second]
    change = dict(zip(VARIABLES, coordinates))
    return [matrix.subs(change, simultaneous=True) for matrix in basis]


def projected_map(basis, project):
    return s.Matrix.hstack(*(s.Matrix(list(project(matrix))) for matrix in basis))


def generic_extension(basis, constraints, prefix):
    directions = s.Matrix.hstack(*constraints.nullspace())
    parameters = s.symbols(f'{prefix}:{directions.cols}')
    coefficients = directions * s.Matrix(parameters)
    extension = sum((coefficient * matrix for coefficient, matrix in zip(coefficients, basis)),
                    s.zeros(*basis[0].shape))
    return extension, parameters


def check_pair(first_kind, second_kind, opposite):
    if first_kind == 'Jordan':
        first_quotient, p, b, q = JORDAN_Q, V, U, W
    else:
        first_quotient, p, b, q = SPLIT_Q, W, V, U
    if second_kind == 'Jordan':
        second_quotient = p*s.eye(2) + b*J
        second_coordinates = (b, q, p)
    else:
        second_quotient = s.diag(p, b)
        second_coordinates = (p, b, q)

    first_basis = extension_basis(first_kind, VARIABLES)
    second_basis = extension_basis(second_kind, second_coordinates)
    if opposite:
        second_quotient = second_quotient.T
        second_basis = [matrix.T for matrix in second_basis]

    first_block = contract(K, second_quotient)
    bottom_block = contract(first_quotient, K)
    middle_block = contract(first_quotient, second_quotient)
    assert (first_block.rank(), bottom_block.rank(), middle_block.rank()) == (4, 4, 1)
    left = s.Matrix.hstack(*first_block.T.nullspace()).T
    right_middle = s.Matrix.hstack(*middle_block.nullspace())
    first_constraints = projected_map(
        first_basis, lambda extension: left * contract(extension, second_quotient) * right_middle
    )
    assert first_constraints.rank() == 3
    if not opposite:
        return

    left_middle = s.Matrix.hstack(*middle_block.T.nullspace()).T
    right = s.Matrix.hstack(*bottom_block.nullspace())
    second_constraints = projected_map(
        second_basis, lambda extension: left_middle * contract(first_quotient, extension) * right
    )
    first_extension, (m0, _, m2) = generic_extension(first_basis, first_constraints, 'm')
    second_extension, n = generic_extension(second_basis, second_constraints, 'n')

    row, column = next((i, j) for i, j in product(range(4), repeat=2) if middle_block[i, j])
    inverse_on_pivot = s.zeros(4)
    inverse_on_pivot[column, row] = 1 / middle_block[row, column]
    corner = left * (
        contract(first_extension, second_extension)
        - contract(K, second_extension) * contract(K, K).inv() * contract(first_extension, K)
        - contract(first_extension, second_quotient) * inverse_on_pivot
        * contract(first_quotient, second_extension)
    ) * right

    if first_kind == second_kind == 'Jordan':
        assert len(n) == 5
        expected = s.diag(0, m0*n[0] + m2*(n[1] - n[3])/2)
    elif first_kind == 'Jordan':
        assert len(n) == 4
        expected = s.zeros(2)
    elif second_kind == 'Jordan':
        assert len(n) == 4
        expected = s.Matrix([[0, m2*(n[0] + n[1])/2],
                             [m0*(n[0] + n[1]), m2*(n[2] + n[3])/2]])
    else:
        assert len(n) == 4
        assert first_extension[1, 0] == m0*W
        expected = s.Matrix([[m0*(n[2] + n[3])/2, -m2*(n[2] + n[3])/2],
                             [m0*n[0]/2, m2*n[0]/2]])
    assert (corner - expected).applyfunc(s.expand) == s.zeros(2)


if __name__ == '__main__':
    for kinds in product(('Jordan', 'split'), repeat=2):
        for opposite_orientation in (False, True):
            check_pair(*kinds, opposite_orientation)
    print('Four quotient pairs in both orientations: exact rank and corner identities verified.')
