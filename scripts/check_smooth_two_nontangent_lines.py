#!/usr/bin/env python3
"""Exact gluing ranks in the two non-tangent factor branch."""

from itertools import product

import sympy as s

from check_smooth_repeated_factors import jordan_block


def cyclic_data(sizes, first_value):
    matrix = s.diag(*(jordan_block(first_value + i, size)
                      for i, size in enumerate(sizes)))
    vector, covector = s.zeros(sum(sizes), 1), s.zeros(1, sum(sizes))
    offset = 0
    for size in sizes:
        vector[offset + size - 1] = 1
        covector[offset] = 1
        offset += size
    return matrix, vector, covector


def check_case(e_sizes, t_sizes):
    X, p, _ = cyclic_data(e_sizes, 2)
    T, _, q = cyclic_data(t_sizes, 5)
    entries = s.symbols('u:6')
    U = s.Matrix(2, 3, entries)
    solution, = s.linsolve(list(X * U - U * T - p * q), entries)
    U = s.Matrix(2, 3, solution)
    A = s.diag(X, T)
    B = (s.eye(2) + X).row_join(U).col_join(s.zeros(3, 2).row_join(-T.inv()))
    commutator = A * B - B * A
    R = s.eye(5) + B * A
    assert commutator.rank() == 1 and R.rank() == 2
    left = s.Matrix.hstack(*commutator.T.nullspace()).T
    right = s.Matrix.hstack(*R.nullspace())
    basis = (s.eye(5), A, A**2, A**3, -B, B**2)
    gluing = s.Matrix.hstack(*(s.Matrix(list(left * matrix * right)) for matrix in basis))
    assert gluing.rank() == 5, (e_sizes, t_sizes)
    return gluing.rank()


def main():
    for e_sizes, t_sizes in product(((2,), (1, 1)), ((3,), (2, 1), (1, 1, 1))):
        print(f'E={e_sizes} T={t_sizes} gluing rank={check_case(e_sizes, t_sizes)}')


if __name__ == '__main__':
    main()
