#!/usr/bin/env python3
"""Exact checks of double-line endomorphisms and gluing at the boundary."""

import sympy as s

from check_linear_kernel_extensions import JORDAN_Q, K, U, V, W, jordan_lift
from check_paired_linear_kernels import contract, extension_basis


def net(P, Q, C):
    m, n = P.shape
    first = s.zeros(m).row_join(P).col_join((-Q).row_join(s.zeros(n)))
    second = s.diag(s.eye(m), C)
    third = s.diag(s.zeros(m), s.eye(n))
    return U * first + V * second + W * third


def check_gluing():
    P = s.eye(3)[:2, :]
    Q = s.eye(3)[:, :2]
    C = s.Matrix([[0, 1, 0], [0, 0, 1], [0, 0, 0]])
    for name, second, expected in (
        ('surjective upper block', net(P, s.zeros(3, 2), C), 0),
        ('injective lower block', net(s.zeros(2, 3), Q, C), 2),
    ):
        left = s.Matrix.hstack(*contract(K, second).T.nullspace()).T
        right = s.Matrix.hstack(*contract(JORDAN_Q, second).nullspace())
        assert left.rows == 3 and right.cols == 4
        for f, g in ((U*V, V**2), (V**2, U**2)):
            assert (left * contract(jordan_lift(f, g), second) * right).rank() == expected
        if expected == 0:
            for basis in extension_basis('Jordan', (U, V, W)):
                assert left * contract(basis, second) * right == s.zeros(3, 4)
        print(f'{name}: gluing ranks {expected} in types 5 and 7')


def check_rank_two_endomorphisms():
    for m in (3, 4, 5):
        n = 5 - m
        B = s.zeros(m)
        for i in range(m - 3):
            B[i, i + 1] = 1
        S = s.Matrix(m, m, lambda i, j: (i + 2*j + 1)**2)
        A = S * B - B * S
        P = s.eye(m)[:, :n]
        Q = s.eye(m)[:n, :]
        column = s.Matrix.vstack(B, A, Q).nullspace()[0]
        row = B.row_join(A).row_join(P).T.nullspace()[0].T
        endomorphism = s.diag(column * row, s.zeros(n)) if n else column * row
        first = A.row_join(P).col_join((-Q).row_join(s.zeros(n)))
        second = U * first + V * s.diag(s.eye(m), s.zeros(n)) + W * s.diag(B, s.eye(n))
        assert second.diff(W).rank() == 2
        assert endomorphism.rank() == 1 and endomorphism * second == second * endomorphism
        print(f'Dimension {m} + {n}: verified a rank-one endomorphism')


def check_pure_v_chains():
    x, y = s.symbols('x y')
    for a, b, diagonal in ((4, 1, (x, y - 2*x, x - 2*y, y)),
                           (3, 2, (x, -2*x, x))):
        B = s.Matrix(a, a, lambda i, j: int(j == i + 1))
        S = s.zeros(a)
        for i, coefficient in enumerate((x, y)[:a - 2]):
            S[i + 2, i] = coefficient
        A = S * B - B * S
        assert A * B - B * A == s.diag(*diagonal)
        short_to_long = {i - j - 2 for i in range(a) for j in range(b)}
        long_to_short = {i - j + 2 for i in range(a) for j in range(b)}
        assert short_to_long.isdisjoint(long_to_short)
        print(f'Jordan lengths {a} + {b}: verified diagonal and disjoint degree sets')


if __name__ == '__main__':
    check_gluing()
    check_rank_two_endomorphisms()
    check_pure_v_chains()
