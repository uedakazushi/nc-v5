#!/usr/bin/env python3
"""Check the two-small-block contraction formulas used for double-line type 8."""

import sympy as s

from check_linear_kernel_extensions import JORDAN_Q, K, U, V, W, jordan_lift
from check_paired_linear_kernels import contract, extension_basis


def check_case(X, P, Q, F, t):
    m, n = X.rows, F.rows
    D1 = s.eye(n)
    D1[0, 1] = 1
    A = X.row_join(P).col_join(Q.row_join(F))
    D = s.diag(s.zeros(m), D1)
    V0 = s.eye(5) - t*A - D
    N = U*A + V*V0 + W*D
    left = s.Matrix.hstack(*contract(K, N).T.nullspace()).T
    right = s.Matrix.hstack(*contract(JORDAN_Q, N).nullspace())
    commutator = A*D - D*A
    rows = s.Matrix.hstack(*commutator.T.nullspace()).T
    mapped = (rows*A).row_join(rows*V0).row_join(rows*D)
    assert mapped.rank() == left.rows
    assert mapped * contract(K, N) == s.zeros(left.rows, 15)
    assert right.cols == 2*m-X.rank()

    extension = jordan_lift(V**2-U**2, 0)
    direct = mapped * contract(extension, N) * right
    assert direct == rows * (V0**2-A**2) * right[:5, :]
    if X.is_zero_matrix and Q.is_zero_matrix and P.rank() == m:
        for block in extension_basis('Jordan', (U, V, W)):
            assert left * contract(block, N) * right == s.zeros(left.rows, right.cols)
    return left.rows, right.cols, direct.rank()


def main():
    print('Upper, zero X:', check_case(s.zeros(2), s.eye(3)[:2, :],
                                        s.zeros(3, 2), s.zeros(3), 2))
    print('Lower, rank-one X:', check_case(s.diag(0, s.Rational(1, 3)), s.zeros(2, 3),
                                           s.Matrix([[1, 0], [0, 0], [0, 0]]), s.zeros(3), 2))
    print('Upper, rank-one X:', check_case(s.diag(0, s.Rational(1, 3)),
                                           s.Matrix([[1, 0, 0], [0, 0, 0]]),
                                           s.zeros(3, 2), s.zeros(3), 2))
    print('Three-dimensional zero block:', check_case(s.diag(0, 1, 2),
                                                       s.Matrix([[1, 0], [0, 0], [0, 0]]),
                                                       s.zeros(2, 3), s.zeros(2), 2))


if __name__ == '__main__':
    main()
