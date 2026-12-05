#!/usr/bin/env python3
"""Verify the two terminal-short split (1,3) forms over QQ(t)."""

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_linear_kernel_extensions import K, SPLIT_Q, U, V, W, split_lift
from check_paired_linear_kernels import contract


def main():
    t = s.Symbol("t")
    field = s.QQ.frac_field(t)
    identity = s.eye(5)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    extension = split_lift(W**2 - V**2, U * W)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    L = s.zeros(3)
    L[1, 0] = 1
    P = s.zeros(3, 2)
    P[0, 0] = 1
    q = s.zeros(2, 3)
    q[0, 2] = 1
    for sign in (1, -1):
        X = s.diag(1 / t, 1 / t, 1 / (t + sign))
        J = s.Matrix([[0, 0], [1 - sign * t, 0]])
        F = s.Matrix([[0, 0], [-sign, 0]])
        D1 = s.eye(2) - J
        S0 = s.eye(3) - L
        D = s.diag(L, D1)
        A = (S0 * X).row_join(S0 * P).col_join((D1 * q).row_join(F))
        B = identity - D - t * A
        incidence = over_field(contract(first, U * D + V * B + W * A))
        assert incidence.rank() == 18
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        columns = []
        for arrow in (U, V, W):
            for row in range(5):
                for column in range(5):
                    variation = arrow * identity[:, row] * identity[column, :]
                    projected = left * over_field(contract(first, variation)) * right
                    columns.append(over_field(s.Matrix(list(projected.to_Matrix()))))
        assert DomainMatrix.hstack(*columns).rank() == 21

    print("Verified incidence rank 18 and second rigidity rank 21 over QQ(t).")


if __name__ == "__main__":
    main()
