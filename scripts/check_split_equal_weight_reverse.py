#!/usr/bin/env python3
"""Check the rigidity rank for the equal-weight rank-two reverse coupling."""
import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_linear_kernel_extensions import K, SPLIT_Q, U, V, W, split_lift
from check_paired_linear_kernels import contract


def main():
    t = s.Symbol("t")
    identity = s.eye(5)
    field = s.QQ.frac_field(t)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    F = s.zeros(3)
    F[2, 0], F[2, 1] = -1, 1
    J = s.zeros(3)
    J[2, 0], J[2, 1] = 1 - t, 1 + t
    D1 = s.eye(3) - J
    D = s.diag(s.zeros(2), D1)
    A = s.diag(1 / (t + 1), 1 / (t - 1), D1 * F)
    A[2:5, :2] = D1 * s.eye(3)[:, :2]
    B = identity - D - t * A

    extension = split_lift(W**2 - V**2, W**2)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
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
    assert DomainMatrix.hstack(*columns).rank() == 23
    print("Verified incidence rank 18 and rigidity rank 23 over QQ(t).")


if __name__ == "__main__":
    main()
