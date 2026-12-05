#!/usr/bin/env python3
"""Check the last reverse-only forms at common terminal weight."""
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

    extension = split_lift(W**2 - V**2, W**2)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    L = s.zeros(3)
    L[1, 0] = 1
    F = s.Matrix([[0, 0], [1, 0]])
    D1 = s.eye(2) - t * F
    D = s.diag(L, D1)
    for epsilon in (1, -1):
        X = s.eye(3) / (t + epsilon)
        X[2, 1] = 1
        A = s.diag((s.eye(3) - L) * X, D1 * F)
        A[3:5, 0] = (t - epsilon) * D1[:, 1] / 2
        A[3:5, 1] = D1[:, 0]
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
        assert DomainMatrix.hstack(*columns).rank() == 22

    print("Verified incidence rank 18 and rigidity rank 22 over QQ(t).")


if __name__ == "__main__":
    main()
