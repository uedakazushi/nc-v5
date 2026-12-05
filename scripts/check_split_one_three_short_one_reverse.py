#!/usr/bin/env python3
"""Check the four terminal-weight reverse-only split (1,3) forms."""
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

    extension = split_lift(W**2 - V**2, U * W)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    L = s.zeros(3)
    L[1, 0] = 1
    for epsilon in (1, -1):
        j = 1 + t * epsilon
        rho = 1 / (t * j)
        F = s.Matrix([[0, 0], [epsilon, 0]])
        J = s.Matrix([[0, 0], [j, 0]])
        D1 = s.eye(2) - J
        D = s.diag(L, D1)
        for delta in (1, -1):
            X = s.diag(1 / t, 1 / (t + epsilon), 1 / (t + delta))
            X[1, 2] = j if epsilon == delta else 0
            A = s.diag((s.eye(3) - L) * X, D1 * F)
            A[3:5, 0] = rho * D1[:, 1]
            A[3:5, 2] = D1[:, 0]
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
            expected = 23 if epsilon == delta else 22
            assert DomainMatrix.hstack(*columns).rank() == expected
    print("Verified incidence rank 18 and rigidity ranks 22 and 23 over QQ(t).")


if __name__ == "__main__":
    main()
