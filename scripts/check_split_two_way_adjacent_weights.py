#!/usr/bin/env python3
"""Check the twelve adjacent-weight semisimple two-way forms."""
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
    F[1, 0] = F[2, 1] = 1
    for epsilon in (1, -1):
        cases = (
            (epsilon, 1 / t, U * W, 23),
            (epsilon, 1 / t, W**2, 22),
            (0, 1 / t, U * W, 23),
            (0, 1 / t, W**2, 21),
            (0, 1 / (t + 1), W**2, 23),
            (0, 1 / (t - 1), W**2, 23),
        )
        for delta, lower_eigenvalue, second_class, expected_rank in cases:
            J = t * F
            J[1, 0] -= epsilon
            J[2, 1] -= delta
            D1 = (s.eye(3) + J).inv()
            D = s.diag(s.zeros(2), D1)
            A = s.diag(lower_eigenvalue, 1 / (t + epsilon), D1 * F)
            A[0, 2] = 1
            A[2:5, 1] = D1[:, 0]
            B = identity - D - t * A

            extension = split_lift(W**2 - V**2, second_class)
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
            assert DomainMatrix.hstack(*columns).rank() == expected_rank

    print("Verified incidence rank 18 and rigidity ranks 21, 22, and 23 over QQ(t).")


if __name__ == "__main__":
    main()
