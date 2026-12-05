#!/usr/bin/env python3
"""Check the four two-way semisimple forms with weight gap two."""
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

    for epsilon in (1, -1):
        F = s.zeros(3)
        F[1, 0] = F[2, 1] = 1
        D1 = (s.eye(3) + (t - epsilon) * F).inv()
        D = s.diag(s.zeros(2), D1)
        A = s.diag(1 / t, 1 / (t + epsilon), D1 * F)
        A[0, 3] = 1
        A[2:5, 1] = D1[:, 0]
        B = identity - D - t * A
        for second_class, expected_rank in ((U * W, 23), (W**2, 22)):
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

    print("Verified incidence rank 18 and rigidity ranks 23 and 22 over QQ(t).")


if __name__ == "__main__":
    main()
