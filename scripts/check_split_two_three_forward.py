#!/usr/bin/env python3
"""Check the final two forward-only multiplicity-two split (2,3) forms."""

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

    extension = split_lift(W**2 - V**2, W**2)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    L = s.zeros(3)
    L[1, 0] = 1
    F = s.Matrix([[0, 0], [1, 0]])
    D = s.diag(L, s.eye(2) - t * F)
    for sign in (1, -1):
        root = 1 / (t + sign)
        other_root = 1 / (t - sign)
        eta = (1 - t * other_root) / (other_root - root)
        P = s.Matrix([[0, 1], [t + eta, 0], [eta, 0]])
        A = s.diag((s.eye(3) - L) * s.diag(root, root, other_root), F)
        A[:3, 3:5] = (s.eye(3) - L) * P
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
        assert DomainMatrix.hstack(*columns).rank() == 23

    print("Verified incidence rank 18 and second rigidity rank 23 over QQ(t).")


if __name__ == "__main__":
    main()
