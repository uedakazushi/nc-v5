#!/usr/bin/env python3
"""Check the final one-way forms of the split (0,3) chain."""
import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_linear_kernel_extensions import K, SPLIT_Q, U, V, W, split_lift
from check_paired_linear_kernels import contract


def main():
    t = s.Symbol('t')
    identity = s.eye(5)
    L = s.zeros(3)
    L[1, 0] = L[2, 0] = 1
    X = s.diag(1/t, 1/(t+1), 1/(t-1))
    X_normalized = (s.eye(3)-L)*X
    outgoing_D = s.diag(L, s.eye(2))
    outgoing_A = s.diag(X_normalized, s.zeros(2))
    outgoing_A[3:5, 1:3] = s.eye(2)

    F = s.Matrix([[0, 0], [1, 0]])
    D1 = (s.eye(2)+t*F).inv()
    incoming_D = s.diag(L, D1)
    incoming_A = s.diag(X_normalized, D1*F)
    incoming_A[:3, 4] = (X-s.eye(3)/t)*L[:, 0]

    extension = split_lift(W**2-V**2, U**2)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    field = s.QQ.frac_field(t)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    variations = [
        over_field(contract(first, arrow*identity[:, i]*identity[j, :]))
        for arrow in (U, V, W) for i in range(5) for j in range(5)
    ]

    for D, A, expected in ((outgoing_D, outgoing_A, 20),
                           (incoming_D, incoming_A, 16)):
        incidence = over_field(contract(first, U*D + V*(identity-t*A-D) + W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == expected
        print(f'Verified incidence rank 18 and second rigidity rank {expected} over QQ(t)')


if __name__ == '__main__':
    main()
