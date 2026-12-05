#!/usr/bin/env python3
"""Check the final rank-two outgoing form of the split (0,3) chain."""
import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_linear_kernel_extensions import K, SPLIT_Q, U, V, W, split_lift
from check_paired_linear_kernels import contract


def main():
    t = s.Symbol('t')
    identity = s.eye(5)
    L = s.zeros(3)
    L[1, 0] = L[2, 0] = 1
    D = s.diag(L, s.eye(2))
    X = s.diag(1/t, 1/(t+1), 1/(t-1))
    A = s.diag((s.eye(3)-L)*X, s.zeros(2))
    A[3:5, 1:3] = s.eye(2)
    extension = split_lift(W**2-V**2, U**2)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    field = s.QQ.frac_field(t)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    incidence = over_field(contract(first, U*D + V*(identity-t*A-D) + W*A))
    left = incidence.transpose().nullspace()
    right = incidence.nullspace().transpose()
    assert left.shape == (7, 25) and right.shape == (25, 7)

    columns = []
    for arrow in (U, V, W):
        for i in range(5):
            for j in range(5):
                variation = arrow*identity[:, i]*identity[j, :]
                projected = left*over_field(contract(first, variation))*right
                columns.append(over_field(s.Matrix(list(projected.to_Matrix()))))
    assert DomainMatrix.hstack(*columns).rank() == 20
    print('Verified incidence rank 18 and second rigidity rank 20 over QQ(t)')


if __name__ == '__main__':
    main()
