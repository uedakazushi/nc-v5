#!/usr/bin/env python3
"""Check boundary examples of the rank-two product defect image family."""

import sympy as s


def check_case(X, T, D):
    H = s.Matrix([[2, 3, 5], [7, 11, 13]])
    z2 = s.Matrix([[1, 2, 3]])
    z1 = z2 * (T - s.trace(X) * s.eye(3)) + (D * H)[1, :]
    Z = z1.col_join(z2)
    A = X.row_join(H).col_join(s.zeros(3, 2).row_join(T))
    R = D.row_join(Z).col_join(s.zeros(3, 5))
    B = (R - s.eye(5)) * A.inv()
    commutator = A * B - B * A
    assert R.rank() == 2 and commutator.rank() == 1
    assert commutator[1:, :] == s.zeros(4, 5)
    left = s.eye(5)[1:, :]
    right = s.Matrix.hstack(*R.nullspace())
    basis = (s.eye(5), A, A**2, A**3, -B, B**2)
    gluing = s.Matrix.hstack(*(s.Matrix(list(left * matrix * right)) for matrix in basis))
    rank = gluing.rank()
    assert rank <= 5
    return rank


def main():
    X = s.Matrix([[0, -4], [1, 4]])
    cases = {
        'invertible D, shared eigenvalue': (s.diag(2, 3, 5), s.eye(2)),
        'nilpotent D, shared eigenvalue': (s.diag(2, 3, 5), X - 2 * s.eye(2)),
        'nilpotent D, scalar T': (3 * s.eye(3), X - 2 * s.eye(2)),
        'zero D, noncyclic T': (s.diag(2, 2, 3), s.zeros(2)),
        'zero D, Jordan T': (s.Matrix([[2, 1, 0], [0, 2, 1], [0, 0, 2]]), s.zeros(2)),
    }
    X_split = s.Matrix([[0, -6], [1, 5]])
    print('rank-one D with nonzero eigenvalue:', check_case(X_split, s.diag(2, 2, 3),
                                                            X_split - 2 * s.eye(2)))
    for label, (T, D) in cases.items():
        print(f'{label}: {check_case(X, T, D)}')


if __name__ == '__main__':
    main()
