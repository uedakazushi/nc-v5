#!/usr/bin/env python3
"""Verify the arrow stabilizers used for the double-line monomial branches."""

import sympy as s

from check_jordan_split_singular import arrow_stabilizer
from check_linear_kernel_extensions import JORDAN_Q, K, U, V, jordan_lift, unit


def main():
    shear_u = unit(2, 0, (3, 3))
    shear_v = unit(2, 1, (3, 3))
    cases = (
        (3, U**2, V**2, (shear_u, shear_v)),
        (5, U*V, V**2, (shear_u, s.diag(s.Rational(1, 2), 1, 0))),
        (7, V**2, U**2, (shear_u, s.diag(2, 1, 0))),
    )
    for label, f, g, actions in cases:
        first = K.row_join(jordan_lift(f, g)).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
        span = s.Matrix.hstack(*(s.Matrix(list(action)) for action in arrow_stabilizer(first)))
        required = s.Matrix.hstack(*(s.Matrix(list(action)) for action in actions))
        assert span.row_join(required).rank() == span.rank()
        print(f'Double-line type {label}: verified two arrow lifts')


if __name__ == '__main__':
    main()
