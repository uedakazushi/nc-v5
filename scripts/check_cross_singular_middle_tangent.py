#!/usr/bin/env python3
"""Exact second-direction tangent certificate for singular middle-coordinate pencils."""
from itertools import product

import sympy as s

from check_linear_kernel_incidence import K, U, V, W, evaluate


def check():
    quotient = s.Matrix([[U, W], [0, V]])
    extension = s.Matrix([[0, -W], [W, 0], [0, W]])
    first_net = K.row_join(extension).col_join(
        s.zeros(2, 3).row_join(quotient)
    )
    identity = s.eye(5)
    checked = 0
    for t, sigma in product(range(1, 6), repeat=2):
        m = t * (t + 1)
        p_coefficient = s.zeros(5)
        p_coefficient[0, 1] = p_coefficient[1, 2] = 1
        p_coefficient[2, 3] = p_coefficient[1, 4] = 1
        p_coefficient[3, 2] = -s.Rational(1, m)
        p_coefficient[3, 3] = s.Rational(2 * t + 1, m)
        p_coefficient[0, 4] = sigma

        b_coefficient = s.zeros(5)
        b_coefficient[0, 1] = b_coefficient[1, 2] = 1
        b_coefficient[4, 4] = s.Rational(1, sigma)
        q_coefficient = identity - t * p_coefficient - sigma * b_coefficient
        incidence = evaluate(first_net, (p_coefficient, b_coefficient, q_coefficient))
        assert incidence.rank() == 18

        b_direction = s.zeros(5)
        b_direction[0, 0] = 1
        p_direction = b_direction.copy()
        p_direction[0, 4] = sigma**2
        q_direction = -t * p_direction - sigma * b_direction
        tangent = evaluate(first_net, (p_direction, b_direction, q_direction))
        right_kernel = s.Matrix.hstack(*incidence.nullspace())
        left_kernel = s.Matrix.hstack(*incidence.T.nullspace()).T
        assert left_kernel * tangent * right_kernel == s.zeros(7)
        assert s.trace(b_direction) == 1
        checked += 1
    assert checked == 25
    print(f"{checked} exact incidence tangent certificates")


if __name__ == "__main__":
    check()
