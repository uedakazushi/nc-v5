#!/usr/bin/env python3
"""Exact second-direction tangent certificate for the nilpotent (4,1) pencil."""
from itertools import permutations

import sympy as s

from check_linear_kernel_incidence import K, U, V, W, evaluate


def check():
    cross_quotient = s.Matrix([[U, W], [0, V]])
    extension = s.Matrix([[0, -W], [W, 0], [0, W]])
    first_net = K.row_join(extension).col_join(
        s.zeros(2, 3).row_join(cross_quotient)
    )

    identity = s.eye(5)
    zero = s.zeros(5)
    coefficient = zero.copy()
    for index in range(3):
        coefficient[index, index + 1] = 1
    direction = zero.copy()
    direction[0, 0] = 1

    checked = 0
    for t in range(1, 6):
        tangent = evaluate(first_net, (zero, direction, zero))
        for p, omega in permutations((s.Rational(1, t), s.Rational(1, t + 1))):
            p_coefficient = s.diag(p, p, 0, 0, omega)
            p_coefficient[2, 4] = -1
            p_coefficient[4, 3] = omega
            incidence = evaluate(
                first_net, (p_coefficient, coefficient, identity - t * p_coefficient)
            )
            assert incidence.rank() == 18
            right_kernel = s.Matrix.hstack(*incidence.nullspace())
            left_kernel = s.Matrix.hstack(*incidence.T.nullspace()).T
            assert left_kernel * tangent * right_kernel == s.zeros(7)
            assert s.trace(direction) == 1
            checked += 1
    assert checked == 10
    print(f"{checked} exact incidence tangent certificates")


if __name__ == "__main__":
    check()
