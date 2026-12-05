#!/usr/bin/env python3
"""Exact singular-completion certificates for crossing and smooth quotients."""

from itertools import product

import sympy as s

from check_jordan_split_singular import (
    annihilator, arrow_stabilizer, incidence_orientations, syzygy_net, unit_minor,
)
from check_linear_kernel_extensions import (
    CROSS_Q, SMOOTH_Q, K, U, V, W, cross_lift, unit,
)
from check_paired_linear_kernels import contract


def check_rectangular_quotient_blocks():
    t, k = s.symbols('t k')
    assert all(contract(K, rows).rank() == 15
               for rows in (syzygy_net(U, V, W), syzygy_net(U, V, W).T))
    # Four non-axis strata, with each displayed parameter nonzero.
    for coordinates, parameters in (
        ((U, V-t*U, W), (t,)),
        ((U, V, W-t*U), (t,)),
        ((V, U, W-t*V), (t,)),
        ((U, V-t*U, W-k*U), (t, k)),
    ):
        rows = syzygy_net(*coordinates)
        assert unit_minor(contract(CROSS_Q, rows), parameters) == 9
        assert unit_minor(contract(CROSS_Q, rows.T), parameters) == 9

    coordinate_points = ((U, V, W), (V, U, W), (W, U, V))
    for coordinates, expected in zip(coordinate_points, ((8, 9), (9, 8), (9, 9))):
        rows = syzygy_net(*coordinates)
        assert (contract(CROSS_Q, rows).rank(), contract(CROSS_Q, rows.T).rank()) == expected

    # The two dual projective orbits for the smooth conic.
    for coordinates in coordinate_points[:2]:
        rows = syzygy_net(*coordinates)
        assert contract(SMOOTH_Q, rows).rank() == contract(SMOOTH_Q, rows.T).rank() == 10


def cross_first(f, g):
    return K.row_join(cross_lift(f, g)).col_join(s.zeros(2, 3).row_join(CROSS_Q))


def check_exceptional_axes(first, parameters):
    right, _ = incidence_orientations(first, syzygy_net(U, V, W))
    _, left = incidence_orientations(first, syzygy_net(V, U, W))
    assert unit_minor(right, parameters) >= 24
    assert unit_minor(left, parameters) == 23
    # Require projection of I_5 tensor ell to the cokernel to be nonzero.
    null = annihilator(left)
    if parameters:
        for entry in null:
            denominator = s.cancel(entry).as_numer_denom()[1]
            assert len(s.Poly(denominator, *parameters).terms()) == 1
    obstruction = s.Matrix.hstack(*[
        s.Matrix(list(null*s.kronecker_product(s.eye(5), s.eye(6)[:, j])))
        for j in range(6)
    ])
    assert unit_minor(obstruction, parameters) == 6


def main():
    check_rectangular_quotient_blocks()
    discrete = list(product((V**2, V*W), (U**3, U**2*W, U*W**2, U*W*(W-U))))
    discrete += list(product((W**2, W*(W-V)), (-W**3, -W**2*(W-U))))
    for f, g in discrete:
        check_exceptional_axes(cross_first(f, g), ())
    t = s.symbols('t')
    cubic = -W*(W-U)*(W-t*U)
    check_exceptional_axes(cross_first(W**2, cubic), (t,))

    # In the second family the right-axis pivot has factor t+1.
    shifted = s.symbols('s')
    check_exceptional_axes(cross_first(W*(W-V), cubic.subs(t, shifted-1)), (shifted,))
    check_exceptional_axes(cross_first(W*(W-V), cubic.subs(t, -1)), ())

    arrows = s.Matrix.hstack(*(s.Matrix(list(a)) for a in arrow_stabilizer(cross_first(V**2, U**3))))
    fields = (unit(0, 2, (3, 3)), unit(1, 2, (3, 3)), s.diag(s.Rational(2, 3), 1, 0))
    assert arrows.row_join(s.Matrix.hstack(*(s.Matrix(list(a)) for a in fields))).rank() == arrows.rank()
    print('Crossing and smooth quotients: all projective charts and family boundaries verified.')


if __name__ == '__main__':
    main()
