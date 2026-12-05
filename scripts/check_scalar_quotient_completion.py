#!/usr/bin/env python3
"""Exact certificates for the common-factor scalar-quotient first net.

The manuscript proves that both scalar-quotient Kronecker-brick orbits
have no rigid Schur completion.  The M_drop orbit has separate entries;
this script treats M_t=[K C;0 wI], with C=[[u,v],[0,0],[0,0]].

It verifies the Borel stabilizer, its determinant invariants, the extra
kernel-space restrictions, and the complete remaining finite rank table.
All calculations use the actual u,v,w coordinates and exact QQ arithmetic.
"""
from itertools import combinations

import sympy as s

from check_global_recognition import incidence
from check_jordanian_completion import (finite_gate_ranks, net_schur_rank,
                                       relation_matrix)
from check_rank_drop_completion import (U, V, W, VARIABLES, K, J, unit,
                                       linear_vector, derivation, syzygy_actions)
from check_relation_net import net_gauge
from check_tensor_obstruction import matrix_rank


def tangent_net():
    """Return M_t in the scalar-quotient proposition, without arrow changes."""
    polynomial = K.row_join(s.Matrix([[U, V], [0, 0], [0, 0]]))
    polynomial = polynomial.col_join(s.zeros(2, 3).row_join(W*s.eye(2)))
    return tuple(polynomial.diff(z) for z in VARIABLES)


def check_stabilizer(first):
    e = lambda row, col: unit(row, col, (5, 5))
    triples = [
        (unit(0, 0), s.diag(0, -1, -1, 1, 0), s.diag(1, 0, 0, -1, 0)),
        (unit(1, 1), s.diag(-1, 0, -1, -1, 0), s.diag(0, 1, 0, 1, 0)),
        (unit(2, 2), s.diag(0, 0, 1, -1, -1), s.diag(-1, -1, 0, 0, 0)),
        (unit(0, 1), e(0, 1)+e(3, 4), e(1, 0)-e(3, 4)),
        (unit(2, 0), -2*e(0, 3)-e(1, 4)+e(2, 0), e(0, 2)+e(0, 4)-e(1, 3)),
        (unit(2, 1), -e(0, 4)+e(2, 1), e(1, 2)),
    ]
    for beta, left, right in triples:
        assert all(left*first[j]+first[j]*right
                   +sum((beta[j, k]*first[k] for k in range(3)), s.zeros(5))
                   == s.zeros(5) for j in range(3))
    gauge = net_gauge(first)
    stabilizer = s.Matrix.hstack(*gauge.nullspace())
    assert matrix_rank(gauge) == 52 and stabilizer.cols == 7
    assert matrix_rank(stabilizer[50:, :]) == 6
    assert net_schur_rank(first) == 49
    print('M_t: all six stabilizer identities, seven-dimensional stabilizer, '
          'six-dimensional Borel arrow image, and brick property verified.', flush=True)


def check_determinant_and_kernel_constraints():
    extra = unit(0, 1)  # v*d/du in polynomial coordinates.
    nilpotent_derivations = (unit(2, 0), unit(2, 1), extra)
    monomials = [U**a*V**b*W**(5-a-b)
                 for a in range(6) for b in range(6-a)]
    actions = []
    for arrow in nilpotent_derivations:
        images = [derivation(s.Matrix([[m]]), arrow)[0] for m in monomials]
        action = s.Matrix(21, 21, lambda i, j:
                          s.Poly(images[j], *VARIABLES).coeff_monomial(monomials[i]))
        assert action**6 == s.zeros(21)
        actions.append(action)
    joint = s.Matrix.vstack(*actions)
    pure_v = s.Matrix([int(m == V**5) for m in monomials])
    assert matrix_rank(joint) == 20 and joint*pure_v == s.zeros(63, 1)
    # Thus a nonzero determinant would be c*v^5.  The manuscript excludes
    # this case using the lifted diagonal grading and a rank-one endomorphism.
    quadrics = [U**2, U*V, V**2, U*W, V*W, W**2]
    spaces = {k: set() for k in range(1, 6)}
    for k in spaces:
        for indices in combinations(range(6), k):
            chosen = [quadrics[i] for i in indices]
            if s.gcd_list(chosen) != 1:
                continue
            exponents = {s.Poly(m, *VARIABLES).monoms()[0] for m in chosen}
            if all(not value or s.Poly(value, *VARIABLES).monoms()[0] in exponents
                   for m in chosen
                   for value in (U*s.diff(m, W), V*s.diff(m, W), V*s.diff(m, U))):
                spaces[k].add(indices)
    assert spaces == {1: set(), 2: set(), 3: {(0, 1, 2)},
                      4: {(0, 1, 2, 4)}, 5: {(0, 1, 2, 3, 4)}}
    p = s.Matrix([[-V, U, 0, 0], [-W, 0, U, 0],
                  [0, -W, V, 0], [0, -V, 0, U]]).xreplace({U: V, V: U})
    assert p[:, 3] == s.Matrix([0, 0, 0, V])
    print('The three nilpotent determinant invariants are exactly C*v^5; '
          'all remaining primitive quadratic monomial spaces verified.', flush=True)
    return extra


def check_extra_syzygy_action(extra):
    kernel = s.Matrix([U**2, U*V, V**2, U*W, V*W])
    rows = [s.Matrix(1, 5, row) for row in
            [(-V, U, 0, 0, 0), (0, -V, U, 0, 0), (-W, 0, 0, U, 0),
             (0, -W, 0, V, 0), (0, -W, 0, 0, U), (0, 0, -W, 0, V)]]
    old_actions = [action for _, action in syzygy_actions(kernel, rows)]
    frame = s.Matrix.hstack(*(linear_vector(row) for row in rows))
    dk = derivation(kernel, extra)
    a = s.Matrix(5, 5, lambda i, j:
                 s.Poly(dk[i], *VARIABLES).coeff_monomial(kernel[j]))
    assert dk == a*kernel
    action = s.Matrix.hstack(*[
        frame.gauss_jordan_solve(linear_vector(derivation(row, extra)+row*a))[0]
        for row in rows])
    expected = s.zeros(6)
    expected[1, 0] = expected[3, 2] = expected[4, 2] = 1
    expected[5, 3] = expected[5, 4] = 1
    assert action == expected
    dual_annihilator = s.Matrix.vstack(old_actions[0].T, old_actions[1].T, action.T)
    ell0, ell1 = s.eye(6)[:, 2], s.eye(6)[:, 3]-s.eye(6)[:, 4]
    assert matrix_rank(dual_annihilator) == 4
    assert dual_annihilator*s.Matrix.hstack(ell0, ell1) == s.zeros(18, 2)
    assert old_actions[2].T*ell0 == 2*ell0
    assert old_actions[2].T*ell1 == ell1
    omitted = s.Matrix.vstack(*(row for j, row in enumerate(rows) if j != 2))
    assert omitted.T*s.Matrix([0, W, 0, -V, U]) == s.zeros(5, 1)
    quadratic = s.Matrix.vstack(rows[0], rows[1], rows[2], rows[3]+rows[4], rows[5])
    print('Extra v*d/du syzygy action and its two invariant hyperplanes verified.', flush=True)
    return omitted, quadratic


def check_final_ranks(first, omitted, quadratic):
    block = lambda c, q: K.row_join(c).col_join(s.zeros(2, 3).row_join(q))
    a = block(s.Matrix([[U, W], [0, 0], [0, 0]]), V*s.eye(2))
    b = block(s.Matrix([[U, 0], [0, 0], [0, 0]]), V*s.eye(2)+U*J)
    cases = [('scalar', a, ((17, None), (18, 14))),
             ('Jordan', b, ((18, 11), (18, 14))),
             ('quadratic', quadratic, ((20, None), (20, None))),
             ('omitted r2, already left-linear', omitted, ((18, 14), (17, None)))]
    first_relation = relation_matrix(first)
    for name, polynomial, expected in cases:
        results = []
        for transposed in (False, True):
            n = polynomial.T if transposed else polynomial
            net = [n.diff(z) for z in VARIABLES]
            phi_rank = matrix_rank(incidence(first, net))
            psi_rank = None
            if phi_rank == 18:
                relation = s.Matrix.hstack(*s.Matrix.hstack(*net).nullspace())
                theta_rank, psi_rank = finite_gate_ranks(first_relation, relation)
                assert theta_rank == 49
            results.append((phi_rank, psi_rank))
        assert tuple(results) == expected
        print(name, '(Phi,Psi) for N and N^t:', results, flush=True)
    print('Every remaining representative fails Phi=18 or Psi=26. '
          'Together with the determinant argument and the previously proved '
          'candidate classification, this excludes all rigid Schur completions '
          'of M_t. The other scalar-quotient orbit is excluded by the M_drop entries.')


def main():
    first = tangent_net()
    check_stabilizer(first)
    extra = check_determinant_and_kernel_constraints()
    omitted, quadratic = check_extra_syzygy_action(extra)
    check_final_ranks(first, omitted, quadratic)


if __name__ == '__main__':
    main()
