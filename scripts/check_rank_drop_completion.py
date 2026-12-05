#!/usr/bin/env python3
"""Exact certificates excluding the singular-second-net branch for M_drop.

The manuscript proves exhaustion using infinitesimal stabilizers, primitive
kernels and extension classes.  This script verifies the finite tables:
all invariant quadratic monomial spaces, quotient-extension actions,
28 small-kernel ranks, the quadratic span-five projective family and its
two nonzero 20-minors, and rigidity rank 15 at the sole rank-18 exception.

All calculations use QQ or QQ(i), including polynomial identities in the
family parameter.  No numerical approximation or search for unspecified
nets is used.  The nonzero-determinant branch is logically separate.
"""
from itertools import combinations

import sympy as s

from check_global_recognition import incidence
from check_jordanian_completion import (finite_gate_ranks, net_schur_rank,
                                       relation_matrix)
from check_net_geometry import rank_drop_net
from check_relation_net import Z
from check_serre_recognition import quotient_coordinates
from check_tensor_obstruction import matrix_rank

U, V, W, T = s.symbols('u v w t')
VARIABLES = (U, V, W)
MONOMIALS = (U**2, U*V, V**2, U*W, V*W, W**2)
K = s.Matrix([[0, -W, V], [W, 0, -U], [-V, U, 0]])
J = s.Matrix([[0, 1], [0, 0]])


def unit(row, col, shape=(3, 3)):
    result = s.zeros(*shape)
    result[row, col] = 1
    return result


DERIVATIONS = [unit(2, 0), unit(2, 1),
               unit(0, 0), unit(1, 1), unit(2, 2)]


def linear_vector(matrix):
    return s.Matrix([s.expand(entry).coeff(variable)
                     for entry in matrix for variable in VARIABLES])


def linear_matrix(vector, shape):
    return s.Matrix(*shape, lambda row, col:
                    sum(vector[3*(shape[1]*row+col)+j]*VARIABLES[j]
                        for j in range(3)))


def derivation(matrix, arrow):
    velocity = arrow*s.Matrix(VARIABLES)
    return matrix.applyfunc(lambda f:
                            sum(velocity[j]*s.diff(f, VARIABLES[j])
                                for j in range(3)))


def second_coefficients(polynomial):
    """Return coefficients in the original arrow basis of M_drop.

    For N=u*Nu+v*Nv+w*Nw these are Nu+Nv, i*(Nu-Nv), Nw.
    Using the same old arrow basis in both nets avoids a transpose error
    in the change of variables u=z0+i*z1, v=z0-i*z1, w=z2.
    """
    transformed = polynomial.subs({U: Z[0]+s.I*Z[1],
                                   V: Z[0]-s.I*Z[1], W: Z[2]})
    return [transformed.diff(z) for z in Z]


def syzygy_actions(kernel, rows):
    """Compute Du=A_D*u and rho_D(r)=Dr+r*A_D in a stated row basis."""
    frame = s.Matrix.hstack(*(linear_vector(row) for row in rows))
    assert matrix_rank(frame) == len(rows)
    assert all(row*kernel == s.zeros(1, 1) for row in rows)
    result = []
    for arrow in DERIVATIONS:
        dk = derivation(kernel, arrow)
        a = s.Matrix(len(kernel), len(kernel), lambda i, j:
                     s.Poly(dk[i], *VARIABLES).coeff_monomial(kernel[j]))
        assert dk == a*kernel
        action = s.Matrix.hstack(*[
            frame.gauss_jordan_solve(linear_vector(derivation(row, arrow)+row*a))[0]
            for row in rows])
        result.append((a, action))
    return result


def extension_actions(p, q, representatives, lifts):
    """Form the exact gauge quotient and its five induced Lie actions."""
    gauge_columns = []
    for row in range(p.cols):
        for col in range(q.cols):
            e = unit(row, col, (p.cols, q.cols))
            gauge_columns.extend((linear_vector(p*e), linear_vector(e*q)))
    gauge = s.Matrix.hstack(*gauge_columns)
    projection, _ = quotient_coordinates(gauge)
    frame = s.Matrix.hstack(*(linear_vector(c) for c in representatives))
    coordinate = (projection*frame).inv()*projection
    dimension = coordinate.rows
    assert coordinate*gauge == s.zeros(dimension, gauge.cols)
    assert coordinate*frame == s.eye(dimension)
    actions = []
    for arrow, (xp, yp, xq, yq) in zip(DERIVATIONS, lifts):
        assert derivation(p, arrow) == yp*p-p*xp
        assert derivation(q, arrow) == yq*q-q*xq
        rho = lambda c: derivation(c, arrow)-yp*c+c*xq
        gauge_images = [linear_vector(rho(linear_matrix(gauge[:, i], (p.rows, q.cols))))
                        for i in range(gauge.cols)]
        assert coordinate*s.Matrix.hstack(*gauge_images) == s.zeros(dimension, gauge.cols)
        actions.append(s.Matrix.hstack(*(coordinate*linear_vector(rho(c))
                                       for c in representatives)))
    return coordinate, gauge, actions


def check_monomial_spaces():
    result = {k: set() for k in range(1, 6)}
    for k in result:
        for indices in combinations(range(6), k):
            chosen = [MONOMIALS[i] for i in indices]
            if s.gcd_list(chosen) != 1:
                continue
            exponents = {s.Poly(m, *VARIABLES).monoms()[0] for m in chosen}
            if all(not d or s.Poly(d, *VARIABLES).monoms()[0] in exponents
                   for m in chosen for d in (U*s.diff(m, W), V*s.diff(m, W))):
                result[k].add(indices)
    assert result == {1: set(), 2: {(0, 2)}, 3: {(0, 1, 2)},
                      4: {(0, 1, 2, 3), (0, 1, 2, 4)},
                      5: {(0, 1, 2, 3, 4)}}
    for k, subsets in result.items():
        for indices in subsets:
            shadow = {MONOMIALS[i]*z for i in indices for z in VARIABLES}
            assert 3*k-len(shadow) == {2: 0, 3: 2, 4: 4, 5: 6}[k]
    print('All invariant primitive quadratic monomial spaces and their linear '
          'syzygy dimensions verified.', flush=True)


def check_linear_kernel_extensions():
    # Scalar and split quotients use the binary quadratic representation.
    binary = [V**2, V*W, W**2]
    binary_action = s.Matrix(3, 3, lambda i, j:
        s.Poly(V*s.diff(binary[j], W), *VARIABLES).coeff_monomial(binary[i]))
    assert binary_action == s.Matrix([[0, 1, 0], [0, 0, 2], [0, 0, 0]])
    invariant_planes = [pair for pair in combinations(range(3), 2)
        if matrix_rank(s.eye(3)[:, pair].row_join(binary_action*s.eye(3)[:, pair])) == 2]
    assert invariant_planes == [(0, 1)]
    assert binary_action.nullspace() == [s.eye(3)[:, 0]]

    # Q=u I+v J: six distinct weight classes and one cyclic J-plane.
    q = U*s.eye(2)+V*J
    reps = [V*unit(1, 0, (3, 2)), V*unit(1, 1, (3, 2)),
            V*unit(2, 0, (3, 2)), W*unit(2, 0, (3, 2)),
            V*unit(2, 1, (3, 2)), W*unit(2, 1, (3, 2))]
    lifts = []
    for index, arrow in enumerate(DERIVATIONS):
        xq = s.zeros(2) if index < 2 else s.diag(arrow[1, 1]-arrow[0, 0], 0)
        yq = s.zeros(2) if index < 2 else s.diag(arrow[1, 1], arrow[0, 0])
        lifts.append((arrow, s.trace(arrow)*s.eye(3)-arrow.T, xq, yq))
    coordinate, gauge, actions = extension_actions(K, q, reps, lifts)
    assert gauge.shape == (18, 12) and matrix_rank(gauge) == 12
    t = s.Matrix.hstack(*(coordinate*linear_vector(c*J) for c in reps))
    expected_t = s.zeros(6)
    expected_t[1, 0] = expected_t[4, 2] = expected_t[5, 3] = 1
    assert t == expected_t
    a, b = s.zeros(6), s.zeros(6)
    a[1, 2], a[4, 3] = -1, -2
    b[0, 2], b[2, 3], b[1, 4], b[4, 5] = 1, 2, 1, 2
    weights = [(-2, 2, -1), (-1, 1, -1), (-2, 1, 0),
               (-2, 0, 1), (-1, 0, 0), (-1, -1, 1)]
    assert actions == [a, b, *(s.diag(*(w[j] for w in weights)) for j in range(3))]
    # This identity is the missing step if one only checks D(e) in <e,Te>.
    for action, scalar in zip(actions, (0, 0, 1, -1, 0)):
        assert action*t-t*action == scalar*t
    admissible = []
    for pair in combinations(range(6), 2):
        frame = s.eye(6)[:, pair]
        if matrix_rank(t*frame) == 1 and all(matrix_rank(frame.row_join(d*frame)) == 2
                                             for d in [t, *actions]):
            admissible.append(pair)
    assert admissible == [(0, 1)]

    # The nonsplit crossing quotient is a brick, so invariant classes are lines.
    q = s.Matrix([[U, W], [0, V]])
    reps = [U*unit(0, 1, (3, 2)), V*unit(1, 0, (3, 2)),
            V*unit(2, 0, (3, 2)), W*unit(2, 0, (3, 2)),
            U*unit(2, 1, (3, 2)), W*unit(2, 1, (3, 2))]
    lifts = []
    for index, arrow in enumerate(DERIVATIONS):
        if index == 0:
            xq, yq = -J, s.zeros(2)
        elif index == 1:
            xq, yq = s.zeros(2), J
        else:
            bu, bv, bw = [arrow[j, j] for j in range(3)]
            xq, yq = s.diag(0, bu-bw), s.diag(bu, bu+bv-bw)
        lifts.append((arrow, s.trace(arrow)*s.eye(3)-arrow.T, xq, yq))
    _, gauge, actions = extension_actions(K, q, reps, lifts)
    assert matrix_rank(gauge) == 12
    a, b = s.zeros(6), s.zeros(6)
    a[0, 4], a[4, 5], a[5, 3] = 1, 2, -3
    b[1, 2], b[2, 3] = 1, 2
    weights = [(2, -1, -2), (-1, 1, -1), (-1, 0, 0),
               (-1, -1, 1), (1, -1, -1), (0, -1, 0)]
    assert actions == [a, b, *(s.diag(*(w[j] for w in weights)) for j in range(3))]
    assert s.Matrix.vstack(a, b).nullspace() == [s.eye(6)[:, 0], s.eye(6)[:, 1]]
    print('Linear-kernel quotient extension spaces, all five Lie actions, '
          'and invariant classes verified.', flush=True)


def check_span_four():
    p = s.Matrix([[-V, U, 0, 0], [-W, 0, U, 0],
                  [0, -W, V, 0], [0, -V, 0, U]])
    kernel = s.Matrix([U**2, U*V, U*W, V**2])
    assert p*kernel == s.zeros(4, 1)
    assert p[:, 3] == s.Matrix([0, 0, 0, U])
    arrows = [p.diff(z) for z in VARIABLES]
    theta = s.Matrix.hstack(*(s.Matrix.vstack(*(s.Matrix(list(e*a if side == 0 else -a*e))
                                               for a in arrows))
                             for side in (0, 1)
                             for e in (unit(i, j, (4, 4)) for i in range(4) for j in range(4))))
    assert matrix_rank(theta) == 31
    reps = [W*s.eye(4)[:, 0], U*s.eye(4)[:, 2], W*s.eye(4)[:, 2], W*s.eye(4)[:, 3]]
    syzygies = syzygy_actions(kernel, [p[i, :] for i in range(4)])
    lifts = [(xp, row_action.T, s.zeros(1), s.Matrix([[arrow[1, 1]]]))
             for arrow, (xp, row_action) in zip(DERIVATIONS, syzygies)]
    _, gauge, actions = extension_actions(p, s.Matrix([[V]]), reps, lifts)
    assert gauge.shape == (12, 8) and matrix_rank(gauge) == 8
    a = s.zeros(4)
    a[2, 0], a[1, 2] = 2, 1
    weights = [(-2, -1, 1), (0, -1, -1), (-1, -1, 0), (-1, -2, 1)]
    assert actions == [a, s.zeros(4), *(s.diag(*(w[j] for w in weights)) for j in range(3))]
    assert a.nullspace() == [s.eye(4)[:, 1], s.eye(4)[:, 3]]
    print('Quadratic span-four brick and its full extension quotient verified.', flush=True)
    return p


def check_small_kernel_ranks(first, p):
    block = lambda c, q: K.row_join(c).col_join(s.zeros(2, 3).row_join(q))
    cases = [('scalar', block(s.Matrix([[0, 0], [V, W], [0, 0]]), U*s.eye(2)), 19),
             ('jordan', block(s.Matrix([[0, 0], [V, 0], [0, 0]]), U*s.eye(2)+V*J), 19),
             ('split', block(s.Matrix([[0, U], [V, 0], [0, 0]]), s.diag(U, V)), 19),
             ('cross0', block(s.Matrix([[0, U], [0, 0], [0, 0]]), s.Matrix([[U, W], [0, V]])), 20),
             ('cross1', block(s.Matrix([[0, 0], [V, 0], [0, 0]]), s.Matrix([[U, W], [0, V]])), 20),
             ('span4', p.row_join(s.Matrix([0, 0, U, 0])).col_join(s.Matrix([[0, 0, 0, 0, V]])), 19),
             ('span4-left1', p.row_join(s.Matrix([0, 0, 0, W])).col_join(s.Matrix([[0, 0, 0, 0, V]])), 20)]
    count = 0
    for name, polynomial, expected in cases:
        ranks = []
        for swap in (False, True):
            candidate = polynomial.xreplace({U: V, V: U}) if swap else polynomial
            for transposed in (False, True):
                n = candidate.T if transposed else candidate
                arrows = second_coefficients(n)
                assert net_schur_rank(arrows) == 49
                rank = matrix_rank(incidence(first, arrows))
                assert rank == expected
                ranks.append(rank)
                count += 1
        print(name, 'Phi ranks (original, transpose, exchanged, exchanged-transpose):', ranks)
    assert count == 28
    print('All 28 small-kernel representatives fail rank Phi=18.', flush=True)


def check_span_five_actions():
    kernel = s.Matrix(MONOMIALS[:5])
    rows = [s.Matrix(1, 5, row) for row in
            [(-V, U, 0, 0, 0), (0, -V, U, 0, 0), (-W, 0, 0, U, 0),
             (0, -W, 0, V, 0), (0, -W, 0, 0, U), (0, 0, -W, 0, V)]]
    frame = s.Matrix.hstack(*(linear_vector(row) for row in rows))
    cubes = sorted({m*x for m in kernel for x in VARIABLES}, key=str)
    multiplication = s.Matrix([[int(m*x == cube) for m in kernel
                                for x in VARIABLES] for cube in cubes])
    assert multiplication.shape == (9, 15)
    assert matrix_rank(multiplication) == 9
    assert multiplication*frame == s.zeros(9, 6)
    actions = [action for _, action in syzygy_actions(kernel, rows)]
    a, b = s.zeros(6), s.zeros(6)
    a[0, 3] = a[1, 5] = -1
    b[0, 2] = b[1, 4] = 1
    assert actions[:2] == [a, b]
    annihilator = s.Matrix.vstack(a.T, b.T)
    assert matrix_rank(annihilator) == 2
    assert annihilator*s.eye(6)[:, 2:] == s.zeros(12, 4)
    weights = [(2, 1, 0), (1, 2, 0), (2, 0, 1),
               (1, 1, 1), (1, 1, 1), (0, 2, 1)]
    assert actions[2:] == [s.diag(*(weight[j] for weight in weights)) for j in range(3)]
    # Dual weight spaces give two isolated hyperplanes and one P^1 family.
    assert weights[2] != weights[3] != weights[5]
    assert weights[2] != weights[5] and weights[3] == weights[4]
    print('Span-five syzygy actions and the two isolated points plus P1 family verified.',
          flush=True)
    return rows


def rank_minor(phi, sample):
    at = phi.subs(T, sample)
    columns = tuple(at.rref()[1])
    rows = tuple(at[:, columns].T.rref()[1])
    return rows, columns, s.factor(phi.extract(rows, columns).det())


def check_span_five_ranks(first, rows):
    first_relation = relation_matrix(first)
    family = s.Matrix.vstack(rows[0], rows[1], rows[2], T*rows[3]-rows[4], rows[5])
    special = {
        'omit r2': s.Matrix.vstack(*(row for j, row in enumerate(rows) if j != 2)),
        'omit r5': s.Matrix.vstack(*(row for j, row in enumerate(rows) if j != 5)),
        'infinity': s.Matrix.vstack(rows[0], rows[1], rows[2], rows[3], rows[5]),
        't=1': family.subs(T, 1),
    }
    for transposed in (False, True):
        net = second_coefficients(family.T if transposed else family)
        phi = incidence(first, net)
        minor_rows, columns, minor = rank_minor(phi, 0)
        assert len(minor_rows) == 20
        assert minor == (-16*(T-1)**3 if transposed else 16*(T-1)**4)
        label = 'transpose' if transposed else 'original'
        print('P1', label, '20-minor rows', minor_rows, 'columns', columns,
              'polynomial', minor, flush=True)
        for name, polynomial in special.items():
            net = second_coefficients(polynomial.T if transposed else polynomial)
            rank = matrix_rank(incidence(first, net))
            schur = net_schur_rank(net)
            assert rank == {'omit r2': 19, 'omit r5': 19,
                            'infinity': 20, 't=1': 18}[name]
            assert schur == 49
            psi = None
            if rank == 18:
                relation = s.Matrix.hstack(*s.Matrix.hstack(*net).nullspace())
                assert finite_gate_ranks(first_relation, relation) == (49, 15)
                psi = 15
            print('P1', label, name, 'Phi', rank, 'Theta', schur, 'Psi', psi, flush=True)


def main():
    first = [rank_drop_net().diff(z) for z in Z]
    check_monomial_spaces()
    check_linear_kernel_extensions()
    p = check_span_four()
    check_small_kernel_ranks(first, p)
    rows = check_span_five_actions()
    check_span_five_ranks(first, rows)
    print('All exact certificates for the singular-second-net branch passed. '
          'The manuscript proves candidate exhaustion; none satisfies '
          'rank Phi=18, rank Theta=49, and rank Psi=26 simultaneously.')


if __name__ == '__main__':
    main()
