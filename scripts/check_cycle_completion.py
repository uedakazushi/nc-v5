#!/usr/bin/env python3
"""Exact identities for the proof that M_cyc has no rigid Schur completion.

2026-12-05 / v0.9.

The manuscript exhausts every candidate by infinitesimal stabilizers,
primitive kernels, and extension classes.  This script certifies its finite
monomial lists, syzygy actions, six-dimensional extension quotient, and the
four final rational matrix ranks.  It is not a search for unspecified nets.
"""
from itertools import combinations
import sympy as s

from check_global_recognition import incidence
from check_jordanian_completion import (finite_gate_ranks, net_schur_rank,
                                       relation_matrix)
from check_net_geometry import cycle_net
from check_serre_recognition import quotient_coordinates
from check_tensor_obstruction import matrix_rank

X, Y, Z = s.symbols('x y z')
VARIABLES = (X, Y, Z)
K = s.Matrix([[0, -Z, Y], [Z, 0, -X], [-Y, X, 0]])
J = s.Matrix([[0, 1], [0, 0]])


def unit(row, col, shape=(3, 3)):
    result = s.zeros(*shape)
    result[row, col] = 1
    return result


def linear_vector(matrix):
    return s.Matrix([s.expand(entry).coeff(variable)
                     for entry in matrix for variable in VARIABLES])


def linear_matrix(vector, shape=(3, 2)):
    return s.Matrix(*shape, lambda row, col:
                    sum(vector[3*(shape[1]*row+col)+j]*VARIABLES[j]
                        for j in range(3)))


def derivation(matrix, arrow):
    velocity = arrow*s.Matrix(VARIABLES)
    return matrix.applyfunc(lambda f:
                            sum(velocity[j]*s.diff(f, VARIABLES[j])
                                for j in range(3)))


def check_primitive_quadratic_spaces():
    monomials = [X**2, X*Y, X*Z, Y**2, Y*Z, Z**2]
    actual = {k: set() for k in range(1, 6)}
    for k in actual:
        for indices in combinations(range(6), k):
            chosen = [monomials[i] for i in indices]
            if s.gcd_list(chosen) != 1:
                continue
            closed = all(not derivative or s.Poly(derivative, *VARIABLES).monoms()[0]
                         in [s.Poly(m, *VARIABLES).monoms()[0] for m in chosen]
                         for m in chosen
                         for derivative in (X*s.diff(m, Y), X*s.diff(m, Z)))
            if closed:
                actual[k].add(indices)
    assert actual == {1: set(), 2: set(),
                      3: {(0, 1, 3), (0, 2, 5)},
                      4: {(0, 1, 2, 3), (0, 1, 2, 4), (0, 1, 2, 5)},
                      5: {(0, 1, 2, 3, 4), (0, 1, 2, 3, 5), (0, 1, 2, 4, 5)}}
    print('All primitive invariant quadratic monomial spaces: dimensions 3,4,5 '
          'give 2,3,3 spaces.', flush=True)


def check_five_quadratic_syzygies():
    u = s.Matrix([X**2, X*Y, X*Z, Y*Z, Z**2])
    rows = [s.Matrix(1, 5, row) for row in
            [(-Y, X, 0, 0, 0), (-Z, 0, X, 0, 0), (0, -Z, Y, 0, 0),
             (0, -Z, 0, X, 0), (0, 0, -Z, 0, X), (0, 0, 0, -Z, Y)]]
    coefficient = s.Matrix.hstack(*(linear_vector(row) for row in rows))
    assert matrix_rank(coefficient) == 6
    assert all(row*u == s.zeros(1, 1) for row in rows)
    # Multiplication S_1 tensor V_u -> S_3 has rank nine, so these six
    # independent linear syzygies form its entire kernel.
    cubes = sorted({m*v for m in u for v in VARIABLES}, key=str)
    multiplication = s.Matrix([[int(m*v == cube) for m in u for v in VARIABLES]
                               for cube in cubes])
    assert matrix_rank(multiplication) == 9
    assert multiplication*coefficient == s.zeros(9, 6)
    actions = []
    for variable in (Y, Z):
        action_u = s.Matrix(5, 5, lambda i, j:
                            s.Poly(X*s.diff(u[i], variable), *VARIABLES)
                            .coeff_monomial(u[j]))
        columns = []
        for row in rows:
            image = row.applyfunc(lambda f: X*s.diff(f, variable)) + row*action_u
            columns.append(coefficient.gauss_jordan_solve(linear_vector(image))[0])
        actions.append(s.Matrix.hstack(*columns))
    d1, d2 = actions
    expected1, expected2 = s.zeros(6), s.zeros(6)
    expected1[1, 2] = expected1[1, 3] = expected1[4, 5] = 1
    expected2[0, 2], expected2[1, 4] = -1, 1
    expected2[2, 5], expected2[3, 5] = 2, -1
    assert d1 == expected1 and d2 == expected2
    annihilator = s.Matrix.vstack(d1.T, d2.T)
    ell1 = s.Matrix([0, 0, s.Rational(1, 2), 1, 0, 0])
    ell2 = s.eye(6)[:, 5]
    assert matrix_rank(annihilator) == 4
    assert annihilator*s.Matrix.hstack(ell1, ell2) == s.zeros(12, 2)
    # The first four-dimensional support cases have their displayed S_x
    # submodule: the last column is X times the last target basis vector.
    for last in ((0, -Y, 0, X), (0, -Z, 0, X)):
        p = s.Matrix([(-Y, X, 0, 0), (-Z, 0, X, 0), (0, -Z, Y, 0), last])
        assert p[:, 3] == s.Matrix([0, 0, 0, X])
    print('Six quadratic syzygies, both nilpotent actions, and the two dual '
          'annihilator characters verified.', flush=True)
    return s.Matrix.vstack(rows[0], rows[1], rows[3]-2*rows[2], rows[4], rows[5])


def check_jordan_extension_quotient():
    q = X*s.eye(2)+Y*J
    gauge = []
    for row in range(3):
        for col in range(2):
            e = unit(row, col, (3, 2))
            gauge.extend((linear_vector(K*e), linear_vector(e*q)))
    gauge = s.Matrix.hstack(*gauge)
    projection, _ = quotient_coordinates(gauge)
    assert matrix_rank(gauge) == 12 and projection.rows == 6
    representatives = [Y*unit(1, 0, (3, 2)), Y*unit(1, 1, (3, 2)),
                       Y*unit(2, 0, (3, 2)), Z*unit(2, 0, (3, 2)),
                       Y*unit(2, 1, (3, 2)), Z*unit(2, 1, (3, 2))]
    frame = s.Matrix.hstack(*(linear_vector(c) for c in representatives))
    coordinate = (projection*frame).inv()*projection
    assert coordinate*gauge == s.zeros(6, 12)
    assert coordinate*frame == s.eye(6)
    t = s.Matrix.hstack(*(coordinate*linear_vector(c*J) for c in representatives))
    expected_t = s.zeros(6)
    expected_t[1, 0] = expected_t[4, 2] = expected_t[5, 3] = 1
    assert t == expected_t
    actions = []
    for name, arrow in [('u', unit(1, 0)), ('v', unit(2, 0)),
                        ('x', unit(0, 0)), ('y', unit(1, 1)), ('z', unit(2, 2))]:
        yk = s.trace(arrow)*s.eye(3)-arrow.T
        if name == 'u':
            xq, yq = s.zeros(2), J
        elif name == 'v':
            xq = yq = s.zeros(2)
        else:
            b0, b1 = arrow[0, 0], arrow[1, 1]
            xq, yq = s.diag(b1-b0, 0), s.diag(b1, b0)
        assert derivation(K, arrow) == yk*K-K*arrow
        assert derivation(q, arrow) == yq*q-q*xq
        rho = lambda c: derivation(c, arrow)-yk*c+c*xq
        assert coordinate*s.Matrix.hstack(*(linear_vector(rho(linear_matrix(gauge[:, i])))
                                            for i in range(12))) == s.zeros(6, 12)
        actions.append(s.Matrix.hstack(*(coordinate*linear_vector(rho(c))
                                       for c in representatives)))
    eu, ev = s.zeros(6), s.zeros(6)
    eu[1, 0], eu[4, 2] = -2, -1
    ev[1, 2], ev[4, 3] = -1, -2
    weights = [(-2, 2, -1), (-1, 1, -1), (-2, 1, 0),
               (-2, 0, 1), (-1, 0, 0), (-1, -1, 1)]
    assert actions[:2] == [eu, ev]
    assert actions[2:] == [s.diag(*(w[j] for w in weights)) for j in range(3)]
    invariant = []
    for pair in combinations(range(6), 2):
        frame2 = s.eye(6)[:, pair]
        if matrix_rank(t*frame2) != 1:
            continue
        if all(matrix_rank(frame2.row_join(a*frame2)) == 2 for a in [t, *actions]):
            invariant.append(pair)
    assert invariant == [(0, 1)]
    print('Jordan quotient: all six extension classes, gauge quotient, five '
          'derivations, J action, and unique invariant cyclic 2-plane verified.', flush=True)


def check_final_candidates(nq):
    cs = s.Matrix([[0, 0], [Y, 0], [0, Z]])
    ct = s.Matrix([[0, 0], [Y, Z], [0, 0]])
    cj = s.Matrix([[0, 0], [Y, 0], [0, 0]])
    block = lambda c, q: K.row_join(c).col_join(s.zeros(2, 3).row_join(q))
    candidates = [block(cs, X*s.eye(2)), block(ct, X*s.eye(2)),
                  block(cj, X*s.eye(2)+Y*J), nq]
    first = cycle_net()
    permutation = s.zeros(5)
    for i in range(5):
        permutation[(1-i) % 5, i] = 1
    assert [permutation*m*permutation.T for m in first] == [-first[0], -first[2], -first[1]]
    result = []
    for name, polynomial, expected in zip(('s', 't', 'j', 'q'), candidates, (18, 19, 20, 22)):
        net = [polynomial.diff(v) for v in VARIABLES]
        phi = incidence(first, net)
        assert net_schur_rank(net) == 49
        assert matrix_rank(phi) == expected
        assert incidence(first, [n.T for n in net]) == -phi.T
        psi = None
        if expected == 18:
            r = relation_matrix(first)
            relation = s.Matrix.hstack(*s.Matrix.hstack(*net).nullspace())
            assert finite_gate_ranks(r, relation) == (49, 20)
            psi = 20
        result.append((name, expected, psi))
    print('Final candidates (name, Phi rank, Psi rank when Phi has rank 18):', result)
    print('None passes rank Phi=18 and rank Psi=26.  The manuscript proves that '
          'these candidates exhaust all possible rigid Schur completions.')


def main():
    check_primitive_quadratic_spaces()
    nq = check_five_quadratic_syzygies()
    check_jordan_extension_quotient()
    check_final_candidates(nq)


if __name__ == '__main__':
    main()
