#!/usr/bin/env python3
"""Exact singular-partner certificates for double-line and split quotients."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_cross_quotient_completion import QUADRICS, rectangular_incidence, syzygies
from check_linear_kernel_extensions import (
    JORDAN_Q, SPLIT_Q, K, U, V, W, VARIABLES, jordan_lift, split_lift, split_representatives, unit,
)
from check_paired_linear_kernels import contract
from check_rank_drop_completion import derivation
from check_relation_net import Z, classical_net, net_gauge, polynomial_net


def coefficients(matrix):
    return [matrix.diff(z) for z in VARIABLES]


def arrow_stabilizer(first):
    gauge_kernel = net_gauge(coefficients(first)).nullspace()
    return [s.Matrix(3, 3, list(vector[50:, 0]))
            for vector in gauge_kernel if any(vector[50:, 0])]


def invariant_spaces(arrows):
    diagonal = [arrow for arrow in arrows if arrow.is_diagonal()]
    nilpotent = [arrow for arrow in arrows if not arrow.is_diagonal()]
    weights = defaultdict(list)
    for index, monomial in enumerate(QUADRICS):
        weight = tuple(derivation(s.Matrix([monomial]), arrow)[0].coeff(monomial)
                       for arrow in diagonal)
        weights[weight].append(index)
    actions = []
    for arrow in nilpotent:
        action = s.Matrix(6, 6, lambda i, j:
                          s.Poly(derivation(s.Matrix([QUADRICS[j]]), arrow)[0], *VARIABLES)
                          .coeff_monomial(QUADRICS[i]))
        assert action**6 == s.zeros(6)
        actions.append(action)
    groups = set()
    for indices in weights.values():
        inclusion = s.eye(6)[:, indices]
        constraints = (s.Matrix.vstack(*(action.T * inclusion for action in actions))
                       if actions else s.zeros(0, len(indices)))
        pivots = constraints.rref()[1]
        assert all(sum(bool(value) for value in row) <= 1 for row in constraints.rref()[0].tolist())
        free = tuple(index for i, index in enumerate(indices) if i not in pivots)
        if free:
            groups.add(free)
    return groups


def syzygy_net(u, v, w):
    return s.Matrix([[-v, u, 0, 0, 0], [-w, 0, v, 0, 0], [-w, 0, 0, u, 0],
                     [0, -w, 0, v, 0], [0, 0, -w, 0, u], [0, 0, 0, -w, v]])


def incidence_orientations(first, rows):
    first_coefficients = coefficients(first)
    yield rectangular_incidence(first_coefficients, coefficients(rows))
    yield rectangular_incidence(first_coefficients, coefficients(rows.T)).T


def annihilator(incidence):
    return s.Matrix.hstack(*incidence.T.nullspace()).T


def projective_rank_locus(matrix, variables, bound, expected_axis):
    polynomials = list(matrix)
    if bound == 1:
        polynomials = [matrix[i, a]*matrix[j, b] - matrix[i, b]*matrix[j, a]
                       for i, j in combinations(range(matrix.rows), 2)
                       for a, b in combinations(range(matrix.cols), 2)]
    # Disjoint charts with first nonzero coordinate normalized to one.
    for i, coordinate in enumerate(variables):
        later = variables[i+1:]
        substitution = {v: 0 for v in variables[:i]}
        substitution[coordinate] = 1
        equations = [s.expand(f.subs(substitution)) for f in polynomials]
        if later:
            basis = list(s.groebner(equations, *later))
            assert basis == (list(later) if i == expected_axis else [1])
        else:
            assert any(equations) == (i != expected_axis)


def check_axis(first, omitted, expected_axis):
    kernel = s.Matrix([term for i, term in enumerate(QUADRICS) if i != omitted])
    rows = s.Matrix.vstack(*syzygies(kernel))
    assert rows.rows == 6
    ell = s.symbols('h:6')
    projection = s.kronecker_product(s.eye(5), s.Matrix(ell))
    for matrix in incidence_orientations(first, rows):
        rank = matrix.rank()
        if rank >= 24:
            continue
        assert rank in (22, 23)
        projective_rank_locus(annihilator(matrix) * projection, ell, 23-rank, expected_axis)
    if expected_axis is not None:
        net = rows.copy()
        net.row_del(expected_axis)
        # Nonzero linear left kernel on every exceptional row hyperplane.
        unknowns = s.symbols('x:15')
        linear_matrix = s.Matrix(1, 5, [
            sum(unknowns[3*i+j]*z for j, z in enumerate(VARIABLES)) for i in range(5)
        ])
        coefficients_matrix = s.linear_eq_to_matrix(
            [s.Poly(f, *VARIABLES).coeff_monomial(term)
             for f in linear_matrix*net for term in QUADRICS], unknowns
        )[0]
        assert coefficients_matrix.rank() < len(unknowns)


def unit_minor(matrix, parameters):
    columns = DomainMatrix.from_Matrix(matrix).rref()[1]
    rows = DomainMatrix.from_Matrix(matrix[:, columns].T).rref()[1]
    numerator, denominator = s.cancel(matrix[rows, columns].det()).as_numer_denom()
    for polynomial in (numerator, denominator):
        assert polynomial != 0
        if parameters:
            assert len(s.Poly(polynomial, *parameters).terms()) == 1
    return len(columns)


def check_parameter_chart(first, coordinates, parameters):
    # Parameters are nonzero throughout each chart. Every certified minor is a unit there.
    for matrix in incidence_orientations(first, syzygy_net(*coordinates)):
        rank = unit_minor(matrix, parameters)
        if rank >= 24:
            continue
        assert rank == 23
        left = annihilator(matrix)
        for entry in left:
            denominator = s.cancel(entry).as_numer_denom()[1]
            assert len(s.Poly(denominator, *parameters).terms()) == 1
        assert unit_minor(s.Matrix.hstack(*[
            s.Matrix(list(left*s.kronecker_product(s.eye(5), s.eye(6)[:, j])))
            for j in range(6)
        ]), parameters) == 6


def main():
    classical = polynomial_net(classical_net()).subs(dict(zip(Z, VARIABLES)), simultaneous=True)
    assert contract(K, classical).rank() == 15
    rank_two_kernel = s.Matrix([term for i, term in enumerate(QUADRICS) if i != 1])
    rank_two_rows = s.Matrix.vstack(*syzygies(rank_two_kernel))
    assert rank_two_rows.shape == (5, 5)
    assert (s.Matrix([[0, W, 0, -V, U]]) * rank_two_rows).applyfunc(s.expand) == s.zeros(1, 5)
    jordan = ((U**2, 0), (U**2, U*V), (U**2, V**2), (U*V, 0),
              (U*V, V**2), (V**2, 0), (V**2, U**2), (V**2-U**2, 0))
    fs, gs = split_representatives()
    split = list(combinations_with_replacement(range(4), 2))
    records = [
        (i, JORDAN_Q, jordan_lift(f, g)) for i, (f, g) in enumerate(jordan, 1)
    ] + [(pair, SPLIT_Q, split_lift(fs[pair[0]], gs[pair[1]])) for pair in split]
    t, k = s.symbols('t k')
    for label, quotient, extension in records:
        first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(quotient))
        if label in (1, 2, 3):
            groups = {(5,)}
        elif isinstance(label, int) and label < 8:
            groups = {(2,), (4,), (5,)}
        elif label == 8:
            groups = {(0, 1, 2), (3, 4), (5,)}
        elif label[0] == 0:
            groups = {(0,), (1,), (2,)}
        elif label in ((1, 1), (1, 2), (2, 2)):
            groups = {(i,) for i in range(6)}
        elif label in ((1, 3), (2, 3)):
            groups = {(0, 3, 5), (1, 4), (2,)}
        else:
            groups = {tuple(range(6))}
        arrows = arrow_stabilizer(first)
        assert invariant_spaces(arrows) == groups
        if label in (1, 2, (0, 0)):
            if label in (1, 2):
                fields = (unit(0, 1, (3, 3)), unit(2, 1, (3, 3)), s.diag(s.Rational(1, 2), 0, 1))
            else:
                fields = (unit(0, 2, (3, 3)), unit(1, 2, (3, 3)), s.diag(1, 1, 0))
            image = s.Matrix.hstack(*(s.Matrix(list(arrow)) for arrow in arrows))
            assert image.row_join(s.Matrix.hstack(*(s.Matrix(list(f)) for f in fields))).rank() == image.rank()

        for omitted in sorted(set().union(*groups) & {0, 2, 5}):
            if label in (1, 2, 4) and omitted == 5:
                axis = 2
            elif label in ((0, 0), (0, 1), (1, 1)) and omitted in (0, 2):
                axis = 0
            else:
                axis = None
            # Some orientations have no exceptions even when the other has one.
            check_axis(first, omitted, axis)
        if label == 8:
            check_parameter_chart(first, (U, V-t*U, W), (t,))
        if label in ((1, 3), (2, 3)):
            check_parameter_chart(first, (U, V, W-t*U), (t,))
        if label == (3, 3):
            check_parameter_chart(first, (U, V-t*U, W-k*U), (t, k))
            check_parameter_chart(first, (U, V-t*U, W), (t,))
            check_parameter_chart(first, (U, V, W-k*U), (k,))
            check_parameter_chart(first, (V, U, W-t*V), (t,))
    print('All eighteen first nets: invariant hyperplanes, projective boundaries, and rank obstructions verified.')


if __name__ == '__main__':
    main()
