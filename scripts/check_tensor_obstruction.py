#!/usr/bin/env python3
"""Second-order obstruction at the classical V_5 tensor, over QQ.

2026-12-05 / v0.2. Requires SymPy and check_classical_tensor.py in this folder.
The determinantal scheme has two adjacent flattening rank conditions.
This computes its primary obstruction modulo infinitesimal base changes;
it does not claim a higher-order equivalence with the AS deformation functor.

Public functions:
    build_linear_data() -> dict with D, J, G, S, C, charts, indices, entries.
    compute_obstruction(data) -> 23 x 231 matrix, columns x_a*x_b, a<=b.
    compute_sl2(data, Q) -> (source_actions, target_actions).

S is a 525 x 21 rational section of ker(D)/im(J), C is a 23 x 425
projection to coker(D). Each chart records the flattening M, its left and
right kernel matrices L,R, an invertible minor, and a coordinate-position
matrix. All choices are deterministic rational linear algebra.
"""

from itertools import product, combinations, combinations_with_replacement
from math import factorial
import json

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_classical_tensor import (DIMS, DEGREES, tensor_entries, flattening,
                                    transvectant_coefficient)

PAIRS = tuple(combinations_with_replacement(range(21), 2))


def matrix_rank(matrix):
    return DomainMatrix.from_Matrix(matrix).rank()


def pivot_columns(matrix):
    return list(DomainMatrix.from_Matrix(matrix).rref()[1])


def null_columns(matrix):
    return DomainMatrix.from_Matrix(matrix).nullspace().to_Matrix().T


def build_linear_data():
    entries, _ = tensor_entries()
    indices = list(product(*(range(d) for d in DIMS)))
    positions = {index: pos for pos, index in enumerate(indices)}
    equations, charts = [], []
    for axes in ((0, 1), (1, 2)):
        other = tuple(a for a in range(4) if a not in axes)
        row_indices = list(product(*(range(DIMS[a]) for a in axes)))
        col_indices = list(product(*(range(DIMS[a]) for a in other)))

        def position(i, j):
            indexed = dict(zip(axes + other, row_indices[i] + col_indices[j]))
            return positions[tuple(indexed[a] for a in range(4))]

        P = s.Matrix(len(row_indices), len(col_indices), position)
        M = flattening(entries, axes)
        L = s.Matrix.hstack(*M.T.nullspace()).T
        R = s.Matrix.hstack(*M.nullspace())
        pc = pivot_columns(M)
        pr = pivot_columns(M[:, pc].T)
        B = M.extract(pr, pc)
        for a in range(L.rows):
            left = [(i, value) for i, value in enumerate(L[a, :]) if value]
            for b in range(R.cols):
                right = [(j, value) for j, value in enumerate(R[:, b]) if value]
                equations.append({int(P[i, j]): lv*rv
                                  for i, lv in left for j, rv in right})
        charts.append(dict(axes=axes, M=M, L=L, R=R, positions=P,
                           pivot_rows=pr, pivot_columns=pc, B=B, Binv=B.inv()))
    D = s.SparseMatrix(len(equations), 525, lambda i, j: equations[i].get(j, 0))
    gauge_columns = []
    for axis in range(4):
        for target in range(DIMS[axis]):
            for source in range(DIMS[axis]):
                column = {}
                for index, value in entries.items():
                    if index[axis] == source:
                        new_index = list(index)
                        new_index[axis] = target
                        pos = positions[tuple(new_index)]
                        column[pos] = column.get(pos, 0) + value
                gauge_columns.append(column)
    J = s.SparseMatrix(525, len(gauge_columns), lambda i, j: gauge_columns[j].get(i, 0))
    K = null_columns(D)
    G = J[:, pivot_columns(J)]
    combined = G.row_join(K)
    selected = pivot_columns(combined)
    S = combined[:, selected[G.cols:]]
    C = null_columns(D.T).T
    assert D.shape == (425, 525)
    assert J.shape == (525, 108)
    assert G.shape == (525, 102)
    assert S.shape == (525, 21)
    assert C.shape == (23, 425)
    assert D*J == s.zeros(425, 108)
    assert D*S == s.zeros(425, 21)
    assert C*D == s.zeros(23, 525)
    assert matrix_rank(G.row_join(S)) == 123
    assert matrix_rank(C) == 23
    return dict(entries=entries, indices=indices, coordinate_positions=positions,
                D=D, J=J, G=G, S=S, C=C, charts=charts)


def flatten_direction(chart, vector):
    M, P = chart['M'], chart['positions']
    return s.SparseMatrix(M.rows, M.cols, lambda i, j: vector[int(P[i, j])])


def compute_obstruction(data):
    """Coefficients of the primary obstruction C*(-L*dM*G0*dM*R).

    G0 has the inverse chosen minor in positions (pivot_columns,pivot_rows).
    This formula uses fixed kernel bases and agrees to order two with the
    exact Schur-complement equations on the invertible-minor chart.
    """
    S, C = data['S'], data['C']
    blocks = []
    for chart in data['charts']:
        L, R, pr, pc, Binv = [chart[k] for k in
                             ('L', 'R', 'pivot_rows', 'pivot_columns', 'Binv')]
        left, right = [], []
        for a in range(21):
            h = flatten_direction(chart, S[:, a])
            left.append(L*h[:, pc])
            right.append(Binv*h[pr, :]*R)
        columns = []
        for a, b in PAIRS:
            value = -(left[a]*right[b])
            if a != b:
                value -= left[b]*right[a]
            columns.append(s.Matrix(list(value)))
        blocks.append(s.Matrix.hstack(*columns))
    Q = C*s.Matrix.vstack(*blocks)
    assert Q.shape == (23, 231)
    assert matrix_rank(Q) == 23
    return Q


def factor_action(axis, kind):
    """sl_2 on (Sym^d k^2)^*, dual to the monomial basis."""
    d = DEGREES[axis]
    X = s.zeros(d+1)
    for i in range(d+1):
        if kind == 'h':
            X[i, i] = 2*i-d
        elif kind == 'e' and i < d:
            X[i+1, i] = -(i+1)
        elif kind == 'f' and i > 0:
            X[i-1, i] = -(d-i+1)
    return X


def tensor_action(axes, kind):
    answer = s.zeros(s.prod(DIMS[a] for a in axes))
    for position, axis in enumerate(axes):
        factors = [factor_action(a, kind) if j == position else s.eye(DIMS[a])
                   for j, a in enumerate(axes)]
        answer += s.kronecker_product(*factors)
    return s.SparseMatrix(answer)


def quotient_action(projection, action):
    pc = pivot_columns(projection)
    return projection*action[:, pc]*projection[:, pc].inv()


def quadratic_monomial_action(action):
    """Derivative action on the column of monomials x_a*x_b, a<=b."""
    result = s.zeros(len(PAIRS))
    lookup = {pair: i for i, pair in enumerate(PAIRS)}
    for row, (a, b) in enumerate(PAIRS):
        for j in range(21):
            result[row, lookup[tuple(sorted((j, b)))]] += action[a, j]
            result[row, lookup[tuple(sorted((a, j)))]] += action[b, j]
    return result


def compute_sl2(data, Q):
    D, G, S, C = [data[k] for k in ('D', 'G', 'S', 'C')]
    tangent_basis = G.row_join(S)
    rp = pivot_columns(tangent_basis.T)
    tangent_projection = tangent_basis[rp, :].inv()[-21:, :]
    cp = pivot_columns(C)
    Cright = C[:, cp].inv()
    source, target = {}, {}
    for kind in ('h', 'e', 'f'):
        ambient = tensor_action(tuple(range(4)), kind)
        source[kind] = tangent_projection*(ambient*S)[rp, :]
        normal_blocks = []
        for chart in data['charts']:
            axes = chart['axes']
            other = tuple(a for a in range(4) if a not in axes)
            L, R = chart['L'], chart['R']
            XA = quotient_action(L, tensor_action(axes, kind))
            XB = quotient_action(R.T, tensor_action(other, kind))
            normal_blocks.append(s.kronecker_product(XA, s.eye(R.cols))
                                 + s.kronecker_product(s.eye(L.rows), XB))
        normal_action = s.SparseMatrix(s.diag(*normal_blocks))
        assert D*ambient == normal_action*D
        target[kind] = C*normal_action[:, cp]*Cright
    for representation in (source, target):
        h, e, f = [representation[k] for k in ('h', 'e', 'f')]
        assert h*e-e*h == 2*e
        assert h*f-f*h == -2*f
        assert e*f-f*e == h
    for kind in ('h', 'e', 'f'):
        assert Q*quadratic_monomial_action(source[kind]) == target[kind]*Q
    assert highest_weights(source['h']) == [10, 6, 2]
    assert highest_weights(target['h']) == [12, 8, 0]
    return source, target


def highest_weights(cartan):
    weights = {int(k): int(v) for k, v in cartan.eigenvals().items()}
    answer = []
    while weights:
        high = max(weights)
        answer.append(high)
        for weight in range(high, -high-1, -2):
            weights[weight] -= 1
            if not weights[weight]:
                del weights[weight]
    return answer


def irreducible_basis(representation, weights):
    """Columns are standard monomial bases, fixed by rational highest vectors."""
    h, e, f = [representation[k] for k in ('h', 'e', 'f')]
    columns = []
    for n in weights:
        highest = e.col_join(h-n*s.eye(h.rows)).nullspace()
        assert len(highest) == 1
        v = highest[0]
        v /= next(coefficient for coefficient in v if coefficient)
        columns.append(v)
        for i in range(n):
            v = f*v/(n-i)
            columns.append(v)
    result = s.Matrix.hstack(*columns)
    assert result.rows == result.cols and matrix_rank(result) == result.rows
    return result


def monomial_substitution(change):
    """Matrix taking monomials in x to monomials in change*x."""
    lookup = {pair: i for i, pair in enumerate(PAIRS)}
    result = s.zeros(len(PAIRS))
    for row, (a, b) in enumerate(PAIRS):
        left = [(i, value) for i, value in enumerate(change[a, :]) if value]
        right = [(j, value) for j, value in enumerate(change[b, :]) if value]
        for i, lv in left:
            for j, rv in right:
                result[row, lookup[tuple(sorted((i, j)))]] += lv*rv
    return result


def transvectant_normal_form(Q, source, target):
    """Return the exact binary-form coordinates and twelve integer couplings.

    Normalized transvectants divide the usual r-th transvectant by
    falling(a,r)*falling(b,r). Target rescalings are stated in the manuscript.
    """
    TA = irreducible_basis(source, [10, 6, 2])
    TB = irreducible_basis(target, [12, 8, 0])
    scales = [s.Rational(144, 5)]*13 + [s.Rational(198, 5)]*9 + [s.Integer(1512)]
    target_scaling = s.diag(*scales)
    canonical = target_scaling*TB.inv()*Q*monomial_substitution(TA)
    expected = {
        (12, 10, 10): 75, (12, 10, 6): -120, (12, 10, 2): 60, (12, 6, 6): -64,
        (8, 10, 10): 15, (8, 10, 6): 30, (8, 10, 2): -30,
        (8, 6, 6): -48, (8, 6, 2): -44,
        (0, 10, 10): 15, (0, 6, 6): -192, (0, 2, 2): 280,
    }
    Aoff, Boff = {10: 0, 6: 11, 2: 18}, {12: 0, 8: 13, 0: 22}
    lookup = {pair: i for i, pair in enumerate(PAIRS)}
    reconstructed = s.zeros(23, 231)
    for (n, a, b), coefficient in expected.items():
        r = (a+b-n)//2
        denominator = s.Integer(factorial(a)//factorial(a-r))*(factorial(b)//factorial(b-r))
        for i in range(a+1):
            for j in range(b+1):
                k = i+j-r
                if 0 <= k <= n:
                    value = transvectant_coefficient(a, b, r, i, j)/denominator
                    column = lookup[tuple(sorted((Aoff[a]+i, Aoff[b]+j)))]
                    reconstructed[Boff[n]+k, column] += coefficient*value
    assert reconstructed == canonical
    return dict(matrix=canonical, source_basis=TA,
                target_basis=TB*target_scaling.inv(), couplings=expected)


def exterior_action(d, k, kind):
    """sl_2 on exterior^k Sym^d, in increasing wedge monomial bases."""
    indices = list(combinations(range(d+1), k))
    positions = {index: pos for pos, index in enumerate(indices)}
    action = s.zeros(len(indices))
    for column, index in enumerate(indices):
        if kind == 'h':
            action[column, column] = sum(d-2*i for i in index)
            continue
        for location, i in enumerate(index):
            j, coefficient = (i-1, i) if kind == 'e' else (i+1, d-i)
            if not coefficient:
                continue
            destination = list(index)
            destination[location] = j
            if len(set(destination)) < k:
                continue
            inversions = sum(destination[a] > destination[b]
                             for a in range(k) for b in range(a+1, k))
            action[positions[tuple(sorted(destination))], column] += (-1)**inversions*coefficient
    return action


def compare_plucker(normal_form):
    """Compare every coefficient with pi wedge pi projected to F12+F8+F0.

    The manuscript identifies this projection with the natural Jacobi
    equations using the known SL2 modules and the rank-23 bracket calculation.
    This function checks the remaining coordinate identity independently.
    """
    source = {kind: exterior_action(6, 2, kind) for kind in ('h', 'e', 'f')}
    target = {kind: exterior_action(6, 4, kind) for kind in ('h', 'e', 'f')}
    assert highest_weights(source['h']) == [10, 6, 2]
    assert highest_weights(target['h']) == [12, 8, 6, 4, 0]
    A_basis = irreducible_basis(source, [10, 6, 2])
    B_basis = irreducible_basis(target, [12, 8, 6, 4, 0])
    wedge2 = list(combinations(range(7), 2))
    wedge4 = list(combinations(range(7), 4))
    positions4 = {index: pos for pos, index in enumerate(wedge4)}
    wedge_square = s.zeros(35, 231)
    for column, (a, b) in enumerate(PAIRS):
        index = wedge2[a]+wedge2[b]
        if len(set(index)) < 4:
            continue
        inversions = sum(index[i] > index[j] for i in range(4) for j in range(i+1, 4))
        wedge_square[positions4[tuple(sorted(index))], column] = 2*(-1)**inversions
    selected = list(range(22))+[34]  # F12, F8, F0; omit F6 and F4.
    projection = B_basis.inv()[selected, :]
    source_scaling = s.diag(*([1]*11+[s.Rational(8, 3)]*7+[2]*3))
    target_scaling = s.diag(*([s.Rational(3, 2)]*13+[s.Rational(11, 8)]*9+[105]))
    projected = projection*wedge_square*monomial_substitution(A_basis*source_scaling)
    assert target_scaling*projected == normal_form['matrix']
    assert matrix_rank(projected) == 23
    return dict(source_basis=A_basis, target_projection=projection,
                source_scaling=source_scaling, target_scaling=target_scaling,
                wedge_square_matrix=wedge_square)


def main():
    data = build_linear_data()
    Q = compute_obstruction(data)
    source, target = compute_sl2(data, Q)
    normal_form = transvectant_normal_form(Q, source, target)
    compare_plucker(normal_form)
    print(json.dumps({
        'field': 'QQ (exact rational arithmetic)',
        'linear_equations_shape': list(data['D'].shape),
        'linear_equations_rank': 402,
        'slice_shape': list(data['S'].shape),
        'cokernel_projection_shape': list(data['C'].shape),
        'quadratic_obstruction_shape': list(Q.shape),
        'quadratic_obstruction_rank': matrix_rank(Q),
        'source_sl2_highest_weights': highest_weights(source['h']),
        'target_sl2_highest_weights': highest_weights(target['h']),
        'sl2_commutators_and_quadratic_equivariance': True,
        'all_transvectant_coefficients_verified': True,
        'plucker_projection_identity_verified': True,
        'plucker_source_scalings': ['1', '8/3', '2'],
        'plucker_target_scalings_for_integer_normal_form': ['3/2', '11/8', '105'],
        'not_claimed': ['higher-order formal equivalence',
                        'AS regularity of every tensor satisfying rank conditions'],
    }, indent=2))


if __name__ == '__main__':
    main()
