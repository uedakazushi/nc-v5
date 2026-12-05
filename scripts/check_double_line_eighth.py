#!/usr/bin/env python3
"""Check the two-small-block contraction formulas used for double-line type 8."""

import sympy as s

from check_linear_kernel_extensions import JORDAN_Q, K, U, V, W, jordan_lift
from check_paired_linear_kernels import contract, extension_basis, projected_map


def check_case(X, P, Q, F, t):
    m, n = X.rows, F.rows
    D1 = s.eye(n)
    D1[0, 1] = 1
    A = X.row_join(P).col_join(Q.row_join(F))
    D = s.diag(s.zeros(m), D1)
    V0 = s.eye(5) - t*A - D
    N = U*A + V*V0 + W*D
    left = s.Matrix.hstack(*contract(K, N).T.nullspace()).T
    right = s.Matrix.hstack(*contract(JORDAN_Q, N).nullspace())
    commutator = A*D - D*A
    rows = s.Matrix.hstack(*commutator.T.nullspace()).T
    mapped = (rows*A).row_join(rows*V0).row_join(rows*D)
    assert mapped.rank() == left.rows
    assert mapped * contract(K, N) == s.zeros(left.rows, 15)
    assert right.cols == 2*m-X.rank()

    extension = jordan_lift(V**2-U**2, 0)
    direct = mapped * contract(extension, N) * right
    assert direct == rows * (V0**2-A**2) * right[:5, :]
    if X.is_zero_matrix and Q.is_zero_matrix and P.rank() == m:
        for block in extension_basis('Jordan', (U, V, W)):
            assert left * contract(block, N) * right == s.zeros(left.rows, right.cols)
    return left.rows, right.cols, direct.rank()


def check_second_component(A, D, t):
    V0 = s.eye(5) - t*A - D
    N = U*A + V*V0 + W*D
    left = s.Matrix.hstack(*contract(K, N).T.nullspace()).T
    right = s.Matrix.hstack(*contract(JORDAN_Q, N).nullspace())
    gluing = left * contract(jordan_lift(V**2-U**2, 0), N) * right
    cokernel = gluing.T.nullspace()
    if not cokernel:
        return 0
    projected = s.Matrix.hstack(*cokernel).T
    basis = extension_basis('Jordan', (U, V, W))[3:]
    return projected_map(basis, lambda C: projected*left*contract(C, N)*right).rank()


def check_rank_boundaries():
    for m in (1, 2, 4):
        n = 5 - m
        A = s.diag(*range(-1, 4))
        D = s.zeros(m).row_join(s.ones(m, n)).col_join(s.zeros(n, 5))
        assert check_second_component(A, D, t=0) <= 1
        print(f'Binary determinant, rank one, weights {m} + {n}: verified gluing bound')

    for e in (1, 2):
        m = 5 - e
        jordan = s.zeros(e)
        if e == 2:
            jordan[0, 1] = 1
        D = s.diag(s.zeros(m), s.eye(e) + jordan)
        A = s.diag(0, *([s.Rational(1, 3)] * (m - 1))).row_join(s.ones(m, e)).col_join(
            s.ones(e, m).row_join(2*jordan))
        assert check_second_component(A, D, t=2) <= 1
        print(f'Determinant multiplicity and rank {e}: verified gluing bound')


def check_binary_four_one():
    from analyze_candidate import analyze
    from check_linear_kernel_incidence import pair_from_nets

    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    B = s.zeros(5)
    for i in range(3):
        B[i, i + 1] = 1
    for sign in (-1, 1):
        A = s.diag(sign, sign, -sign, -sign, 0)
        A[2, 4] = 1
        result = analyze(*pair_from_nets(first, [A, s.eye(5), B]))
        assert result['incidence_rank'] == 18
        assert result['bilateral_schur_rigidity_ranks'] == {'first': [49, 18], 'second': [49, 22]}
        print(f'Binary determinant, chains 4 + 1, sign {sign}: verified rigidity obstruction')

    parameter = s.Symbol('parameter')
    for k in (1, 2):
        A = s.diag(1, 1, 1, 1, 0)
        A[k, k] = 1-parameter
        A[k, 4] = 1
        A[4, k] = parameter
        N = U*A + V*s.eye(5) + W*B
        svec = s.eye(5)
        z = -parameter*svec[:, k] + parameter*svec[:, 4]
        commutator = A*B-B*A
        assert commutator.rank() == 2
        assert s.Matrix.hstack(svec[:, k-1], z, commutator).rank() == 2
        for x in (svec[:, 0], svec[:, 4], svec[:, 1], svec[:, k+1]):
            assert s.Matrix.hstack(svec[:, k-1], z, (s.eye(5)-A**2)*x).rank() == 2
        assert A.trace().diff(parameter) == -1
        assert contract(first, N.subs(parameter, 2)).rank() == 18
        print(f'Binary determinant, chains 4 + 1, overlap {k}: verified trace-changing family')


def check_binary_three_two_outer_weights():
    B = s.zeros(5)
    for row, col in ((0, 1), (1, 2), (3, 4)):
        B[row, col] = 1
    extension = jordan_lift(V**2-U**2, 0)
    for k, row, col in ((-1, 0, 4), (2, 3, 2)):
        A = s.diag(1, 1, 2, -1, -1)
        A[row, col] = 1
        N = U*A + V*s.eye(5) + W*B
        left = s.Matrix.hstack(*contract(K, N).T.nullspace()).T
        right = s.Matrix.hstack(*contract(JORDAN_Q, N).nullspace())
        assert (left.rows, right.cols) == (4, 4)
        assert left*contract(extension, N)*right == s.zeros(4)
        print(f'Binary determinant, chains 3 + 2, overlap {k}: verified zero gluing')


def check_binary_three_two_inner_weights():
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))

    def check_family(name, data, short_starts_low):
        traces = set()
        for A, edge in data:
            B = s.zeros(5)
            if short_starts_low:
                B[:2, 2:4] = s.eye(2)
                B[2:4, 4] = edge
            else:
                B[0, 1:3] = edge
                B[1:3, 3:5] = s.eye(2)
            N = U*A + V*s.eye(5) + W*B
            assert contract(first, N).rank() == 18, name
            traces.add(s.trace(A))
        assert len(traces) == len(data), name
        print(f'Binary determinant, chains 3 + 2: verified {name} family')

    check_family(
        'equal two-dimensional blocks',
        [(s.diag(1, value, 1, value, 1), s.Matrix([1, 1])) for value in (2, 3)],
        short_starts_low=True,
    )
    X = s.diag(1, -1)
    for name, u in (('zero terminal commutator', s.Matrix([1, 0])),
                    ('nonzero terminal commutator', s.Matrix([0, 1]))):
        check_family(
            name,
            [(s.diag(X, s.Matrix([[1, 1 + value], [0, value]]), 1), u)
             for value in (2, 3)],
            short_starts_low=True,
        )
    check_family(
        'terminal scalar variation',
        [(s.diag(X, s.Matrix([[1, 3], [0, 2]]), a), s.Matrix([3, 1])) for a in (0, 1)],
        short_starts_low=True,
    )
    check_family(
        'upper two-dimensional block variation',
        [(s.diag(1, X, X + value*s.Matrix([[0, 1], [0, 1]])), s.Matrix([[1, 0]]))
         for value in (1, 2)],
        short_starts_low=False,
    )


def check_binary_rank_two():
    from itertools import combinations_with_replacement

    B = s.zeros(5)
    for i in (0, 1):
        B[i, i+1] = 1
    for first_weight, second_weight in combinations_with_replacement(range(3), 2):
        weights = (0, 1, 2, first_weight, second_weight)
        A = s.Matrix(5, 5, lambda i, j: (i+1)**2 + j + 1 if weights[i] == weights[j] else 0)
        assert check_second_component(A, B, t=0) <= 1
    print('Binary determinant, chains 3 + 1 + 1: checked six weight placements')

    B = s.zeros(5)
    B[0, 1] = B[2, 4] = 1
    A = s.diag(1, s.Matrix([[1, 0, 0], [0, 1, 0], [0, 1, 2]]), 3)
    assert check_second_component(A, B, t=0) <= 1
    print('Binary determinant, staggered chains: checked the middle extra weight')


def check_binary_two_levels():
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    for injective in (False, True):
        traces = set()
        for value in (1, 3, 4) if injective else (3, 4):
            B = s.zeros(5)
            if injective:
                B[:2, 3:] = s.eye(2)
                Y = s.Matrix([[value, 2], [0, 1]])
                X = Y.row_join(s.Matrix([0, 1])).col_join(
                    s.Matrix([[1-value**2, -2*(value+1), -3]]))
                assert X.det() != 0
            else:
                B[:2, 2:4] = s.eye(2)
                X = s.diag(1, -1)
                Y = s.Matrix([[2, 1, 1], [0, -1, 0], [0, 0, value]])
            A = s.diag(X, Y)
            assert contract(first, U*A + V*s.eye(5) + W*B).rank() == 18
            traces.add(s.trace(A))
        assert len(traces) == (3 if injective else 2)
        print(f'Binary determinant, two weights, injective={injective}: verified trace family')


def check_double_factor_semisimple():
    basis = s.eye(5)
    B = s.diag(0, 0, 0, 1, 1)
    B[0, 1] = 1
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    for k in (0, 1):
        A = s.zeros(5)
        A[0, 0] = A[1, 1] = A[3, 2] = A[4, 3] = 1
        A[0, 1] = -1
        changed = basis.copy()
        if k == 0:
            A[0, 2] = 2
            changed[:, 2] = basis[:, 2] - 2*basis[:, 0]
        else:
            A[2, 1] = 2
            A[3, 1] = -2
            changed[:, 1] = basis[:, 1] + 2*basis[:, 2]
        N = U*A + V*(s.eye(5) - B) + W*B
        assert contract(first, N).rank() == 18
        endomorphism = changed*s.diag(1, 1, 0, 0, 0)*changed.inv()
        assert endomorphism*A == A*endomorphism and endomorphism*B == B*endomorphism
        print(f'Double factor, semisimple, short weight {k}: verified direct decomposition')

    A = s.zeros(5)
    A[2, 3] = A[4, 2] = A[4, 3] = 1
    assert (A*B-B*A).rank() == 2
    assert check_second_component(A, B, t=0) <= 1
    print('Double factor, semisimple, two directions: verified tangent bound')


def check_double_factor_commutator_one():
    from analyze_candidate import analyze
    from check_linear_kernel_incidence import pair_from_nets

    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    D = s.diag(0, 0, 0, 1, 1)
    D[0, 1] = D[4, 3] = 1
    for rho in (0, 1):
        for sign in (-1, 1):
            A = s.zeros(5)
            A[1, 1] = A[4, 3] = sign
            A[0, 1] = -sign
            A[3, 1] = 1
            if rho:
                A[2, 0] = A[0, 2] = 1
            else:
                A[0, 0] = sign
                A[3, 2] = 1
            assert (A*D-D*A).rank() == 1
            result = analyze(*pair_from_nets(first, [A, s.eye(5)-D, D]))
            assert result['incidence_rank'] == 18
            assert result['bilateral_schur_rigidity_ranks']['second'][0] == 48
            print(f'Double root, commutator one, coupling one, rho={rho}, sign={sign}: non-Schur')

    basis = s.eye(5)
    for weight in (0, 1):
        A = s.diag(1, 1, -1, 0, 0)
        A[0, 1] = -1
        A[4, 3] = A[3, 0] = A[4, 0] = 1
        A[4, 1] = -1
        changed = basis.copy()
        if weight == 0:
            A[0, 2] = 2
            A[3, 2] = A[4, 2] = 1
            changed[:, 2] = basis[:, 2] - basis[:, 0]
        else:
            A[2, 1] = 2
            changed[:, 1] = basis[:, 1] + basis[:, 2]
        N = U*A + V*(s.eye(5)-D) + W*D
        assert (A*D-D*A).rank() == 1 and A[3:, :3].rank() == 2
        assert len(contract(JORDAN_Q, N).nullspace()) == 3
        assert contract(first, N).rank() == 18
        endomorphism = changed*s.diag(0, 0, 1, 0, 0)*changed.inv()
        assert endomorphism*A == A*endomorphism and endomorphism*D == D*endomorphism
        print(f'Double root, coupling two, rho=1, short weight {weight}: split')

    for sign in (-1, 1):
        A = s.zeros(5)
        A[0, 0] = A[1, 1] = A[4, 3] = sign
        A[0, 1] = -sign
        A[3, 0] = A[4, 0] = A[3, 2] = A[4, 2] = 1
        A[4, 1] = -1
        assert (A*D-D*A).rank() == 1 and A[3:, :3].rank() == 2
        result = analyze(*pair_from_nets(first, [A, s.eye(5)-D, D]))
        assert result['incidence_rank'] == 18
        assert result['bilateral_schur_rigidity_ranks'] == {'first': [49, 18], 'second': [49, 22]}
        print(f'Double root, coupling two, rho=0, sign={sign}: verified rigidity obstruction')


def check_double_factor_commutator_two():
    from sympy.polys.matrices import DomainMatrix

    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    D = s.diag(0, 0, 0, 1, 1)
    D[0, 1] = D[4, 3] = 1
    t = s.Symbol('t')
    field = s.QQ.frac_field(t)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    basis = s.eye(5)
    perturbations = [
        over_field(contract(first, arrow*basis[:, i]*basis[j, :]))
        for arrow in (U, V, W) for i in range(5) for j in range(5)
    ]
    for weight in (1, 2):
        for sign in (-1, 1):
            alpha = 1/(t + sign)
            f = 1/(sign - t)
            A = s.zeros(5)
            A[0, 0] = A[1, 1] = alpha
            A[4, 3] = f
            A[0, 1] = -alpha
            A[3, 0] = A[4, 0] = 1
            A[4, 1] = -1
            A[2, 2+weight] = 1
            N = U*A + V*(s.eye(5)-t*A-D) + W*D
            incidence = over_field(contract(first, N))
            left = incidence.transpose().nullspace()
            right = incidence.nullspace().transpose()
            assert left.shape == (7, 25) and right.shape == (25, 7)
            columns = [over_field(s.Matrix(list((left*delta*right).to_Matrix())))
                       for delta in perturbations]
            assert DomainMatrix.hstack(*columns).rank() == 22
            print(f'Double root, commutator two, weight {weight}, sign {sign}: rigidity rank 22 over QQ(t)')


def check_simple_factor_rank_two_families():
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    D = s.diag(0, 0, 0, 0, 1)
    D[0, 1] = 1
    for two_short_low in (False, True):
        for nu in (0, 1):
            traces = set()
            for alpha in (2, 3):
                A = s.zeros(5)
                A[0, 0] = A[1, 1] = alpha
                A[0, 1] = -alpha
                A[0, 2] = 1
                A[0, 4], A[1, 4] = -1, 1
                A[4, 0] = 1-alpha**2
                if two_short_low:
                    A[2, 2] = nu
                    A[4, 2] = -alpha-nu if nu else 0
                    A[4, 3] = 1
                else:
                    A[3, 3] = nu
                    A[3, 4] = 1
                    A[3, 1] = alpha-nu if nu else 0
                    A[4, 2] = 1
                N = U*A + V*(s.eye(5)-D) + W*D
                assert contract(first, N).rank() == 18
                traces.add(s.trace(A))
            assert len(traces) == 2
            print(f'Simple factor, rank two, two short low={two_short_low}, nu={nu}: verified trace family')


def main():
    print('Upper, zero X:', check_case(s.zeros(2), s.eye(3)[:2, :],
                                        s.zeros(3, 2), s.zeros(3), 2))
    print('Lower, rank-one X:', check_case(s.diag(0, s.Rational(1, 3)), s.zeros(2, 3),
                                           s.Matrix([[1, 0], [0, 0], [0, 0]]), s.zeros(3), 2))
    print('Upper, rank-one X:', check_case(s.diag(0, s.Rational(1, 3)),
                                           s.Matrix([[1, 0, 0], [0, 0, 0]]),
                                           s.zeros(3, 2), s.zeros(3), 2))
    print('Three-dimensional zero block:', check_case(s.diag(0, 1, 2),
                                                       s.Matrix([[1, 0], [0, 0], [0, 0]]),
                                                       s.zeros(2, 3), s.zeros(2), 2))


def check_simple_factor_rank_three_boundaries():
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))

    B = s.zeros(4)
    B[:2, 2:] = s.eye(2)
    X = s.zeros(4)
    X[2, 0] = 1
    assert (X*B - B*X).rank() == 2

    B = s.zeros(4)
    B[0, 1] = B[1, 2] = 1
    X = s.diag(1, 2, 2, 3)
    X[3, 0] = 1
    X = (s.eye(4) + B).inv()*X
    for row in (s.Matrix([[1, 0, 0, 0]]), s.Matrix([[0, 1, 0, 0]]),
                s.Matrix([[0, 0, 1, 0]])):
        assert (X*B - B*X).col_join(row*(B-s.eye(4))).rank() >= 2
    print('Simple factor, rank three: verified commutator obstruction at the smaller right kernel')

    D = s.diag(B, 1)
    A = s.diag(X, 0)
    A[3, 4] = 1
    ranks = set()
    for value in (0, 1, 2):
        A[4, 4] = value
        N = U*A + V*(s.eye(5)-D) + W*D
        ranks.add(contract(first, N).rank())
    assert len(ranks) == 1
    print('Simple factor, rank three: checked scalar variation with zero outgoing block')


def check_squarezero_simple_factor_variation():
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    D = s.diag(0, 0, 0, 0, 1)
    D[0, 2] = D[1, 3] = 1
    A = s.diag(1, -1, 1, -1, 0)
    A[4, 0] = A[1, 4] = 1
    ranks = set()
    for value in (0, 1, 2):
        A[4, 4] = value
        N = U*A + V*(s.eye(5)-A-D) + W*D
        ranks.add(contract(first, N).rank())
    assert len(ranks) == 1
    print('Simple factor, square-zero zero block: checked scalar variation with BP=0')


def check_simple_factor_squarezero_families():
    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    D = s.diag(0, 0, 0, 0, 1)
    D[:2, 2:4] = s.eye(2)
    for offset in (-1, 0, 1):
        traces = set()
        for nu in (s.Integer(2), s.Integer(3)):
            S = s.diag(nu, 1)
            Z, u, m = s.zeros(2), s.zeros(2, 1), s.zeros(1, 2)
            v, ell = s.Matrix([1, 0]), s.Matrix([[1-nu**2, 0]])
            if offset == 1:
                Z[1, 0] = 1
                u[1] = 1/(nu-1)
            if offset == -1:
                Z[0, 1] = 1
                m[1] = -nu-1
            A = s.zeros(5)
            A[:2, :2] = A[2:4, 2:4] = S
            A[:2, 2:4] = Z-S
            A[:2, 4], A[2:4, 4] = u-v, v
            A[4, :2], A[4, 2:4] = ell, m
            assert (A*D-D*A).rank() == 2
            assert contract(first, U*A+V*(s.eye(5)-D)+W*D).rank() == 18
            traces.add(s.trace(A))
        assert len(traces) == 2
        print(f'Square-zero simple factor, offset {offset}: verified trace family')


def second_rigidity_rank(D, t):

    from sympy.polys.matrices import DomainMatrix

    extension = jordan_lift(V**2-U**2, 0)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
    field = s.QQ.frac_field(t)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    basis = s.eye(5)
    perturbations = [
        over_field(contract(first, arrow*basis[:, i]*basis[j, :]))
        for arrow in (U, V, W) for i in range(5) for j in range(5)
    ]

    def rigidity_rank(A):
        N = U*A + V*(s.eye(5)-t*A-D) + W*D
        incidence = over_field(contract(first, N))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [over_field(s.Matrix(list((left*delta*right).to_Matrix())))
                   for delta in perturbations]
        return DomainMatrix.hstack(*columns).rank()

    return rigidity_rank


def check_simple_factor_squarezero_rigidity():
    from itertools import product

    D = s.diag(0, 0, 0, 0, 1)
    D[:2, 2:4] = s.eye(2)
    t = s.Symbol('t')
    rigidity_rank = second_rigidity_rank(D, t)

    signs = tuple(product((-1, 1), repeat=2))
    aligned = []
    for lower, upper in product(signs, repeat=2):
        if lower == upper or (lower[0], upper[0]) == (lower[1], upper[1]):
            continue
        S = s.diag(*(1/(t+sign) for sign in lower))
        T = s.diag(*(1/(t+sign) for sign in upper))
        A = s.diag(S, T, 0)
        A[:2, 2:4] = -T
        A[4, 2:4] = s.ones(1, 2)
        aligned.append(rigidity_rank(A))
    assert sorted(aligned) == [18]*4 + [21]*6

    for sign in (-1, 1):
        a, b = 1/(t+sign), 1/(t-sign)
        Kt = t**2-1
        S, T = s.diag(a, b), s.diag(b, b)
        Z = s.Matrix([[0, 0], [-Kt/(2*Kt*b-2*t), 0]])
        A = s.diag(S, T, 0)
        A[:2, 2:4] = Z-T
        A[4, 2] = 1
        A[1, 4], A[3, 4] = -1, 1
        assert rigidity_rank(A) == 22
    print('Square-zero simple factor: verified ten aligned and two staggered ranks over QQ(t)')


def check_length_three_completion():
    t = s.Symbol('t')
    roots = (1/(t-1), 1/(t+1))
    D = s.diag(0, 0, 0, 0, 1)
    D[0, 1], D[1, 2], D[0, 2] = 1, 1, -1
    rigidity_rank = second_rigidity_rank(D, t)
    u, m = s.symbols('u m', nonzero=True)
    k = t**2-1

    def matrix(a, b, h, u, m):
        return s.Matrix([
            [a, -b, h, -1, 0],
            [0, b, -h, 1, 0],
            [0, 0, h, 0, 0],
            [0, u, 0, 0, 0],
            [0, m*(b-a), 0, m, 0],
        ])

    for a, h in (roots, roots[::-1]):
        assert rigidity_rank(matrix(a, h, h, 0, 1)) == 22

    quotient = s.eye(5)[1:, :]
    quotient[3, 0] = -m
    for a in roots:
        for h in roots:
            b = h+u*(k*h-2*t)
            A = matrix(a, b, h, u, m)
            row = quotient*(A*D-D*A)[:, 2]
            G = quotient*((s.eye(5)-D-t*A)**2-A**2)
            for column, multiple in enumerate((0, k*b-2*t, t-k*h, k+1/u, 0)):
                assert (G[:, column]-multiple*row).applyfunc(s.cancel).is_zero_matrix
    print('Length three: verified two rigidity ranks and all four trace variation identities')


if __name__ == '__main__':
    main()
    check_rank_boundaries()
    check_binary_four_one()
    check_binary_three_two_outer_weights()
    check_binary_three_two_inner_weights()
    check_binary_rank_two()
    check_binary_two_levels()
    check_double_factor_semisimple()
    check_double_factor_commutator_one()
    check_double_factor_commutator_two()
    check_simple_factor_rank_two_families()
    check_simple_factor_rank_three_boundaries()
    check_squarezero_simple_factor_variation()
    check_simple_factor_squarezero_families()
    check_simple_factor_squarezero_rigidity()
    check_length_three_completion()
