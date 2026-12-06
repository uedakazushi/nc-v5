#!/usr/bin/env python3
"""Verify geometric exclusions and boundary reductions for rank strata."""

from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_cross_vw_u_w_square_rank_strata import (
    MIXED_RANK_CUBIC_PROFILE, DOUBLE_RANK_TWO_CUBIC_PROFILE, MOVING_CUBIC_PROFILE, MOVING_PENCIL_COMPANION_PROFILE,
    MOVING_PENCIL_QUARTIC_PROFILE, MOVING_QUARTIC_PROFILE, NONRIGID_SCHUR_PROFILE,
    NON_SCHUR_COMPANION_PROFILE, NON_SCHUR_QUARTIC_PROFILE, PARALLEL_TAIL_CUBIC_PROFILE,
    BOTH_BORDERED_RANK_TWO_FINAL_CUBIC_PROFILE,
    BOTH_BORDERED_RANK_TWO_CUBIC_PROFILE, BOTH_BORDERED_COMPANION_CUBIC_PROFILE, BOTH_BORDERED_CUBIC_PROFILE, RANK_ONE_MIDDLE_FINAL_CUBIC_PROFILE, RANK_ONE_MIDDLE_COMPANION_CUBIC_PROFILE, RANK_ONE_MIDDLE_MOVING_CUBIC_PROFILE, MIDDLE_RANK_TWO_COMPANION_PROFILE, MIDDLE_RANK_TWO_CUBIC_PROFILE, JORDAN_COMPLEMENT_CUBIC_PROFILE, DUAL_FULL_W_CUBIC_PROFILE, FULL_W_CUBIC_PROFILE, BORDERED_COMPLEMENT_CUBIC_PROFILE, TWO_COLUMN_COMPLEMENT_CUBIC_PROFILE, COMPLEMENT_QUADRATIC_CUBIC_PROFILE, RECTANGULAR_QUARTIC_PROFILE, INVARIANT_LINE_QUARTIC_PROFILE, CUBIC_FACTOR_QUARTIC_PROFILE, TWO_QUADRATICS_QUARTIC_PROFILE, RANK_ONE_W_QUARTIC_PROFILE, INDEPENDENT_ROWS_QUARTIC_PROFILE, LOWER_INCIDENCE_QUARTIC_PROFILE, HEAD_BOUNDARY_QUARTIC_PROFILE, ZERO_COLUMN_QUARTIC_PROFILE, TAIL_NORMAL_FORM_QUARTIC_PROFILE, RANK_ONE_COMPANION_PROFILE, RANK_ONE_PENCIL_QUARTIC_PROFILE, PROPORTIONAL_COMPANION_PROFILE, PROPORTIONAL_QUARTIC_PROFILE, REVERSE_MIXED_CUBIC_PROFILES, SINGLE_RANK_CUBIC_PROFILE,
    arrow_matrix, block_minors, first_coefficients, graded_endomorphism_equations, graded_layouts,
    groebner, matching_bound, normal_forms, rank_charts, remove_constant_pivots,
)


def dense(block):
    rows = sorted({i for i, _ in block})
    cols = sorted({j for _, j in block})
    return s.Matrix([[block.get((i, j), s.S.Zero) for j in cols] for i in rows])


def chart(profile):
    source, target, selected_w_ranks, ranks = profile
    degree = sum(target) - sum(source)
    blocks, profiles = next((b, ps) for x, y, b, ps in graded_layouts(degree)
                            if (x, y) == (source, target))
    assert ranks in profiles
    arrows = [arrow_matrix(source, target, a) for a in range(3)]
    W = next(normal for w_ranks, _, normal, _ in rank_charts(source, target, arrows, degree)
             if w_ranks == selected_w_ranks)
    normalization = {value: W[i, j] for (i, j), value in arrows[2].todok().items()}
    blocks = [{key: value for key, f in block.items() if (value := f.xreplace(normalization))}
              for block in blocks.values()]
    variables = sorted(arrows[0].free_symbols | arrows[1].free_symbols, key=str)
    ring, identity = normal_forms(groebner([], variables))
    compressed = [remove_constant_pivots(block, rank, ring) for block, rank in zip(blocks, ranks)]
    equations = {
        f.as_expr() for block, rank in compressed if rank < matching_bound(block)
        for f in block_minors(block, rank+1, ring, identity)
    }

    return blocks, compressed, arrows, W, variables, equations


def check_moving_family():
    source, target, _, ranks = NONRIGID_SCHUR_PROFILE
    blocks, compressed, arrows, W, variables, equations = chart(NONRIGID_SCHUR_PROFILE)
    U, V, _ = arrows
    c, d, e, f, h = U[4, 4], V[3, 3], U[3, 3], V[4, 4], V[2, 1]
    delta = U[1, 1]*U[2, 2] - U[1, 2]*U[2, 1]
    a = U[2, 1]*V[2, 2] - U[2, 2]*h
    b = h*V[1, 0] - V[2, 0]*V[1, 1]
    q = h*V[1, 2] - V[2, 2]*V[1, 1]
    assert dense(compressed[1][0]) == s.Matrix([[-e*f+c*d, f], [0, c]])
    assert dense(compressed[2][0]) == s.Matrix([
        [V[2, 0], V[2, 1], V[2, 2], 0],
        [-U[2, 0], -U[2, 1], -U[2, 2], 0],
        [-e*V[1, j]+d*U[1, j] for j in range(3)] + [e-d],
        [-e*f*V[1, j]+d*f*U[1, j] for j in range(3)] + [-d*f],
    ])
    assert dense(compressed[3][0]) == s.Matrix([
        [-V[2, 1], -V[2, 2], U[2, 1], U[2, 2], V[2, 0], 0, 0],
        [V[1, 1], V[1, 2], -U[1, 1], -U[1, 2], U[1, 0]-V[1, 0], U[1, 1], U[1, 2]],
        [0, 0, 0, 0, U[2, 0], U[2, 1], U[2, 2]],
        [d*V[1, 1], d*V[1, 2], -d*U[1, 1], -d*U[1, 2], -d*V[1, 0], 0, 0],
    ])

    assert len(equations) == 25
    for generator in (c*(e*f-c*d), d*delta**2, q):
        assert s.expand(generator) in equations or s.expand(-generator) in equations

    reduced_c = {s.expand(value) for equation in equations
                 if (value := equation.xreplace({d: s.S.Zero, f: s.S.Zero}))}
    assert reduced_c in ({s.expand(q)}, {s.expand(-q)})
    mixed_minor = s.Matrix.vstack(V[1, :3], V[2, :3], s.Matrix([[0, U[2, 1], U[2, 2]]])).det()
    reduced_ab = {s.expand(value) for equation in equations
                  if (value := equation.xreplace({c: s.S.Zero, d: s.S.Zero}))}
    assert {s.expand(q), s.expand(e**2*f*(mixed_minor - U[2, 0]*q))} <= (
        reduced_ab | {-value for value in reduced_ab}
    )
    assert len(reduced_ab) == 2

    common = {c: s.S.Zero, d: s.S.Zero, V[1, 2]: V[2, 2]*V[1, 1]/h}
    reduced = {value for equation in equations if (value := s.factor(equation.xreplace(common)))}
    remaining = s.factor(e**2*f*a*b/h)
    assert reduced in ({remaining}, {-remaining})
    branch_a = {**common, U[2, 2]: U[2, 1]*V[2, 2]/h}
    branch_b = {**common, V[1, 0]: V[2, 0]*V[1, 1]/h}
    intersection = {**branch_a, **branch_b}

    p, v_ratio = s.symbols("p v_ratio")
    domain = s.QQ.frac_field(*variables, p, v_ratio)
    def rank(matrix, substitutions):
        return DomainMatrix.from_Matrix(matrix.xreplace(substitutions)).convert_to(domain).rank()

    matrices = [dense(block) for block in blocks]
    endomorphisms = tuple(graded_endomorphism_equations(source, target, W))
    assert tuple(q for q, _ in endomorphisms) == (1, 5, 6, 11, 3, 2)
    for substitutions, expected in (
        (branch_a, (1, 5, 6, 11, 3, 2)),
        (branch_b, (1, 5, 6, 11, 3, 2)),
        (intersection, (1, 5, 6, 10, 3, 2)),
    ):
        assert tuple(rank(matrix, substitutions) for matrix in matrices) == ranks
        assert tuple(rank(s.Matrix(rows), substitutions) for _, rows in endomorphisms) == expected
        assert s.cancel((e*f*h*delta).xreplace(substitutions)) != 0

    branch_c = {d: s.S.Zero, f: s.S.Zero, V[1, 2]: V[2, 2]*V[1, 1]/h}
    assert tuple(rank(matrix, branch_c) for matrix in matrices) == ranks
    assert tuple(rank(s.Matrix(rows), branch_c) for _, rows in endomorphisms) == (1, 4, 6, 11, 3, 2)

    # The charts using a nonzero bottom row are dense in the corresponding
    # rank-one matrix varieties. The zero U bottom row is a separate case.
    rank_one_u = {U[1, j]: p*U[2, j] for j in range(3)}
    zero_u = {U[2, j]: s.S.Zero for j in range(3)}
    rank_one_v_tail = {V[1, j]: v_ratio*V[2, j] for j in (1, 2)}
    rank_one_v = {**rank_one_v_tail, V[1, 0]: v_ratio*V[2, 0]}
    for substitutions, expected in (
        ({**rank_one_u, **rank_one_v_tail, e: 0, c: 0}, (1, 4, 6, 11, 3, 2)),
        ({**rank_one_u, **rank_one_v, c: 0}, (1, 4, 6, 10, 3, 2)),
        ({**rank_one_u, **rank_one_v, c: e*f/d}, (1, 5, 6, 10, 3, 2)),
        ({**zero_u, **rank_one_v_tail, c: 0}, (1, 4, 6, 10, 3, 2)),
        ({**zero_u, **rank_one_v_tail, c: e*f/d}, (1, 5, 6, 10, 3, 2)),
    ):
        assert all(s.cancel(g.xreplace(substitutions)) == 0 for g in equations)
        assert tuple(rank(s.Matrix(rows), substitutions) for _, rows in endomorphisms) == expected

    u, v, w = s.symbols("u v w")
    determinant = (u*U + v*V + w*W).det(method="domain-ge")
    ratio_a = (U[2, 1]/h).xreplace(branch_a)
    determinant_scale = e*f*(U[1, 1]*V[2, 2] - U[1, 2]*h)
    assert s.cancel(determinant.xreplace(branch_a) -
                    determinant_scale*u**2*v*w*(ratio_a*u+v)) == 0
    assert s.cancel(determinant.xreplace(intersection) - determinant.xreplace(branch_a)) == 0
    assert ratio_a.free_symbols and determinant_scale != 0
    assert determinant.xreplace(branch_c) != 0
    lambda_coefficient = U[2, 2]*V[1, 1] - U[2, 1]*V[1, 2] + U[1, 1]*V[2, 2] - U[1, 2]*h
    assert s.expand(determinant -
                    w*(e*u+d*v)*(c*u+f*v)*(delta*u**2+lambda_coefficient*u*v-q*v**2)) == 0
    parameter = s.Symbol("t")
    family = dict.fromkeys(variables, s.S.Zero)
    family.update({U[1, 1]: parameter, U[1, 2]: 1, U[2, 0]: -1, U[2, 2]: 1,
                   e: 1, h: -1, f: 1})
    assert all(s.cancel(g.xreplace(family) - family[z]) == 0 for z, g in branch_b.items())
    assert (e*f*h*delta).xreplace(family) == -parameter
    print("two 12-dimensional moving-determinant branches; all complementary cases are non-Schur")


def check_companion():
    source, target, _, ranks = NON_SCHUR_COMPANION_PROFILE
    blocks, compressed, arrows, W, variables, equations = chart(NON_SCHUR_COMPANION_PROFILE)
    U, V, _ = arrows
    c, d, e, f = U[4, 4], V[3, 3], U[3, 3], V[4, 4]
    assert tuple(rank for _, rank in compressed) == (1, 1, 2, 3, 2, 0)
    assert s.expand(dense(compressed[1][0]).det() - c*(c*d-e*f)) == 0
    assert dense(compressed[4][0]) == V.extract([1, 2], [1, 2])

    p, q = s.symbols("p q")
    domain = s.QQ.frac_field(*variables, p, q)
    def rank(matrix, substitutions):
        return DomainMatrix.from_Matrix(matrix.xreplace(substitutions)).convert_to(domain).rank()

    proportional = {U[2, j]: p*V[2, j] for j in range(3)}
    zero_u = {U[2, j]: s.S.Zero for j in range(3)}
    forced_top = {U[1, j]: (e*V[1, j]+q*V[2, j])/d for j in range(3)}
    proportional_top = {U[1, j]: q*V[2, j] for j in range(3)}
    matrices = [dense(block) for block in blocks]
    endomorphisms = tuple(graded_endomorphism_equations(source, target, W))
    assert tuple(required for required, _ in endomorphisms) == (1, 5, 6, 11, 3, 2)
    for substitutions, expected in (
        ({**zero_u, **forced_top, c: 0}, (1, 4, 6, 9, 3, 2)),
        ({**zero_u, **forced_top, c: e*f/d}, (1, 4, 5, 9, 3, 2)),
        ({**proportional, **proportional_top, e: 0, c: 0}, (1, 4, 5, 9, 3, 2)),
        ({**zero_u, e: 0, c: 0}, (1, 4, 6, 10, 3, 2)),
        ({**proportional, f: 0, d: 0}, (1, 5, 6, 10, 3, 2)),
    ):
        assert all(s.cancel(g.xreplace(substitutions)) == 0 for g in equations)
        assert tuple(rank(matrix, substitutions) for matrix in matrices) == ranks
        assert tuple(rank(s.Matrix(rows), substitutions) for _, rows in endomorphisms) == expected
    print("companion stratum: all five cases are non-Schur")


def check_moving_quartic():
    _, _, (U, V, _), W, variables, equations = chart(MOVING_QUARTIC_PROFILE)
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 4): 1}
    a, b, c, d = U[0, 0], V[0, 0], U[1, 1], V[1, 1]
    P, Q = (M.extract([3, 4], [2, 3]) for M in (U, V))
    mixed = V.extract([2, 3, 4], [2, 3]).row_join(U.extract([2, 3, 4], [3]))
    u, v, w, t = s.symbols("u v w t")
    determinant = (u*U + v*V + w*W).det(method="domain-ge")
    assert s.expand(determinant - w*(a*u+b*v)*(c*u+d*v)*(u*P+v*Q).det()) == 0
    assert {b, a**2*d} <= equations | {-g for g in equations}

    base = {b: 0, d: 0}
    reduced = {s.expand(g.xreplace(base)) for g in equations} - {0}
    product = s.expand(c*P.det()*mixed.det())
    assert reduced in ({product}, {-product})
    assert len(P.free_symbols) == 4 and len(mixed.free_symbols) == 9
    assert not ({a, b, c, d} & (P.free_symbols | mixed.free_symbols))

    for bottom, defining, expected in (
        (0, P.det(), u**2*v*w*(u+t*v)),
        (1, mixed.det(), u**2*w*(u+t*v)*(u+v)),
    ):
        point = dict.fromkeys(variables, 0)
        point.update({a: 1, c: 1, U[3, 2]: 1, U[4, 3]: bottom, V[3, 2]: t, V[4, 3]: 1})
        assert defining.xreplace(point) == 0
        assert s.expand(determinant.xreplace(point) - expected) == 0
    print("quartic stratum: two determinantal components with moving projective determinants")


def check_free_linear_factor():
    linear_profile = (*MOVING_QUARTIC_PROFILE[:3], (0, 4, 6, 5, 2, 1))
    second_profile = (*MOVING_QUARTIC_PROFILE[:3], (0, 4, 6, 5, 3, 0))
    _, compressed, (U, V, _), W, _, equations = chart(linear_profile)
    a, b, c, d = U[0, 0], V[0, 0], U[1, 1], V[1, 1]
    assert dense(compressed[5][0]) == s.Matrix([[b]])
    assert dense(compressed[4][0]) == s.Matrix([[b, -a, a], [b*d, -a*d, 0]])
    assert dense(compressed[4][0]).extract([0, 1], [0, 2]).det() == -a*b*d
    assert {a*b*d, a**2*d} <= equations | {-g for g in equations}
    assert all(a not in g.xreplace({d: 0}).free_symbols for g in equations)

    u, v, w = s.symbols("u v w")
    P, Q = (M.extract([3, 4], [2, 3]) for M in (U, V))
    determinant = (u*U + v*V + w*W).det(method="domain-ge")
    assert s.expand(determinant.xreplace({d: 0}) - w*c*u*(a*u+b*v)*(u*P+v*Q).det()) == 0
    print("linear factor stratum: at d=0 the free coefficient a moves the determinant")

    parameter = s.Symbol("ell")
    for profile, leading, other in (
        (linear_profile, a, b),
        (second_profile, b, a),
    ):
        _, _, _, _, _, upper_minors = chart(profile)
        v_tail = V.extract([2, 3, 4], [2, 3])
        assert all(
            s.expand(c*(a*d-c*b)*v_tail.extract([i, j], [0, 1]).det())
            in upper_minors | {-g for g in upper_minors}
            for i, j in ((0, 1), (0, 2), (1, 2))
        )
        branch = {leading: 0, **{V[i, 3]: 0 for i in (2, 3, 4)},
                  **{V[i, 2]: d/c*U[i, 2]+parameter*U[i, 3] for i in (2, 3, 4)}}
        assert all(s.cancel(g.xreplace(branch)) == 0 for g in upper_minors)
        factor = v if leading == a else u
        assert s.cancel(determinant.xreplace(branch) -
                        w*other*factor*u*(c*u+d*v)**2*P.det()/c) == 0
    print("both strata: invertible P and nonzero d force a moving squared linear factor")


def check_singular_quartic_tails():
    for k, ranks in enumerate(((0, 4, 6, 5, 2, 1), (0, 4, 6, 5, 3, 0))):
        profile = (*MOVING_QUARTIC_PROFILE[:3], ranks)
        _, _, (U, V, _), W, _, equations = chart(profile)
        c = U[1, 1]
        x, y = U[2, 2], U[2, 3]
        R = V.extract([2, 3, 4], [2, 3])
        Q = R[1:, :]
        m, n = Q[1, 0], Q[1, 1]
        base = {U[0, 0]: k, V[0, 0]: 1-k, V[1, 1]: 1,
                U[4, 2]: 0, U[4, 3]: 0}
        endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))

        def schur_ranks(substitutions):
            return tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(substitutions)).rank()
                         for _, rows in endomorphisms)

        zero = {**base, c: 0, U[3, 2]: 0, U[3, 3]: 0}
        assert schur_ranks(zero)[3] == 10
        first = {**base, U[3, 2]: 1, U[3, 3]: 0}
        second = {**base, U[3, 2]: 0, U[3, 3]: 1}
        assert schur_ranks({**second, c: 1, **{V[i, 3]: 0 for i in (2, 3, 4)}})[3] == 10
        if k == 0:
            assert schur_ranks({**first, c: 0, n: 0})[1] == 4

        rank_one = [R.extract([i, j], [0, 1]).det() for i, j in ((0, 1), (0, 2), (1, 2))]
        inv = s.Symbol("inv")
        for substitutions, invert, generators in (
            (first, c*n, [y, *rank_one]),
            (second, c*m, [x*(c-1), x*n, *rank_one]),
            ({**first, c: 0}, 1, [y*n]),
            ({**second, c: 0}, 1, [x*m, x*n, y*Q.det()-rank_one[1]]),
        ):
            actual = [g.xreplace(substitutions) for g in equations] + [inv*invert-1]
            expected = [*generators, inv*invert-1]
            variables = sorted(set().union(*(s.sympify(g).free_symbols for g in actual + expected)), key=str)
            assert s.groebner(actual, *variables) == s.groebner(expected, *variables)
    print("singular tails: four localized ideals and the Schur obstructions verified")


def check_fixed_quartic_tail():
    profile = (*MOVING_QUARTIC_PROFILE[:3], (0, 4, 6, 5, 3, 0))
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    branch = {U[0, 0]: 1, V[0, 0]: 0, U[1, 1]: 0, V[1, 1]: 1,
              U[3, 2]: 1, U[3, 3]: 0, U[4, 2]: 0, U[4, 3]: 0, V[4, 3]: 0}
    assert all(g.xreplace(branch) == 0 for g in equations)
    net = [M.xreplace(branch) for M in (U, V, W)]
    assert len(set().union(*(M.free_symbols for M in net))) == 7
    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(branch)).rank()
                 for block in blocks) == profile[3]
    assert second_differential_rank(net) == 22
    print("fixed quartic tail: generic second differential rank 22, below the required 26")


def second_differential_rank(net):
    first = first_coefficients()
    first_net = [s.SparseMatrix(5, 5, {(i, j): c for i, j, c in group}) for group in first]
    tensor = sum((s.kronecker_product(M, N) for M, N in zip(first_net, net)), s.zeros(25))
    matrix = DomainMatrix.from_Matrix(tensor)
    left = matrix.transpose().nullspace().to_list()
    right = matrix.nullspace().to_list()
    assert len(left) == len(right) == 7

    rows = [
        [sum((coefficient * l[5*i+r] * h[5*j+c] for i, j, coefficient in support),
             matrix.domain.zero)
         for support in first for r, c in product(range(5), repeat=2)]
        for l, h in product(left, right)
    ]
    return DomainMatrix.from_list(rows, matrix.domain).rank()


def check_non_schur_quartic():
    profile = NON_SCHUR_QUARTIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:2, :2], V[:2, :2]
    A, B, C, D = X[0, :], X[1, :], Y[0, :], Y[1, :]
    x, y, a, b, c, d = U[2, 2], V[2, 2], U[3, 3], V[3, 3], U[4, 3], V[4, 3]
    assert W.todok() == {(0, 2): 1, (2, 3): 1, (3, 4): 1}

    def pair(P, Q):
        return s.Matrix.vstack(P, Q).det()

    delta = X.det()
    necessary = [c*(x*d-c*y), c*(x*b-a*y), a*d*(y-x)+c*y*(a-b),
                 y*delta**2, (x-y)*pair(B, D)]
    for t in (b, d):
        necessary.extend([y*t*pair(B, D),
                          x*t*(y*delta-x*pair(C, B)),
                          x*t*(y*pair(A, D)-x*Y.det())])
    assert {s.expand(g) for g in necessary} <= equations | {-g for g in equations}
    u, v, w = s.symbols("u v w")
    assert s.expand((u*U+v*V+w*W).det(method="domain-ge") +
                    w*(x*u+y*v)*(c*u+d*v)*(u*X+v*Y).det()) == 0

    ell, h = s.symbols("ell h")
    def assign(row, values):
        return dict(zip(row, values))

    zero_b = assign(B, s.zeros(1, 2))
    rank_one_bd = assign(B, ell*D)
    linked_c = assign(C, y/x*A+ell*D)
    cases = (
        ({y: 0, b: 0, d: 0, **rank_one_bd}, (2, 5, 5, 8, 3, 3)),
        ({y: 0, c: 0, a: 0, **rank_one_bd, **assign(C, h*D)}, (2, 5, 5, 8, 3, 3)),
        ({x: 0, c: 0, a: 0, **zero_b}, (2, 4, 5, 8, 3, 3)),
        ({x: 0, c: 0, a: 0, **assign(A, ell*B), **assign(D, h*B)}, (2, 4, 4, 8, 3, 3)),
        ({**zero_b, **linked_c, b: a*y/x, d: c*y/x}, (2, 4, 4, 8, 3, 3)),
        ({**zero_b, **linked_c, c: 0, a: 0}, (2, 4, 5, 8, 3, 3)),
        ({**zero_b, **assign(C, A+ell*D), c: 0, y: x}, (2, 4, 5, 9, 3, 3)),
    )
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(required for required, _ in endomorphisms) == (2, 5, 5, 10, 3, 3)
    for substitutions, expected in cases:
        actual = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(substitutions)).rank()
                       for _, rows in endomorphisms)
        assert actual == expected
    print("quartic layout: all seven cases fail the Schur rank condition")


def check_moving_pencil_quartic():
    profile = MOVING_PENCIL_QUARTIC_PROFILE
    _, _, (U, V, _), W, variables, equations = chart(profile)
    P, Q = U[2:4, 2:4], V[2:4, 2:4]
    A, B = U[1, :2], V[1, :2]
    c, d = U[4, 4], V[4, 4]
    delta, epsilon = P.det(), Q.det()

    def bracket(l, r):
        return s.Matrix.vstack(l, r).det()

    row_relation = bracket(P[1, :], Q[1, :])
    mixed = bracket(P[0, :], Q[1, :])
    numerator = Q[0, 0]*P[1, 1]-P[0, 1]*Q[1, 0]
    necessary = [d*row_relation, c*row_relation, A[1]**2*epsilon, A[0]*B[1]*epsilon,
                 c*(d*delta+c*bracket(P[1, :], Q[0, :])),
                 c*(d*mixed-c*epsilon),
                 d*delta*(P[0, 1]*Q[1, 1]-P[1, 1]*Q[0, 1])]
    necessary.extend(d*delta*(delta*B[j]-numerator*A[j]) for j in range(2))
    assert {s.expand(g) for g in necessary} <= equations | {-g for g in equations}

    u, v, w = s.symbols("u v w")
    assert W.todok() == {(0, 0): 1, (1, 2): 1, (2, 4): 1}
    assert s.expand((u*U+v*V+w*W).det(method="domain-ge") -
                    w*(A[1]*u+B[1]*v)*(c*u+d*v)*(u*P+v*Q).det()) == 0

    for substitutions, constraints, free in (
        ({d: 0}, [epsilon], set(A) | set(B)),
        ({c: 0}, [epsilon, delta, row_relation], set(A) | set(B)),
    ):
        ideal = s.groebner(constraints, *variables)
        reduced = [ideal.reduce(s.expand(g.xreplace(substitutions)))[1] for g in equations]
        assert all(not (g.free_symbols & free) for g in reduced)
        if d not in substitutions:
            assert not any(reduced)

    k, ell, m = s.symbols("k ell m")
    zero_a = dict.fromkeys(A, 0)
    for sub in (
        {**zero_a, c: 0, **dict(zip(P, s.Matrix.vstack(ell*Q[1, :], m*Q[1, :])))},
        {**zero_a, c: 0, **dict.fromkeys(P[1, :], 0)},
        {**zero_a, **dict.fromkeys(P[1, :], 0), **dict(zip(P[0, :], c/d*Q[0, :]+ell*Q[1, :]))},
    ):
        assert all(s.cancel(g.xreplace(sub)) == 0 for g in equations)

    triangular = {**dict(zip(Q, P*s.Matrix([[k, 0], [ell, m]]))), **dict(zip(B, k*A))}
    reduced = [g.xreplace(triangular) for g in equations]
    r, t = P[1, 0], P[1, 1]
    for sub, expected in (
        ({k: 0, ell: m*r/t}, [c*d*delta, m*c*d*delta]),
        ({m: 0, ell: -k*r/t}, [c*(k*c-d)*delta]),
        ({t: 0, k: 0}, [P[0, 1]*r*c*(m*c-d)]),
        ({t: 0, m: 0}, [P[0, 1]*r*c*d, k*P[0, 1]*r*c*d]),
    ):
        actual = {s.cancel(g.xreplace(sub)) for g in reduced} - {0}
        wanted = set(map(s.expand, expected))
        assert actual <= wanted | {-g for g in wanted}
        assert wanted <= actual | {-g for g in actual}
    print("quartic pencil stratum: every branch admits a moving determinant")


def check_moving_pencil_companion():
    profile = MOVING_PENCIL_COMPANION_PROFILE
    _, _, (U, V, _), W, variables, equations = chart(profile)
    P, Q = U[2:4, 2:4], V[2:4, 2:4]
    A, B = U[1, :2], V[1, :2]
    c, d = U[4, 4], V[4, 4]
    p, q, r, t = tuple(P)
    e, f, g, h = tuple(Q)
    delta, epsilon, J, L = P.det(), Q.det(), p*h-r*f, e*t-q*g
    base = {d: 0}
    assert all(c not in poly.free_symbols for poly in equations)
    reduced = {s.expand(poly.xreplace(base)) for poly in equations} - {0}
    necessary = [A[1]**2*epsilon, A[0]*B[1]*epsilon, t*(delta-L)]
    for z in (r, t):
        necessary.append(z*(q*h-t*f))
        necessary.extend(z*(delta*B[j]-L*A[j]) for j in range(2))
        necessary.extend(z*(J*B[j]-epsilon*A[j]) for j in range(2))
    assert {s.expand(poly) for poly in necessary} <= reduced | {-poly for poly in reduced}

    u, v, w = s.symbols("u v w")
    assert s.expand((u*U+v*V+w*W).det(method="domain-ge") -
                    w*(A[1]*u+B[1]*v)*(c*u+d*v)*(u*P+v*Q).det()) == 0
    zero_a, zero_b = dict.fromkeys(A, 0), dict.fromkeys(B, 0)
    zero_tail = {**base, r: 0, t: 0}
    assert all(poly.xreplace({**zero_tail, **zero_a}) == 0 for poly in equations)
    ideal = s.groebner([epsilon], *variables)
    assert all(ideal.reduce(s.expand(poly.xreplace(zero_tail)))[1] == 0 for poly in equations)

    ell, k = s.symbols("ell k")
    branches = (
        ({**base, **dict(zip(B, A)), **dict(zip(Q, P*s.Matrix([[1, 0], [ell, 0]])))},
         (1, 4, 7, 8, 5, 1)),
        ({**base, t: 0, h: 0, g: 0, **zero_b}, (1, 3, 7, 7, 5, 1)),
        ({**base, t: 0, h: 0, f: 0, **dict(zip(B, g/r*A))}, (1, 4, 6, 7, 5, 1)),
        ({**base, t: 0, q: 0, **zero_b, e: k*f, g: k*h}, (1, 3, 7, 8, 5, 1)),
        ({**base, t: 0, q: 0, **zero_a, f: p*h/r}, (1, 4, 8, 8, 5, 1)),
    )
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(required for required, _ in endomorphisms) == (1, 4, 8, 9, 5, 1)
    for sub, expected in branches:
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations)
        assert tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                     for _, rows in endomorphisms) == expected
    print("quartic pencil companion: moving determinant or failure of the Schur condition")


def check_moving_cubic():
    _, _, (U, V, _), W, variables, equations = chart(MOVING_CUBIC_PROFILE)
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    P, Q = X[1:, :], Y[1:, :]
    a, b, c, d = U[0, 0], V[0, 0], U[4, 3], V[4, 3]
    F = a*X[:, 1].row_join(Y).det() + b*X.row_join(Y[:, 1]).det()
    pairs = ((0, 1), (0, 2), (1, 2))
    minors_y = [Y.extract(rows, [0, 1]).det() for rows in pairs]
    minors_x = [X.extract(rows, [0, 1]).det() for rows in pairs]
    tail = s.Matrix.vstack(P, Q)
    necessary = (
        [a*a*g for g in minors_y] + [a*b*g for g in minors_y]
        + [P.det()*F] + [d*g*F for g in minors_x]
        + [(c-d)*tail.extract(rows, [0, 1]).det() for rows in product(range(4), repeat=2)
           if rows[0] < rows[1]]
    )
    expected = {s.expand(g) for g in necessary}
    assert equations <= expected | {-g for g in expected}
    assert expected <= equations | {-g for g in equations}

    u, v, w, t = s.symbols("u v w t")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(a*u+b*v)*(u*P+v*Q).det()) == 0
    assert W.todok() == {(0, 1): 1, (1, 3): 1, (4, 4): 1}

    identity = s.eye(2)
    varying = (
        ({a: 1, b: 0}, identity, s.diag(t, 0), u**2*w**2*(u+t*v)),
        ({a: 0, b: 1}, s.diag(1, 0), s.diag(t, 1), v**2*w**2*(u+t*v)),
        ({a: 0, b: 1}, identity, s.diag(1, t), v*w**2*(u+v)*(u+t*v)),
    )
    for head, lower_x, lower_y, expected_det in varying:
        point = dict.fromkeys(variables, 0)
        point.update({**head, **dict(zip(P, lower_x)), **dict(zip(Q, lower_y))})
        assert all(s.expand(g.xreplace(point)) == 0 for g in equations)
        assert s.expand(determinant.xreplace(point)-expected_det) == 0
    print("cubic layout: exact upper rank equations and moving determinant families verified")


def check_parallel_tail_cubic():
    profile = PARALLEL_TAIL_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    X, Y = U[1:3, 1], V[1:3, 1]
    P, Q = U[3:5, 2:4], V[3:5, 2:4]
    S, R, H, T = P[0, :], P[1, :], Q[0, :], Q[1, :]
    K = X.row_join(Y).det()

    def rotate(vector):
        return s.Matrix([-vector[1], vector[0]])

    necessary = [(a-b)*K, s.Matrix.vstack(R, T).det(),
                 s.Matrix.vstack(S-H, R).det(), s.Matrix.vstack(S-H, T).det()]
    for coordinate in R:
        necessary.extend([coordinate*(T.dot(X)-R.dot(Y)), coordinate*(H.dot(X)-S.dot(Y))])
    for row in (H, T):
        necessary.extend(X*(a*row.dot(Y)-b*row.dot(X)) + b*K*rotate(row))
    assert {s.expand(g) for g in necessary} <= equations | {-g for g in equations}

    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant - w**2*(a*u+b*v)*(u*R+v*T).dot(u*X+v*Y)) == 0

    def assign(values, expressions):
        return dict(zip(values, expressions))

    k, ell, m = s.symbols("k ell m")
    zero_r = dict.fromkeys(R, 0)
    zero_p = dict.fromkeys(P, 0)
    zero_q = dict.fromkeys(Q, 0)
    reduced = {s.expand(g.xreplace({**zero_r, **assign(H, S+ell*T)}))
               for g in equations}
    assert {s.expand(z*S.dot(X-Y)) for z in T} <= reduced | {-g for g in reduced}

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(required for required, _ in endomorphisms) == (1, 4, 7, 8, 4, 1)
    for sub, expected in (
        ({b: a, **assign(S, m*rotate(Y)), **assign(R, k*rotate(Y)), **zero_q},
         (1, 4, 6, 7, 4, 1)),
        ({b: a, **assign(Y, X), **zero_r, **assign(H, S+ell*T)},
         (1, 4, 7, 8, 3, 1)),
        ({b: a, **zero_p, **assign(T, k*rotate(X)), **assign(H, ell*rotate(X))},
         (1, 4, 6, 7, 4, 1)),
    ):
        assert all(s.cancel(g.xreplace(sub)) == 0 for g in equations)
        assert tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                     for _, rows in endomorphisms) == expected

    alpha = R.dot(X)
    projected_h = S - S.dot(X)/alpha*R
    for sub in (
        ({b: a*k, **assign(Y, k*X), **assign(T, k*R), **assign(H, S+(k-1)*S.dot(X)/alpha*R)}),
        ({**dict.fromkeys(Y, 0), **dict.fromkeys(T, 0), **assign(H, projected_h)}),
        ({b: a*k, **zero_r, **assign(Y, k*X), **assign(S, m*rotate(X)),
          **assign(H, m*rotate(X).T+ell*T)}),
        ({**dict.fromkeys(X, 0), **zero_r, **assign(S, m*rotate(Y)),
          **assign(H, m*rotate(Y).T+ell*T)}),
    ):
        assert all(s.cancel(g.xreplace(sub)) == 0 for g in equations)
    print("parallel cubic tails: four moving cases and three non-Schur cases verified")


def assert_localized_implications(equations, sub, invert, conclusions):
    inv, witness = s.symbols("inv witness")
    polys = [s.expand(s.sympify(g).xreplace(sub)) for g in equations] + [inv*invert-1]
    for conclusion in conclusions:
        extended = [*polys, witness*conclusion-1]
        variables = sorted(set().union(*(s.sympify(g).free_symbols for g in extended)), key=str)
        assert s.groebner(extended, *variables).exprs == [1], (sub, conclusion)



def check_double_rank_two_cubic():
    profile = DOUBLE_RANK_TWO_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:2, 0], V[:2, 0]
    P, Q = U[2:4, 1:3], V[2:4, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    p, q, r, t = tuple(P)
    e, f, g, j = tuple(Q)
    k, h = s.symbols("k h")

    def pair(keys, values):
        return dict(zip(keys, values))

    independent = pair([*X, *Y], [1, 0, 0, 1])
    proportional = pair([*X, *Y], [1, 0, h, 0])
    zero_x = pair([*X, *Y], [0, 0, 1, 0])
    zero_a = pair([*A, *B], [0, 0, 1, 0])
    nonzero_a = pair([*A, *B], [1, 0, k, 0])
    v_sub = {e: k*p, f: k*q}
    zero_b = pair([*A, *B], [1, 0, 0, 0])
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 3): 1, (3, 4): 1}
    normalized = {A.col_join(B).det()} | {
        a*g for a in A for g in P.T*B.T-Q.T*A.T
    }
    assert set(map(s.expand, normalized)) <= equations | {-g for g in equations}

    # First force e=k*p and f=k*q when A is normalized to (1,0).
    assert_localized_implications(equations, nonzero_a, 1, [e-k*p, f-k*q])
    a_branch = {**nonzero_a, **v_sub}
    for invert in (p, q):
        assert_localized_implications(equations, {**independent, **a_branch}, invert, [k, g, j, P.det()])
    assert_localized_implications(equations, {**proportional, **a_branch}, p*k, [h-k, g-k*r, p*(t-j)-q*(r-g)])
    assert_localized_implications(equations, {**proportional, **zero_b, e: 0, f: 0}, p,
          [(h-1)*g, p*(t-j)-q*(r-g)])
    assert_localized_implications(equations, {**zero_x, **a_branch}, p, [k, g, p*(t-j)-q*r])
    assert_localized_implications(equations, {**independent, **zero_a}, 1, [e, g, q])
    assert_localized_implications(equations, {**independent, **zero_a, e: 0, g: 0, q: 0}, p, [t, f, j])
    assert_localized_implications(equations, {**independent, **zero_a, e: 0, g: 0, q: 0, p: 0}, f, [r, t])
    assert_localized_implications(equations, {**zero_x, **zero_a}, e, [p, q, r, e*(j-t)-f*g])
    assert_localized_implications(equations, {**proportional, **zero_a}, p, [e-h*p, f-h*q, g-h*r, p*(t-j)-(1-h)*q*r])
    assert_localized_implications(equations, {**proportional, **zero_a, p: 0}, e, [q])

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(required for required, _ in endomorphisms)
    assert required == (4, 8, 9, 4)
    for sub in (
        {**pair([*X, *Y], [1, 0, 1, 0]), **zero_b, e: 0, f: 0, j: t-q*(r-g)/p},
        {**zero_x, **zero_b, e: 0, f: 0, g: 0, j: t-q*r/p},
        {**independent, **zero_a, q: 0, e: 0, g: 0, t: 0, f: 0, j: 0},
        {**independent, **zero_a, **dict.fromkeys(P, 0), e: 0, g: 0},
        {**zero_x, **zero_a, p: 0, q: 0, r: 0, j: t+f*g/e},
        {**proportional, **zero_a, e: h*p, f: h*q, g: h*r, j: t-(1-h)*q*r/p},
        {**proportional, **zero_a, p: 0, q: 0},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required)), (sub, ranks)

    u, v, w, ell = s.symbols("u v w ell")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*((u*A+v*B)*(u*P+v*Q)*(u*X+v*Y))[0]) == 0
    for sub, expected in (
        ({**independent, **zero_b, **dict.fromkeys(Q, 0), r: ell*p, t: ell*q},
         u**2*w**2*(p*u+q*v)),
        ({**pair([*X, *Y], [1, 0, k, 0]), **a_branch, g: k*r, j: t-(1-k)*q*r/p},
         p*w**2*(u+k*v)**3),
        ({**proportional, **zero_b, e: 0, f: 0, g: 0, j: t-q*r/p},
         p*u**2*w**2*(u+h*v)),
    ):
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations), sub
        assert s.cancel(determinant.xreplace(sub)-expected) == 0
    print("rank-two cubic chart: localized branch implications and rigidity exclusions verified")


def check_mixed_rank_cubic():
    profile = MIXED_RANK_CUBIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:2, 0], V[:2, 0]
    a, b, c, d = (*X, *Y)
    P, Q = U[2:4, 1:3], V[2:4, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    p, q, r, t = tuple(P)
    e, f, g, j = tuple(Q)
    k, h = s.symbols("k h")
    head_det = X.row_join(Y).det()
    assert W.todok() == {(0, 1): 1, (2, 3): 1, (3, 4): 1}
    assert A.col_join(B).det() in equations | {-poly for poly in equations}
    zero_a = dict(zip([*A, *B], (0, 0, 1, 0)))
    zero_b = dict(zip([*A, *B], (1, 0, 0, 0)))
    nonzero_a = dict(zip([*A, *B], (1, 0, k, 0)))
    proportional = {c: h*a, d: h*b}

    for sub, invert, conclusions in (
        (nonzero_a, 1, [e-k*p, f-k*q]),
        (zero_b, 1, [e, f]),
        ({**nonzero_a, e: k*p, f: k*q}, k*q*b, [head_det, j-k*t, q*(g-r)-(k-1)*p*t]),
        ({**nonzero_a, e: k*p, f: k*q, b: 0}, k*q*d, [j-k*t, q*(g-r)-(k-1)*p*t]),
        ({**nonzero_a, e: k*p, f: k*q, b: 0}, a*k*q*d, [P.det()]),
        (zero_a, b*f, [head_det]),
        ({**zero_a, b: 0}, a*d*f, [Q.det()]),
        ({**zero_a, b: 0, g: e*j/f}, d*f*q, [f*r-p*j, f*t-q*j]),
        ({**zero_a, b: 0, q: 0}, d*f*p, [t]),
    ):
        branch_equations = [s.cancel(poly.xreplace(sub)) for poly in equations]
        assert_localized_implications(
            [poly.as_numer_denom()[0] for poly in branch_equations], {}, invert, conclusions,
        )

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(required for required, _ in endomorphisms)
    assert required == (4, 8, 10, 5, 1)
    head_rank_one = {**nonzero_a, **proportional, e: k*p, f: k*q, g: r+(k-1)*p*t/q, j: k*t}
    for sub in (
        head_rank_one,
        {**nonzero_a, b: 0, r: p*t/q, e: k*p, f: k*q, g: k*p*t/q, j: k*t},
        {**zero_a, **proportional},
        {**zero_a, a: 0, b: 0},
        {**zero_a, b: 0, g: e*j/f, r: p*j/f, t: q*j/f},
        {**zero_a, b: 0, q: 0, t: 0, g: e*j/f},
        {**zero_a, b: 0, p: 0, q: 0, g: e*j/f},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required)), (sub, ranks)

    base = {**zero_b, e: 0, f: 0}
    reduced = {poly.xreplace(base).expand() for poly in equations} - {0}
    obstruction = s.expand(b*j*head_det)
    assert reduced in ({obstruction}, {-obstruction})
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant - w**2*(b*u+d*v)*((u*A+v*B)*(u*P+v*Q))[1]) == 0
    for sub, coefficient in (
        ({**base, j: 0}, b*u+d*v),
        ({**base, **proportional}, b*(u+h*v)),
        ({**base, a: h*c, b: h*d}, d*(h*u+v)),
    ):
        assert all(poly.xreplace(sub).expand() == 0 for poly in equations)
        assert s.expand(determinant.xreplace(sub) - q*u**2*w**2*coefficient) == 0
    fixed = {**base, b: 0}
    assert all(poly.xreplace(fixed) == 0 for poly in equations)
    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                 for block in blocks) == profile[3]
    assert second_differential_rank([N.xreplace(fixed) for N in (U, V, W)]) == 21
    print("mixed cubic ranks: moving cases, Schur obstructions and differential rank 21 verified")


def check_reverse_mixed_cubic():
    first, second = REVERSE_MIXED_CUBIC_PROFILES
    _, _, (U, V, _), W, _, first_eq = chart(first)
    _, _, _, _, _, second_eq = chart(second)
    X, Y = U[:2, 0], V[:2, 0]
    P, Q = U[2:4, 1:3], V[2:4, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    p, q, r, t = tuple(P)
    e, f, g, j = tuple(Q)
    h, k, ell = s.symbols("h k ell")
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 3): 1}
    for equations in (first_eq, second_eq):
        assert A.col_join(B).det() in equations | {-poly for poly in equations}

    def pair(keys, values):
        return dict(zip(keys, values))

    independent = pair([*X, *Y], (1, 0, 0, 1))
    proportional = pair([*X, *Y], (1, 0, h, 0))
    zero_x = pair([*X, *Y], (0, 0, 1, 0))
    zero_a = pair([*A, *B], (0, 0, 0, 1))
    zero_b = pair([*A, *B], (0, 1, 0, 0))
    nonzero_a = pair([*A, *B], (0, 1, 0, k))
    assert_localized_implications(first_eq, nonzero_a, 1, [r, t, g, j])
    assert all(len(s.Poly(poly.xreplace(nonzero_a), k).monoms()) <= 1 for poly in second_eq)

    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(A[1]*u+B[1]*v)*(u*P[1, :]+v*Q[1, :]).dot(u*X+v*Y)) == 0

    def non_schur(sub):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))

    endomorphisms = tuple(graded_endomorphism_equations(*first[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (4, 8, 10, 5, 1)
    fixed = (
        {**independent, e: 0, g: 0, t: 0, j: 0},
        {**independent, e: 0, g: 0, t: 0, r: 0},
        {**zero_x, r: 0, t: 0},
    )
    for eqs, tail in ((first_eq, zero_a), (second_eq, zero_b)):
        for head, local, conclusions in (
            (independent, 1, [e, g, r*j, t*(p*t-q*r+r*f)]),
            ({**proportional, r: 0}, g, [t]),
            (proportional, r, [r*j-t*g, (h*r-g)*(p*t-q*r+r*f-t*e)]),
            ({**zero_x, r: 0}, g, [t]),
            (zero_x, r, [r*j-t*g, p*t-q*r+r*f-t*e]),
        ):
            assert_localized_implications(eqs, {**head, **tail}, local, conclusions)
        for head in fixed:
            non_schur({**head, **tail})
        for head in (
            {**independent, e: 0, g: 0, j: 0, f: q-p*t/r},
            {**independent, e: 0, g: 0, r: 0, p: 0},
            {**proportional, g: h*r, j: h*t},
            {**proportional, g: ell*r, j: ell*t, f: q+(e-p)*t/r},
            {**proportional, r: 0, t: 0},
            {**zero_x, g: ell*r, j: ell*t, f: q+(e-p)*t/r},
        ):
            assert all(s.cancel(poly.xreplace({**head, **tail})) == 0 for poly in eqs)

    for head, invert, conclusions in (
        (independent, 1, [e, g, t, r*j]),
        (proportional, r, [g-h*r, j-h*t, e-h*p, r*(f-q)+(1-h)*p*t]),
        ({**proportional, r: 0}, g, [t, (h-1)*p, (p-e)*j+g*(f-q)]),
        (zero_x, 1, [r]),
        ({**zero_x, r: 0}, g, [t]),
    ):
        assert_localized_implications(second_eq, {**head, **zero_a}, invert, conclusions)
    for head in (
        *fixed,
        {**proportional, e: h*p, f: q-(1-h)*p*t/r, g: h*r, j: h*t},
        {**proportional, r: 0, t: 0, p: 0, f: q+e*j/g},
        {**pair([*X, *Y], (1, 0, 1, 0)), r: 0, t: 0, f: q+(e-p)*j/g},
    ):
        non_schur({**head, **zero_a})
    print("reverse mixed cubic chart: both strata fail rigidity or Schur conditions")


def check_single_rank_cubic():
    profile = SINGLE_RANK_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:2, 0], V[:2, 0]
    P, Q = U[2:4, 1:3], V[2:4, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    p, q, r, t = tuple(P)
    e, f, g, j = tuple(Q)
    h, k, ell, u, v, w = s.symbols("h k ell u v w")
    assert W.todok() == {(0, 1): 1, (2, 3): 1}
    assert A.col_join(B).det() in equations | {-poly for poly in equations}
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(u*X[1]+v*Y[1])*(u*A[1]+v*B[1])*(u*t+v*j)) == 0

    head = [*X, *Y]
    tail = [*A, *B]
    independent = dict(zip(head, (0, 1, 1, h)))
    proportional = dict(zip(head, (0, 1, 0, h)))
    transverse = dict(zip(head, (1, 0, 0, 1)))
    zero_x = dict(zip(head, (0, 0, 0, 1)))
    zero_a = dict(zip(tail, (0, 0, 0, 1)))
    zero_b = dict(zip(tail, (0, 1, 0, 0)))
    nonzero_a = dict(zip(tail, (0, 1, 0, k)))
    assert all(len(s.Poly(poly.xreplace(nonzero_a), k).monoms()) <= 1 for poly in equations)

    def equal_ideals(sub, expected):
        actual = [poly.xreplace(sub) for poly in equations]
        variables = sorted(set().union(*(s.sympify(g).free_symbols for g in actual + expected)), key=str)
        assert s.groebner(actual, *variables) == s.groebner(expected, *variables)

    L = p*t-q*r+q*g-t*e
    M = p*j-r*f-Q.det()
    J = q*j-t*f
    for head_form in (proportional, zero_x):
        equal_ideals({**head_form, **zero_b}, [r*j-t*g])
        equal_ideals({**head_form, **zero_a}, [t*L, t*M, r*J, t*J])
    equal_ideals({**independent, **zero_b}, [f, j, t*g])
    equal_ideals({**independent, **zero_a}, [f, j, t*L])
    equal_ideals({**transverse, **zero_b}, [r*j-t*g, Q.det(), g*(r*f-t*e)])
    assert_localized_implications(equations, {**transverse, **zero_a}, 1,
                                  [t*L, t*J, r*J, Q.det()])

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (4, 9, 11, 7, 2)
    for sub in (
        {**zero_x, **zero_a, t: 0, r: 0},
        {**zero_x, **zero_a, t: 0, q: 0},
        {**transverse, **zero_a, t: 0, r: 0, e: f*g/j},
        {**transverse, **zero_a, t: 0, q: 0, e: f*g/j},
        {**transverse, **zero_a, j: 0, f: 0, e: p+q*(g-r)/t},
        {**transverse, **zero_b, g: 0, j: 0},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))

    for sub in (
        {**zero_x, **zero_b, g: r*j/t},
        {**zero_x, **zero_b, r: g*t/j},
        {**zero_x, **zero_a, f: q*j/t, e: p+q*(g-r)/t},
        {**transverse, **zero_b, r: t*g/j, e: f*g/j},
        {**transverse, **zero_a, p: q*r/t, e: q*g/t, f: q*j/t},
    ):
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations)
    print("single-rank cubic chart: all upper rank branches verified")


def check_proportional_quartic():
    profile = PROPORTIONAL_QUARTIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    P, Q = U[1:3, 1:3], V[1:3, 1:3]
    A, B, C, D = P[0, :], P[1, :], Q[0, :], Q[1, :]
    e, c, f, d = U[3, 3], U[4, 3], V[3, 3], V[4, 3]
    k, ell = s.symbols("k ell")
    delta = P.det()
    mu = s.Matrix.vstack(C, B).det()
    cross = s.Matrix.vstack(A, D).det()

    def assign(row, values):
        return dict(zip(row, values))

    base = {b: 0}
    assert set(map(s.expand, (b, c*s.Matrix.vstack(B, D).det(), d*s.Matrix.vstack(B, D).det()))) <= (
        equations | {-g for g in equations}
    )
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w*(a*u+b*v)*(c*u+d*v)*(u*P+v*Q).det()) == 0

    parallel = {**base, **assign(D, k*B)}
    zero_b = {**base, **dict.fromkeys(B, 0)}
    for sub, invert, conclusions in (
        (parallel, c, [c*mu-d*delta, e*mu-f*delta]),
        (parallel, a*c*d*delta*mu, [k]),
        ({**parallel, **dict.fromkeys(D, 0)}, a*c*d*delta*mu, [B[1]]),
        ({**parallel, c: 0}, d, [e*(delta-mu)]),
        ({**parallel, c: 0}, a*d*delta, [k*mu, B[1]*(C[1]-k*A[1]), k*B[0]*A[1]-B[1]*C[0]]),
        (zero_b, c, [d*cross-c*Q.det(), e*Q.det()-f*cross]),
        ({**zero_b, c: 0}, d, [e*(cross-Q.det())]),
    ):
        assert_localized_implications(equations, sub, invert, conclusions)

    zero_d = dict.fromkeys(D, 0)
    disjoint = {**base, B[1]: 0, **zero_d}
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (1, 4, 8, 9, 5, 1)
    for sub in (
        ({**disjoint, C[1]: d/c*A[1], f: d/c*e}),
        ({**parallel, c: 0, e: 0, **assign(C, k*A[1]/B[1]*B)}),
        ({**base, c: 0, e: 0, **dict.fromkeys(C, 0), **zero_d}),
        ({**disjoint, c: 0, C[1]: A[1]}),
        ({**zero_b, **assign(C, d/c*A+ell*D), f: d/c*e}),
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))

    for sub in (
        ({**parallel, d: 0, f: 0, **assign(C, ell*B)}),
        ({**parallel, c: 0, e: 0, **assign(A, ell*B)}),
        ({**disjoint, c: 0, e: 0}),
        ({**zero_b, c: 0, e: 0}),
    ):
        assert all(s.cancel(g.xreplace(sub)) == 0 for g in equations)
    fixed = {**zero_b, c: 0, **assign(C, A+ell*D)}
    assert all(s.cancel(g.xreplace(fixed)) == 0 for g in equations)
    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                 for block in blocks) == profile[3]
    assert second_differential_rank([N.xreplace(fixed) for N in (U, V, W)]) == 24
    print("proportional quartic rows: moving cases, Schur obstructions and differential rank 24 verified")


def check_proportional_companion():
    profile = PROPORTIONAL_COMPANION_PROFILE
    _, compressed, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    P, Q = U[1:3, 1:3], V[1:3, 1:3]
    A, B, C, D = P[0, :], P[1, :], Q[0, :], Q[1, :]
    e, c, f, d = U[3, 3], U[4, 3], V[3, 3], V[4, 3]
    k, h, ell = s.symbols("k h ell")
    delta, epsilon = P.det(), Q.det()
    mu = s.Matrix.vstack(C, B).det()
    cross = s.Matrix.vstack(A, D).det()

    def assign(row, values):
        return dict(zip(row, values))

    assert dense(compressed[-1][0]) == s.Matrix([[b]])
    assert compressed[-1][1] == 1
    assert {s.expand(poly) for poly in (a*b*epsilon, c*s.Matrix.vstack(B, D).det(),
                                       d*s.Matrix.vstack(B, D).det())} <= equations | {-g for g in equations}

    parallel = assign(D, k*B)
    zero_b = dict.fromkeys(B, 0)
    zero_d = dict.fromkeys(D, 0)
    for sub, invert, conclusions in (
        (parallel, c, [c*mu-d*delta, e*mu-f*delta]),
        ({**parallel, c: 0}, d, [e*(delta-mu)]),
    ):
        assert_localized_implications(equations, sub, invert, conclusions)
    assert_localized_implications(equations, {**parallel, a: 0}, b*d, [delta])
    assert_localized_implications(
        equations, {**parallel, k: 0, **zero_d}, a*b*d*delta*mu,
        [a*mu-b*delta, C[1], a*B[1]*C[0]-b*delta],
    )
    assert_localized_implications(
        equations, {**parallel, c: 0}, b*d*delta,
        [a*k*mu, B[1]*(C[1]-k*A[1]), a*(k*B[0]*A[1]-B[1]*C[0])+b*delta],
    )
    assert_localized_implications(equations, zero_b, c, [d*cross-c*epsilon, e*epsilon-f*cross])
    assert_localized_implications(equations, {**zero_b, c: 0}, d, [e*(cross-epsilon)])

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (1, 4, 8, 9, 5, 1)
    for sub in (
        {**zero_d, b: h*a, d: h*c, f: h*e, C[0]: h*delta/B[1], C[1]: 0},
        {**zero_d, c: 0, e: 0, b: h*a, C[0]: h*delta/B[1], C[1]: 0},
        {**zero_d, c: 0, b: a, C[0]: delta/B[1], C[1]: 0},
        {c: 0, e: 0, b: k*a, B[1]: 0, C[1]: 0, D[0]: k*B[0], D[1]: 0},
        {**zero_b, a: 0, c: 0, **assign(C, A+ell*D)},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))

    for sub in (
        {**parallel, d: 0, f: 0, **assign(C, ell*B)},
        {**zero_d, c: 0, e: 0, **assign(A, ell*B)},
        {**parallel, a: 0, c: 0, e: 0, **assign(A, ell*B)},
        {**zero_b, d: 0, f: 0, **assign(C, ell*D)},
        {**zero_b, a: 0, **assign(C, d/c*A+ell*D), f: d/c*e},
        {**zero_b, c: 0, e: 0, **assign(C, ell*D)},
        {**zero_b, a: 0, c: 0, e: 0},
    ):
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations)
    print("proportional quartic companion: moving cases and all Schur obstructions verified")


def check_rank_one_pencil_quartic():
    profile = RANK_ONE_PENCIL_QUARTIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    A, B = U[4, 3:5], V[4, 3:5]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    L, M, R = (X[i, :] for i in range(3))
    P, N, T = (Y[i, :] for i in range(3))
    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}

    def assign(row, values):
        return dict(zip(row, values))

    def bracket(row1, row2):
        return s.Matrix.vstack(row1, row2).det()

    necessary = [b, bracket(A, B)]
    necessary.extend(a**2*bracket(S, H) for S, H in ((P, N), (P, T), (N, T)))
    necessary.extend(z*bracket(R, T) for z in (*A, *B))
    assert set(map(s.expand, necessary)) <= equations | {-g for g in equations}

    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant -
                    w*(a*u+b*v)*bracket(u*(A*X[:2, :])+v*(A*Y[:2, :]),
                                         u*R+v*T)*u -
                    w*(a*u+b*v)*bracket(u*(B*X[:2, :])+v*(B*Y[:2, :]),
                                         u*R+v*T)*v) == 0

    k, h, ell, m, n = s.symbols("k h ell m n")
    zero_a = {b: 0, **assign([*A, *B], (0, 0, 1, 0))}
    nonzero_a = {b: 0, **assign([*A, *B], (1, 0, k, 0))}
    zero_k = {b: 0, **assign([*A, *B], (1, 0, 0, 0))}
    zero_r, zero_t, zero_p = (dict.fromkeys(row, 0) for row in (R, T, P))
    assert_localized_implications(equations, nonzero_a, a, [bracket(R, P-k*L)])
    assert_localized_implications(equations, {**nonzero_a, **zero_r}, a, [k*bracket(L, T)])

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (3, 10, 11, 4)
    for sub in (
        {**zero_a, **zero_t, **assign(N, m*P)},
        {**zero_a, **zero_t, **zero_p},
        {**zero_k, **assign(T, ell*R), **assign(P, h*R), **assign(N, m*R)},
        {**nonzero_a, **assign(L, n*R), **assign(T, ell*R), **assign(P, h*R), **assign(N, m*R)},
        {**nonzero_a, **zero_t, **assign(P, k*L+h*R), **assign(N, m*(k*L+h*R))},
        {**nonzero_a, **zero_t, **zero_p, **assign(L, m*R)},
        {**zero_k, **zero_t, **zero_p},
        {**nonzero_a, **zero_r, **assign(L, ell*T), **assign(P, h*T), **assign(N, m*T)},
        {**zero_k, **zero_r, **assign(P, h*T), **assign(N, m*T)},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))

    moving = {**zero_a, **assign(T, ell*R), **assign(P, h*R), **assign(N, m*R)}
    assert all(s.expand(poly.xreplace(moving)) == 0 for poly in equations)
    assert s.expand(determinant.xreplace(moving) - a*u**2*v*w*(u+ell*v)*bracket(L, R)) == 0
    for direction in ((0, 1), (1, 0)):
        fixed = {**zero_a, a: 1, **zero_r, **assign(T, direction),
                 **assign(P, h*s.Matrix([direction])), **assign(N, m*s.Matrix([direction]))}
        assert all(poly.xreplace(fixed) == 0 for poly in equations)
        assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                     for block in blocks) == profile[3]
        assert second_differential_rank([N.xreplace(fixed) for N in (U, V, W)]) == 16
    print("rank-one quartic pencil: moving case, Schur obstructions and differential rank 16 verified")


def check_rank_one_companion():
    profile = RANK_ONE_COMPANION_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    A, B = U[4, 3:5], V[4, 3:5]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    L, M, R = (X[i, :] for i in range(3))
    P, N, T = (Y[i, :] for i in range(3))

    def assign(row, values):
        return dict(zip(row, values))

    def bracket(row1, row2):
        return s.Matrix.vstack(row1, row2).det()

    d1, d2, k, h, ell, m, n, s0 = s.symbols("d1 d2 k h ell m n s0")
    D = s.Matrix([[d1, d2]])
    delta = bracket(L, R)
    gamma = ell*bracket(L, D)+m*bracket(D, R)
    equation = h*delta-ell*bracket(L, M)-m*bracket(M, R)
    necessary = [b, bracket(A, B), *(a**2*bracket(F, G) for F, G in ((P, N), (P, T), (N, T)))]
    assert set(map(s.expand, necessary)) <= equations | {-poly for poly in equations}
    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}

    def rows(direction):
        return {**assign(P, m*direction), **assign(N, h*direction), **assign(T, ell*direction)}

    zero_a = {a: 1, b: 0, **assign([*A, *B], (0, 0, 1, 0))}
    zero_b = {a: 1, b: 0, **assign([*A, *B], (1, 0, 0, 0))}
    nonzero_a = {a: 1, b: 0, **assign([*A, *B], (1, 0, k, 0))}
    assert all(len(s.Poly(poly.xreplace({**nonzero_a, **rows(D)}), k).monoms()) <= 1
               for poly in equations)
    actual = {s.expand(poly.xreplace({**zero_b, **rows(D)})) for poly in equations} - {0}
    expected = {s.expand(R[1]*equation*z) for z in (d1, d2)}
    assert actual <= expected | {-g for g in expected}
    assert expected <= actual | {-g for g in actual}
    zero_a_equations = [poly.xreplace({**zero_a, **rows(D)}) for poly in equations]
    for z in (d1, d2):
        assert_localized_implications(
            zero_a_equations, {}, z,
            [(ell*L[1]-m*R[1])*bracket(F, G) for F, G in ((L, M), (L, R), (M, R))]
            + [delta*(h*L[1]-m*M[1]), delta*(h*R[1]-ell*M[1])],
        )

    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    for tail, factor in ((zero_a, v), (zero_b, u), (nonzero_a, u+k*v)):
        assert s.expand(determinant.xreplace({**tail, **rows(D)}) -
                        w*u**2*factor*(delta*u+gamma*v)) == 0

    def all_rows_with_scale(direction):
        return {**assign(P, s0*L[1]*direction), **assign(N, s0*M[1]*direction),
                **assign(T, s0*R[1]*direction)}

    for sub in (
        {**zero_a, **all_rows_with_scale(D)},
        {**zero_b, **rows(D), **assign(N, (ell*bracket(L, M)+m*bracket(M, R))/delta*D)},
        {**zero_b, **rows(D), R[1]: 0},
    ):
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations), sub

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (3, 10, 11, 4)
    for sub in (
        {**zero_a, **all_rows_with_scale(s.Matrix([[1, 0]]))},
        {**zero_a, **rows(D), **assign(L, s0*R), **assign(M, n*R)},
        {**zero_a, **rows(D), **dict.fromkeys(R, 0), **assign(M, n*L)},
        {**zero_b, **rows(D), **assign(L, s0*R), **assign(M, n*R)},
        {**zero_b, **dict.fromkeys(Y, 0)},
        {**zero_a, **dict.fromkeys(Y, 0)},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))

    fixed = {**zero_a, **rows(s.Matrix([[0, 1]])), L[1]: 0, R[1]: 0}
    assert all(s.expand(poly.xreplace(fixed)) == 0 for poly in equations)
    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                 for block in blocks) == profile[3]
    assert second_differential_rank([N.xreplace(fixed) for N in (U, V, W)]) == 21
    print("rank-one quartic companion: moving cases, Schur obstructions and differential rank 21 verified")


def check_tail_normal_form_quartic():
    profile = TAIL_NORMAL_FORM_QUARTIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    A, B = U[4, 3:5], V[4, 3:5]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    L, M, R = (X[i, :] for i in range(3))
    P, N, T = (Y[i, :] for i in range(3))
    p, q, r, t = (*L, *M)
    e, f, g, j = (*P, *N)
    k, ell, h = s.symbols("k ell h")

    def put(row, values):
        return dict(zip(row, values))

    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}
    bracket = s.Matrix.vstack(R, T).det()
    necessary = {b, A.col_join(B).det(), *(s.expand(z*bracket) for z in (*A, *B))}
    assert set(map(s.expand, necessary)) <= equations | {-poly for poly in equations}
    zero_a = {a: 1, b: 0, **put([*A, *B], (0, 0, 1, 0))}
    zero_b = {a: 1, b: 0, **put([*A, *B], (1, 0, 0, 0))}
    nonzero_a = {a: 1, b: 0, **put([*A, *B], (1, 0, k, 0))}
    vertical = {**put(R, (0, 1)), **put(T, (0, ell))}
    horizontal = {**put(R, (1, 0)), **put(T, (ell, 0))}
    zero_r = dict.fromkeys(R, 0)
    t_vertical = {**zero_r, **put(T, (0, 1))}
    t_horizontal = {**zero_r, **put(T, (1, 0))}
    for sub, invert, conclusions in (
        ({**vertical, **zero_a}, p, [e, g, f-ell*q, j-ell*t]),
        ({**vertical, **zero_a, p: 0}, e, [r, e*(j-ell*t)-g*(f-ell*q)]),
        ({**vertical, **nonzero_a}, 1, [e, k*p, p*g, p*j-ell*(p*t-r*q)-r*f]),
        ({**horizontal, **zero_a}, ell, [q, t*f]),
        ({**horizontal, **zero_a, T[0]: 0}, q, [q*g-t*e, q*j-t*f]),
        ({**horizontal, **nonzero_a}, 1, [f-k*q, ell*f, ell*q*j, f*(q*g-t*e), f*(q*j-t*f)]),
        ({**t_vertical, **zero_a}, q, [p*t-q*r, q*g-t*e]),
        ({**t_vertical, **zero_a, q: 0}, p, [t*e]),
        ({**t_horizontal, **zero_a}, q, [p*t-q*r, q*j-t*f]),
        ({**t_horizontal, **zero_a, q: 0}, p, [t*f]),
        ({**t_vertical, **zero_b}, 1, [e]),
        ({**t_horizontal, **zero_b}, 1, [f]),
    ):
        assert_localized_implications(equations, sub, invert, conclusions)

    assert_localized_implications(equations, {**t_vertical, **nonzero_a}, k*p*q,
                                  [e-k*p, g-k*r, p*t-q*r])
    assert_localized_implications(equations, {**t_vertical, **nonzero_a, q: 0}, k*p,
                                  [e-k*p, t])
    assert_localized_implications(equations, {**t_horizontal, **nonzero_a}, k*q,
                                  [f-k*q, j-k*t, p*t-q*r])

    for sub in (
        {**vertical, **zero_a, e: 0, g: 0, f: ell*q, j: ell*t},
        {**vertical, **zero_a, p: 0, r: 0, j: ell*t+g*(f-ell*q)/e},
        {**vertical, **zero_b, e: 0, g: 0, j: ell*(t-r*q/p)+r*f/p},
        {**horizontal, **zero_a, q: 0, t: 0},
        {**horizontal, **zero_a, T[0]: 0, g: t*e/q, j: t*f/q},
        {**horizontal, **nonzero_a, T[0]: 0, f: k*q, g: t*e/q, j: k*t},
        {**horizontal, **zero_b, f: 0, j: 0},
        {**t_vertical, **zero_a, r: h*p, t: h*q, g: h*e},
        {**t_vertical, **zero_a, q: 0, t: 0},
        {**t_horizontal, **zero_a, r: h*p, t: h*q, j: h*f},
        {**t_vertical, **nonzero_a, e: k*p, g: k*r, t: q*r/p},
        {**t_vertical, **nonzero_a, q: 0, e: k*p, t: 0},
        {**t_horizontal, **nonzero_a, f: k*q, j: k*t, r: p*t/q},
    ):
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations), sub

    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    bracket_pencil = (u*X[:2, :]+v*Y[:2, :])
    upper = (u*A+v*B)*bracket_pencil
    assert s.expand(determinant-w*(a*u+b*v)*s.Matrix.vstack(upper, u*R+v*T).det()) == 0
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (3, 10, 11, 4)
    for sub in (
        {**horizontal, **zero_a, T[0]: 0, q: 0},
        {**horizontal, **zero_b, T[0]: 0, f: 0},
        {**t_horizontal, **zero_a, q: 0, t: 0},
        {**t_horizontal, **zero_a, p: 0, q: 0},
        {**t_vertical, **zero_b, e: 0},
        {**t_horizontal, **zero_b, f: 0},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))
    for sub, rank in (
        ({**t_vertical, **zero_a, p: 0, q: 0}, 20),
        ({**t_vertical, **zero_a, q: 0, e: 0}, 22),
    ):
        assert all(poly.xreplace(sub) == 0 for poly in equations)
        assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                     for block in blocks) == profile[3]
        assert second_differential_rank([N.xreplace(sub) for N in (U, V, W)]) == rank
    print("quartic tail normal forms: moving cases, Schur obstructions and differential ranks 20 and 22 verified")


def check_zero_column_quartic():
    profile = ZERO_COLUMN_QUARTIC_PROFILE
    _, compressed, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    A, B = U[4, 3:5], V[4, 3:5]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    assert dense(compressed[-1][0]) == s.Matrix([[b]])
    assert compressed[-1][1] == 1
    necessary = {A.col_join(B).det(), *(b*z for z in Y[:, 1]), *(a*a*z for z in Y[:, 0])}
    assert set(map(s.expand, necessary)) <= equations | {-poly for poly in equations}

    reduced = {poly.xreplace(dict.fromkeys(Y, 0)) for poly in equations}
    assert all(a not in s.sympify(poly).free_symbols for poly in reduced)
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    first_row = (u*A+v*B)*X[:2, :]
    expected = w*u**2*(a*u+b*v)*s.Matrix.vstack(first_row, X[2, :]).det()
    assert s.expand(determinant.xreplace(dict.fromkeys(Y, 0))-expected) == 0

    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (3, 10, 11, 4)
    k = s.Symbol("k")
    moving = {a: 0, b: 1, **dict.fromkeys(Y[:, 1], 0), **dict(zip([*A, *B], (1, 0, k, 0)))}
    assert all(len(s.Poly(poly.xreplace(moving), k).monoms()) <= 1 for poly in equations)
    for tail, expected in (((0, 0, 1, 0), (2, 10, 11, 4)), ((1, 0, 0, 0), (3, 9, 11, 4))):
        sub = {a: 0, b: 1, **dict.fromkeys(Y[:, 1], 0), **dict(zip([*A, *B], tail))}
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert ranks == expected, (ranks, expected)
    print("zero-column quartic: moving linear head factor or failure of the Schur condition")


def check_head_boundary_quartic():
    profile = HEAD_BOUNDARY_QUARTIC_PROFILE
    _, compressed, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    A, B = U[4, 3:5], V[4, 3:5]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    L, M, R = (X[i, :] for i in range(3))
    P, N, T = (Y[i, :] for i in range(3))
    p, q, r, t = (*L, *M)
    e, f, g, j = (*P, *N)
    k, ell = s.symbols("k ell")

    def put(keys, values):
        return dict(zip(keys, values))

    assert dense(compressed[-1][0]) == s.Matrix([[b]]) and compressed[-1][1] == 1
    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}
    wedge = s.Matrix.vstack(R, T).det()
    needed = [A.col_join(B).det(), *(entry*wedge for entry in (*A, *B)),
              *(a*a*Y.extract(pair, (0, 1)).det() for pair in ((0, 1), (0, 2), (1, 2)))]
    assert set(map(s.expand, needed)) <= equations | {-poly for poly in equations}
    vertical = {**put(R, (0, 1)), **put(T, (0, ell))}
    horizontal = {**put(R, (1, 0)), **put(T, (ell, 0))}
    zero_t = dict.fromkeys(T, 0)
    t_vertical = {**dict.fromkeys(R, 0), **put(T, (0, 1))}
    t_horizontal = {**dict.fromkeys(R, 0), **put(T, (1, 0))}
    zero_a = {b: 1, **put([*A, *B], (0, 0, 1, 0))}
    zero_b = {b: 1, **put([*A, *B], (1, 0, 0, 0))}
    nonzero_a = {b: 1, **put([*A, *B], (1, 0, k, 0))}
    for sub, invert, conclusions in (
        ({**vertical, **nonzero_a, a: 0}, p, [e, k, g, p*j-ell*(p*t-r*q)-r*f]),
        ({**horizontal, **nonzero_a, a: 0}, q, [f, j, k]),
        ({**vertical, **zero_a}, a*ell, [e, p]),
        ({**vertical, **nonzero_a}, a*ell*p, [e, g, k, p*j-ell*(p*t-r*q)-r*f]),
        ({**vertical, **zero_a, **zero_t, e: 0}, a*p, [1]),
        ({**vertical, **zero_a, **zero_t}, a*e*p, [p-a*e, r-a*g, f, j]),
        ({**vertical, **zero_a, **zero_t, p: 0}, a*e, [r*(a-1), e*j-f*g, r*f, r*j]),
        ({**vertical, **nonzero_a, **zero_t}, a*e, [p-a*e, r-a*g, a*k-1, f, j]),
        ({**vertical, **nonzero_a, **zero_t, e: 0}, a*p, [k, g*(a-1), g*f, g*j, p*j-r*f]),
        ({**horizontal, **zero_a}, a*ell*q, [a*ell-1, f, j, q*(g-ell*r)-t*(e-ell*p)]),
        ({**horizontal, **nonzero_a}, a*ell*q, [k, f, j]),
        ({**horizontal, **zero_a, **zero_t, f: 0}, a*q, [1]),
        ({**horizontal, **zero_a, **zero_t}, a*f, [q, t, f*g-e*j]),
        ({**horizontal, **nonzero_a, **zero_t}, a, [f]),
        ({**horizontal, **nonzero_a, **zero_t}, a*q, [k, j]),
        ({**t_vertical, **zero_a}, a*p, [e, g, p*t-q*r]),
        ({**t_vertical, **nonzero_a}, a*p, [e, g, k]),
        ({**t_horizontal, **zero_a}, a*q, [f, j, (a-1)*(p*t-q*r)]),
        ({**t_horizontal, **nonzero_a}, a*q, [f, j, k]),
    ):
        assert_localized_implications(equations, sub, invert, conclusions)

    for sub in (
        {**vertical, **zero_b, a: 0, e: 0, g: 0, j: ell*t+r*(f-ell*q)/p},
        {**horizontal, **zero_b, a: 0, f: 0, j: 0},
        {**vertical, **zero_b, e: 0, g: 0, j: ell*t+r*(f-ell*q)/p},
        {**vertical, **zero_a, **zero_t, p: a*e, r: a*g, f: 0, j: 0},
        {**vertical, **zero_a, **zero_t, p: 0, r: 0, j: f*g/e},
        {**vertical, **nonzero_a, **zero_t, B[0]: 1/a, p: a*e, r: a*g, f: 0, j: 0},
        {**vertical, **zero_b, **zero_t, e: 0, g: 0, j: r*f/p},
        {**horizontal, **zero_a, a: 1/ell, f: 0, j: 0, g: ell*r+t*(e-ell*p)/q},
        {**horizontal, **zero_b, f: 0, j: 0},
        {**horizontal, **zero_a, **zero_t, q: 0, t: 0, g: e*j/f},
        {**t_vertical, **zero_a, e: 0, g: 0, t: q*r/p},
        {**t_vertical, **zero_b, e: 0, g: 0},
        {**t_horizontal, **zero_a, f: 0, j: 0, r: p*t/q},
        {**t_horizontal, **zero_b, f: 0, j: 0},
    ):
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations), sub

    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    middle = (u*A+v*B)*(u*X[:2, :]+v*Y[:2, :])
    assert s.expand(determinant - w*(a*u+b*v)*s.Matrix.vstack(middle, u*R+v*T).det()) == 0

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (3, 10, 11, 4)
    for sub in (
        {**zero_a, a: 0},
        {**nonzero_a, a: 0, **dict.fromkeys(R, 0)},
        {**vertical, **zero_a, **zero_t, a: 1, p: 0, f: 0, j: 0},
        {**vertical, **zero_b, **zero_t, a: 1, e: 0, f: 0, j: 0},
        {**t_horizontal, **zero_a, a: 1, f: 0, j: 0},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required))
    print("quartic head boundary: localized implications, moving families and Schur obstructions verified")


def check_lower_incidence_quartic():
    profile = LOWER_INCIDENCE_QUARTIC_PROFILE
    blocks, compressed, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    L, M, R = (X[i, :] for i in range(3))
    P, N, T = (Y[i, :] for i in range(3))
    p, q, r, t = (*L, *M)
    e, f, g, j = (*P, *N)
    k, ell = s.symbols("k ell")

    def put(keys, values):
        return dict(zip(keys, values))

    assert dense(compressed[-1][0]) == s.Matrix([[b]]) and compressed[-1][1] == 1
    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}
    wedge = s.Matrix.vstack(R, T).det()
    needed = [A.col_join(B).det(), *(entry*wedge for entry in (*A, *B))]
    assert set(map(s.expand, needed)) <= equations | {-poly for poly in equations}
    vertical = {**put(R, (0, 1)), **put(T, (0, ell))}
    horizontal = {**put(R, (1, 0)), **put(T, (ell, 0))}
    t_vertical = {**dict.fromkeys(R, 0), **put(T, (0, 1))}
    t_horizontal = {**dict.fromkeys(R, 0), **put(T, (1, 0))}
    zero_a = {b: 1, **put([*A, *B], (0, 0, 1, 0))}
    zero_b = {b: 1, **put([*A, *B], (1, 0, 0, 0))}
    nonzero_a = {b: 1, **put([*A, *B], (1, 0, k, 0))}

    for tail in (zero_a, nonzero_a):
        assert_localized_implications(equations, {**vertical, **tail}, 1, [p, e])
        assert_localized_implications(equations, {**horizontal, **tail, a: 0}, 1, [q, f])
    for sub, invert, conclusions in (
        ({**horizontal, **zero_a}, a, [q]),
        ({**horizontal, **zero_a}, a*f, [t, a*ell-1, a*f*g-r*f+p*j-a*j*e]),
        ({**horizontal, **nonzero_a}, a, [f, k*q]),
        ({**horizontal, **nonzero_a}, a*q, [a*ell-1, j]),
        ({**t_vertical, **zero_a}, a, [q]),
        ({**t_vertical, **zero_a}, a*p, [a*e-p, a*g-r, t]),
        ({**t_vertical, **zero_a, p: 0}, a*e, [r*(a-1), t]),
        ({**t_vertical, **nonzero_a}, a, [e-k*p]),
        ({**t_vertical, **nonzero_a}, a*k*p, [a*k-1, q, t, a*g-r]),
        ({**t_vertical, **zero_b}, a*p, [g*(a-1), p*t-q*(r-g)]),
        ({**t_horizontal, **zero_a}, a, [q]),
        ({**t_horizontal, **zero_a}, a*f, [p, t, r*(a-1)]),
        ({**t_horizontal, **nonzero_a}, a, [f, k*q]),
        ({**t_horizontal, **zero_b}, a*q, [j, (a-1)*(p*t-q*r)]),
    ):
        assert_localized_implications(equations, sub, invert, conclusions)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (3, 10, 11, 4)
    for sub in (
        {**zero_a, a: 0},
        {**nonzero_a, a: 0, **dict.fromkeys(R, 0)},
        {**horizontal, **zero_a, q: 0, t: 0, T[0]: 1/a, g: r/a+j*(e-p/a)/f},
        {**horizontal, **zero_b, T[0]: 1/a, f: 0, j: 0},
        {**t_vertical, **zero_a, p: a*e, r: a*g, q: 0, t: 0},
        {**t_vertical, **zero_a, p: 0, r: 0, q: 0, t: 0},
        {**t_vertical, **zero_a, a: 1, p: 0, q: 0, t: 0},
        {**t_vertical, **nonzero_a, B[0]: 1/a, e: p/a, g: r/a, q: 0, t: 0},
        {**t_vertical, **zero_b, e: 0, g: 0, t: q*r/p},
        {**t_horizontal, **zero_a, a: 1, p: 0, q: 0, t: 0},
        {**t_horizontal, **zero_a, p: 0, q: 0, r: 0, t: 0},
        {**t_horizontal, **zero_b, a: 1, f: 0, j: 0},
        {**t_horizontal, **zero_b, f: 0, j: 0, r: p*t/q},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required)), sub

    fixed = {**t_vertical, **zero_b, a: 1, e: 0, t: q*(r-g)/p}
    assert all(s.cancel(poly.xreplace(fixed)) == 0 for poly in equations)
    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                 for block in blocks) == profile[3]
    assert second_differential_rank([N.xreplace(fixed) for N in (U, V, W)]) == 24
    print("lower incidence quartic: Schur obstructions and differential rank 24 verified")


def check_independent_rows_quartic():
    profile = INDEPENDENT_ROWS_QUARTIC_PROFILE
    _, compressed, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    X, Y = U[1:4, 1:3], V[1:4, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    L, M, R = (X[i, :] for i in range(3))
    P, N, T = (Y[i, :] for i in range(3))
    p, q, r, t = (*L, *M)
    e, f, g, j = (*P, *N)
    k, ell = s.symbols("k ell")

    def put(keys, values):
        return dict(zip(keys, values))

    assert dense(compressed[-1][0]) == s.Matrix([[b]]) and compressed[-1][1] == 1
    assert W.todok() == {(0, 1): 1, (1, 3): 1, (2, 4): 1}
    wedge = A.col_join(B).det()
    assert wedge in equations or -wedge in equations
    vertical = {**put(R, (0, 1)), **put(T, (0, ell))}
    horizontal = {**put(R, (1, 0)), **put(T, (ell, 0))}
    independent_vertical = {**put(R, (0, 1)), **put(T, (1, ell))}
    independent_horizontal = {**put(R, (1, 0)), **put(T, (ell, 1))}
    zero_r = dict.fromkeys(R, 0)
    t_vertical = {**zero_r, **put(T, (0, 1))}
    t_horizontal = {**zero_r, **put(T, (1, 0))}
    zero_a = {b: 1, **put([*A, *B], (0, 0, 1, 0))}
    nonzero_a = {b: 1, **put([*A, *B], (1, 0, k, 0))}

    for tail in (zero_a, nonzero_a):
        for sub, invert, conclusions in (
            (horizontal, 1, [f, j]),
            (independent_horizontal, 1, [p-f, q, r-j, t]),
            (independent_horizontal, a, [e-ell*f]),
        ):
            assert_localized_implications(equations, {**sub, **tail}, invert, conclusions)
    for sub, invert, conclusions in (
        ({**vertical, **zero_a}, 1, [p, e]),
        ({**t_vertical, **zero_a}, a, [p, e]),
        ({**t_horizontal, **zero_a}, a, [q, f]),
        ({**t_vertical, **nonzero_a}, a*p, [e, g, k, p*t-q*r]),
        ({**t_vertical, **nonzero_a}, a, [e]),
        ({**t_horizontal, **nonzero_a}, a*q, [f, j, k, (a-1)*(p*t-q*r)]),
        ({**t_horizontal, **nonzero_a}, a, [f]),
        ({**vertical, **nonzero_a}, 1, [p-e, r-g, f-ell*q, j-ell*t, ell*e]),
        ({**independent_vertical, **zero_a}, 1, [p, f-ell*q, e-q]),
        ({**independent_vertical, **nonzero_a}, 1, [p-e+q, r-g+t, j-ell*t, f-ell*q]),
    ):
        assert_localized_implications(equations, sub, invert, conclusions)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    required = tuple(bound for bound, _ in endomorphisms)
    assert required == (3, 10, 11, 4)
    for sub in (
        {**zero_r, **zero_a, a: 0},
        {**zero_r, **nonzero_a, a: 0},
        {**t_vertical, **nonzero_a, B[0]: 0, e: 0, g: 0, t: q*r/p},
        {**t_horizontal, **nonzero_a, B[0]: 0, f: 0, j: 0, a: 1},
        {**t_horizontal, **nonzero_a, B[0]: 0, f: 0, j: 0, r: p*t/q},
        {**horizontal, **zero_a, f: 0, j: 0},
        {**horizontal, **nonzero_a, f: 0, j: 0},
        {**vertical, **nonzero_a, T[1]: 0, p: e, r: g, f: 0, j: 0},
        {**independent_vertical, **nonzero_a, p: e-q, r: g-t, j: ell*t, f: ell*q},
        {**independent_horizontal, **zero_a, a: 0, p: f, q: 0, r: j, t: 0},
        {**independent_horizontal, **nonzero_a, a: 0, p: f, q: 0, r: j, t: 0},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(actual < bound for actual, bound in zip(ranks, required)), sub
    print("quartic lower rows: zero determinant or Schur obstruction in all normal forms")


def check_rank_one_w_quartic():
    profile = RANK_ONE_W_QUARTIC_PROFILE
    _, compressed, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    M, R = U[2, 1:3], U[3, 1:3]
    N, T = V[2, 1:3], V[3, 1:3]
    A, B = U[4, 3:5], V[4, 3:5]
    assert dense(compressed[-1][0]) == s.Matrix([[b]]) and compressed[-1][1] == 1
    assert W.todok() == {(0, 1): 1, (1, 3): 1}
    wedge = A.col_join(B).det()
    assert wedge in equations or -wedge in equations

    u, v, w, k = s.symbols("u v w k")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    bottom = s.Matrix.vstack(u*M+v*N, u*R+v*T)
    assert s.expand(determinant-w*(a*u+b*v)*(u*A[1]+v*B[1])*bottom.det()) == 0

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (3, 10, 13, 6, 1)
    for tail in ((0, 0, 0, 1), (0, 1, 0, k)):
        sub = {b: 1, **dict(zip([*A, *B], tail))}
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert ranks == (3, 10, 12, 6, 1)
    print("quartic rank (1,1): both terminal row forms are non-Schur")


def check_two_quadratics_quartic():
    profile = TWO_QUADRATICS_QUARTIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    x, y = U[:2, 0], V[:2, 0]
    C, D = U[2, 1:3], V[2, 1:3]
    A, B = U[3:5, 3:5], V[3:5, 3:5]
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 3): 1}
    u, v, w, lam = s.symbols("u v w lam")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    top = ((u*C+v*D)*(u*x+v*y))[0]
    assert s.expand(determinant+w*top*(u*A+v*B).det()) == 0

    pairing = (D*x)[0]
    difference = pairing-(C*y)[0]
    bracket = C.col_join(D).det()
    needed = [pairing*x.row_join(y).det(),
              *(entry*term for entry in B[:, 1] for term in (*tuple(C-D), difference)),
              *(entry*bracket for entry in B[:, 0])]
    signed_equations = equations | {-poly for poly in equations}
    assert set(map(s.expand, needed)) <= signed_equations
    zero_b = dict.fromkeys(B, 0)
    assert_localized_implications(equations, zero_b, A.det(), list(D))

    zero_second = dict.fromkeys(B[:, 1], 0)
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (6, 6, 11, 4, 1)
    for sub, expected in (
        ({**dict(zip(D, C)), **dict(zip(y, x))}, 10),
        ({**zero_second, **dict(zip(D, lam*C))}, 10),
        ({**zero_second, **dict.fromkeys(C, 0)}, 10),
        ({**zero_b, **dict.fromkeys(D, 0)}, 9),
    ):
        _, rows = endomorphisms[2]
        assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() == expected
    print("quartic with two quadratic factors: the weight-zero Schur rank is at most 10")


def check_cubic_factor_quartic():
    profile = CUBIC_FACTOR_QUARTIC_PROFILE
    _, _, (U, V, _), W, variables, equations = chart(profile)
    a, b = U[1, :2]
    d = V[1, 1]
    A, B = U[2:, 2:], V[2:, 2:]
    assert W.todok() == {(0, 0): 1, (1, 2): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w*(b*u+d*v)*(u*A+v*B).det()) == 0

    def signed_substitutions(sub):
        values = {s.expand(poly.xreplace(sub)) for poly in equations}
        return values | {-poly for poly in values}

    identity_a = dict(zip(A, s.eye(3)))
    identity_b = dict(zip(B, s.eye(3)))
    assert {B[0, 1], B[0, 2]} <= signed_substitutions(identity_a)
    assert {b**2, a*d} <= signed_substitutions(identity_b)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (3, 7, 18, 5)
    for sub, expected in (
        ({**identity_a, B[0, 1]: 0, B[0, 2]: 0}, 16),
        ({**identity_b, a: 0, b: 0}, 17),
    ):
        _, rows = endomorphisms[2]
        assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() == expected

    det_a, det_b = (s.Poly(M.det(), *variables) for M in (A, B))
    for equation in equations:
        poly = s.Poly(equation, *variables)
        assert not poly.rem(det_a) or not poly.rem(det_b)
    for value in (0, 1):
        sub = {b: 1, d: 0, **dict(zip(A, s.diag(1, 1, 0))),
               **dict(zip(B, s.diag(0, value, 1)))}
        assert s.expand(determinant.xreplace(sub)-w*u**2*v*(u+value*v)) == 0
    print("quartic with a cubic factor: Schur obstructions or moving determinant")


def check_invariant_line_quartic():
    profile = INVARIANT_LINE_QUARTIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    A, B = U[:3, :3], V[:3, :3]
    a, b = U[3:5, 3]
    c, d = V[3:5, 3]
    assert W.todok() == {(0, 3): 1, (3, 4): 1}
    u, v, w, t = s.symbols("u v w t")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w*(b*u+d*v)*(u*A+v*B).det()) == 0

    normalize_pencil = dict(zip(A, s.eye(3)-t*B))
    for tail in ({a: 0, b: 1}, {a: 0, b: 0, c: 0, d: 1},
                 {a: 1, b: 0, c: 0, d: 1}):
        upper = {s.expand(poly.xreplace({**tail, **normalize_pencil})) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in upper)), key=str)
        low = [poly for poly in upper if s.Poly(poly, *variables).total_degree() <= 3]
        basis = s.groebner(low, *variables, order="grevlex")
        assert all(basis.reduce(entry)[1] == 0 for entry in B[1:, 0])
    print("quartic invariant line: all three tail forms force B to preserve the W image")


def check_rectangular_pencil_invertible_ends():
    profile = RECTANGULAR_QUARTIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    X, Y = U[1, 1:4], V[1, 1:4]
    A, B = U[2:, 1:4], V[2:, 1:4]
    assert W.todok() == {(0, 1): 1, (1, 4): 1}
    u, v, w, lam = s.symbols("u v w lam")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w*(a*u+b*v)*(u*A+v*B).det()) == 0

    unit_a = {**dict(zip(A, s.eye(3))), **dict.fromkeys(X, 0)}
    unit_b = {**dict(zip(B, s.eye(3))), **dict.fromkeys(Y, 0)}
    assert_localized_implications(equations, {**unit_a, a: 0, b: 1}, 1, [1])
    assert_localized_implications(equations, {**unit_b, a: 1}, 1, [1])
    assert_localized_implications(equations, {**unit_a, a: 1}, 1,
                                  [B[0, 0]-b, B[0, 1], B[0, 2], *Y])

    b_open = {**unit_b, a: 0, b: 1}
    reduced = {s.expand(poly.xreplace(b_open)) for poly in equations}
    variables = sorted(set().union(*(poly.free_symbols for poly in reduced)), key=str)
    basis = s.groebner(reduced, *variables, order="grevlex")
    for i, j in ((0, 1), (0, 2), (1, 2)):
        minor = A.extract((i, j), (1, 2)).det()
        assert all(basis.reduce(entry*minor)[1] == 0 for entry in X)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (1, 9, 20, 3)
    for sub in (
        {**unit_a, a: 1, B[0, 0]: b, B[0, 1]: 0, B[0, 2]: 0, **dict.fromkeys(Y, 0)},
        {**b_open, **dict.fromkeys(X, 0)},
        {**b_open, **dict(zip(A[:, 2], lam*A[:, 1]))},
        {**b_open, **dict.fromkeys(A[:, 1], 0)},
    ):
        ranks = tuple(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank()
                      for _, rows in endomorphisms)
        assert any(rank < bound for rank, (bound, _) in zip(ranks, endomorphisms))
    print("rectangular quartic pencil: both invertible-end branches are excluded")


def check_rectangular_pencil_cyclic_rows():
    profile = RECTANGULAR_QUARTIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    X, Y = U[1, 1:4], V[1, 1:4]
    A, B = U[2:, 1:4], V[2:, 1:4]
    z, r, q = s.symbols("z r q")
    y0, _, y2 = Y
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))

    def substitution(t, matrix, head, extra):
        matrix = matrix.xreplace(extra)
        return {**head, **dict(zip(A, s.eye(3)-t*matrix)), **dict(zip(B, matrix)),
                **{x: (-t*y).xreplace(extra) for x, y in zip(X, Y)}, **extra}

    def basis(sub):
        polys = {s.expand(poly.xreplace(sub)) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in polys)), key=str)
        return s.groebner(polys, *variables, order="grevlex")

    def assert_non_schur(sub):
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() < bound
                   for bound, rows in endomorphisms)

    for t in (1, 2):
        one = s.Rational(1, t)
        roots = (s.S.Zero, one, z)
        companion = s.Matrix([[0, 1, 0], [0, 0, 1], [0, -one*z, z+one]])
        for head in ({a: 1}, {a: 0, b: 1}):
            cyclic = basis(substitution(t, companion, head, {}))
            assert all(cyclic.reduce(entry)[1] == 0 for entry in Y)
            assert_non_schur(substitution(t, companion, head, dict.fromkeys(Y, 0)))
            for index, last in enumerate(roots):
                alpha, beta = [root for j, root in enumerate(roots) if j != index]
                matrix = s.Matrix([[0, 1, 0], [-alpha*beta, alpha+beta, 0], [r, q, last]])
                quadratic = basis(substitution(t, matrix, head, {}))
                assert_non_schur(substitution(t, matrix, head, {y2: 0}))
                if index == 0:
                    assert quadratic.reduce(y2)[1] == 0
                    continue
                assert all(quadratic.reduce(poly)[1] == 0 for poly in
                           (y2*(z-one), y2*(q+t*r)))
                collision = {z: one, q: -t*r}
                if head[a] == 1:
                    specialized = basis(substitution(t, matrix, head, collision))
                    assert specialized.reduce(y0-t*r*y2)[1] == 0
                    collision[y0] = t*r*y2
                assert_non_schur(substitution(t, matrix, head, collision))
    print("rectangular quartic pencil: cyclic row dimensions two and three are excluded")


def check_rectangular_pencil_eigenrow():
    profile = RECTANGULAR_QUARTIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[0, 0], V[0, 0]
    X, Y = U[1, 1:4], V[1, 1:4]
    A, B = U[2:, 1:4], V[2:, 1:4]
    z, r, s0, l, m, n = s.symbols("z r s0 l m n")
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))

    def substitution(t, matrix, head):
        return {**head, **dict(zip(A, s.eye(3)-t*matrix)), **dict(zip(B, matrix)),
                **dict(zip(X, (0, -t, 0))), **dict(zip(Y, (0, 1, 0)))}

    def assert_non_schur(t, matrix, head):
        sub = substitution(t, matrix, head)
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() < bound
                   for bound, rows in endomorphisms)

    def assert_family(t, matrix, head):
        sub = substitution(t, matrix, head)
        assert all(s.cancel(poly.xreplace(sub)) == 0 for poly in equations)

    for t in (1, 2):
        k = s.Rational(1, t)
        roots = (s.S.Zero, k, z)
        for index, eigenvalue in enumerate(roots):
            alpha, beta = [root for j, root in enumerate(roots) if j != index]
            d = alpha+beta-l
            matrix = s.Matrix([[eigenvalue, 0, 0], [r, l, m], [s0, n, d]])
            characteristic = l*d-m*n-alpha*beta
            for head in ({a: 1}, {a: 0, b: 1}):
                polys = {s.expand(poly.xreplace(substitution(t, matrix, head)))
                         for poly in equations} | {characteristic}
                variables = sorted(set().union(*(poly.free_symbols for poly in polys)), key=str)
                basis = s.groebner(polys, *variables, order="grevlex")
                if index == 0 and head[a] == 1:
                    necessary = [b*(l-k), b*m, b*n, b*r, b*(z-k), m*s0-d*r]
                elif index == 0:
                    necessary = [l-k, m, n, z-k]
                elif index == 1:
                    necessary = [z-k, l-k, m, r] if head[a] == 1 else [z-k]
                elif head[a] == 1:
                    h = b*(t*z-1)+z
                    necessary = [r*h, (z-k)*h, b*(l-k), b*m, z*(l-k), z*m,
                                 (l-k)*r+m*s0, m*(-l*s0+n*r)]
                else:
                    necessary = [(z-k)**2]
                assert all(basis.reduce(poly)[1] == 0 for poly in necessary)

        for head in ({a: 0, b: 1}, {a: 1}):
            assert_non_schur(t, s.Matrix([[0, 0, 0], [r, k, 0], [s0, 0, k]]), head)
        for lower in (s.Matrix([[0, 1], [0, k]]), s.Matrix([[0, 0], [n, k]]),
                      s.Matrix([[k, 0], [n, 0]])):
            matrix = s.Matrix([[k, 0, 0], [r, *lower[0, :]], [s0, *lower[1, :]]])
            assert_non_schur(t, matrix, {a: 0, b: 1})
        assert_non_schur(t, s.Matrix([[k, 0, 0], [0, k, 0], [s0, n, 0]]), {a: 1})
        for matrix in (s.Matrix([[0, 0, 0], [r, k, 0], [s0, n, 0]]),
                       s.Matrix([[0, 0, 0], [r, 0, 1], [k*r, 0, k]]),
                       s.Matrix([[0, 0, 0], [0, 0, 0], [s0, n, k]])):
            assert_non_schur(t, matrix, {a: 1, b: 0})

        d = k+z-l
        moving_head = {a: 1, b: 0}
        assert_family(t, s.Matrix([[0, 0, 0], [r, l, m], [d*r/m, (l*d-k*z)/m, d]]),
                      moving_head)
        for alpha, beta in ((k, z), (z, k)):
            assert_family(t, s.Matrix([[0, 0, 0], [0, alpha, 0], [s0, n, beta]]),
                          moving_head)
        assert_family(t, s.Matrix([[z, 0, 0], [r, k, 0], [s0, n, 0]]),
                      {a: 1, b: z/(1-t*z)})
    print("rectangular quartic pencil: eigenrow branches are non-Schur or move the determinant")


def check_complement_quadratic_cubic():
    profile = COMPLEMENT_QUADRATIC_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[1, 0], V[1, 0]
    c, d = U[4, 4], V[4, 4]
    P, Q = U[2:4, 1], V[2:4, 1]
    A, B = U[2:4, 2:4], V[2:4, 2:4]
    assert W.todok() == {(0, 0): 1, (1, 1): 1, (2, 4): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(c*u+d*v)*(u*A+v*B).det()) == 0

    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys(P, 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys(Q, 0)}
    assert_localized_implications(equations, {**unit_a, c: 0, d: 1}, 1, [1])
    assert_localized_implications(equations, {**unit_a, c: 1}, 1,
                                  [d, (a-b)*B.det(), Q.row_join(B[:, 0]).det()])
    assert_localized_implications(equations, {**unit_b, c: 1}, 1, [a-b, P[1]])
    assert_localized_implications(equations, {**unit_b, c: 0, d: 1}, 1,
                                  [a-b, A.det(), *(P.row_join(A[:, i]).det() for i in range(2))])

    lam, mu, x, y, z, f, g = s.symbols("lam mu x y z f g")
    assert all(len(s.Poly(poly.xreplace({**unit_b, c: 1, b: a, P[1]: 0}), d).monoms()) <= 1
               for poly in equations)
    row = s.Matrix([[x, y, z]])
    column = s.Matrix([f, g])
    for sub in (
        {**unit_a, c: 1, d: 0, b: a, **dict(zip(Q, lam*B[:, 0]))},
        {**unit_a, c: 1, d: 0, **dict(zip(Q, lam*B[:, 0])), **dict(zip(B[:, 1], mu*B[:, 0]))},
        {**unit_a, c: 1, d: 0, **dict.fromkeys(B[:, 0], 0)},
        {**unit_b, c: 1, d: 0, b: a, P[1]: 0},
        {**unit_b, c: 0, d: 1, b: a, **dict(zip(P.row_join(A), column*row))},
    ):
        assert all(s.expand(poly.xreplace(sub)) == 0 for poly in equations), sub

    check_quadratic_complement_split(profile, equations, W, A, B, P, Q, c, d)
    print("cubic with a quadratic complement: moving determinants or Schur obstructions")


def check_quadratic_complement_split(profile, equations, W, A, B, P, Q, c, d):
    """Check the singular endpoints while fixing the incoming W line."""
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    for index, projector in enumerate((s.diag(0, 1), s.diag(1, 0), s.Matrix([[0, 0], [1, 1]]))):
        base = {**dict(zip(A, s.eye(2)-projector)), **dict(zip(B, projector))}
        top, bottom = P[0, :], P[1, :]
        zero_rows = ({}, dict.fromkeys(bottom, 0), dict.fromkeys(top, 0))[index]
        moving_zero = (dict.fromkeys(bottom, 0), dict.fromkeys(P, 0), dict.fromkeys(P, 0))[index]
        assert_localized_implications(equations, {**base, **dict(zip(Q, -P)), c: 1}, d,
                                      list(moving_zero))
        moving_p = P.xreplace(moving_zero)
        moving = {**base, **moving_zero, **dict(zip(Q, -moving_p)), c: 1}
        assert all(s.expand(poly.xreplace(moving)) == 0 for poly in equations)

        fixed_u = {**base, **zero_rows, **dict(zip(Q, -P.xreplace(zero_rows))), c: 1, d: 0}
        if zero_rows:
            assert_localized_implications(equations, {**base, **dict(zip(Q, -P)), c: 1, d: 0},
                                          1, list(zero_rows))
        fixed_v = {**base, **dict(zip(Q, -P)), c: 0, d: 1}
        for sub in (fixed_u, fixed_v):
            assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() < bound
                       for bound, rows in endomorphisms)


def check_two_column_complement_cubic():
    profile = TWO_COLUMN_COMPLEMENT_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    c, d = U[4, 4], V[4, 4]
    P, Q = U[2:4, :2], V[2:4, :2]
    A, B = U[2:4, 2:4], V[2:4, 2:4]
    assert W.todok() == {(0, 0): 1, (1, 1): 1, (2, 4): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(c*u+d*v)*(u*A+v*B).det()) == 0

    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys(P, 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys(Q, 0)}
    assert_localized_implications(equations, {**unit_a, c: 0, d: 1}, 1, [1])
    def minors(matrix):
        return [matrix[:, [i, j]].det() for i, j in combinations(range(matrix.cols), 2)]

    assert_localized_implications(equations, {**unit_a, c: 1}, 1,
                                  [d, *minors(Q.row_join(B[:, 0]))])
    assert_localized_implications(equations, {**unit_b, c: 1}, 1, list(P[1, :]))
    assert_localized_implications(equations, {**unit_b, c: 0, d: 1}, 1, minors(P.row_join(A)))
    zero_bottom = dict.fromkeys(P[1, :], 0)
    assert all(len(s.Poly(poly.xreplace({**unit_b, **zero_bottom, c: 1}), d).monoms()) <= 1
               for poly in equations)

    x, y, z, h, f, g = s.symbols("x y z h f g")
    column = s.Matrix([f, g])
    for sub in (
        {**unit_a, c: 1, d: 0, **dict(zip(Q.row_join(B[:, 0]), column*s.Matrix([[x, y, z]])))},
        {**unit_b, c: 1, d: 0, **zero_bottom},
        {**unit_b, c: 0, d: 1, **dict(zip(P.row_join(A), column*s.Matrix([[x, y, z, h]])))},
    ):
        assert all(s.expand(poly.xreplace(sub)) == 0 for poly in equations)

    check_quadratic_complement_split(profile, equations, W, A, B, P, Q, c, d)
    print("two-column cubic complement: moving determinants or Schur obstructions")


def check_bordered_complement_cubic():
    profile = BORDERED_COMPLEMENT_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[1, 0], V[1, 0]
    X, Y = U[1, 1:3], V[1, 1:3]
    P, Q = U[2:4, 0], V[2:4, 0]
    A, B = U[2:4, 1:3], V[2:4, 1:3]
    e, c = U[4, 3:5]
    f, d = V[4, 3:5]
    assert W.todok() == {(0, 0): 1, (1, 3): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(c*u+d*v)*(u*A+v*B).det()) == 0

    first_tail = {e: 0, c: 1}
    second_tail = {c: 0, f: 0, d: 1}
    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys([*P, *X], 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys([*Q, *Y], 0)}
    split = {**dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1))),
             **dict(zip(Q, -P)), **dict(zip(Y, -X))}
    for tail in (first_tail, second_tail):
        assert_localized_implications(equations, {**unit_b, **tail}, 1, [1])
    assert_localized_implications(
        equations, {**unit_a, **first_tail}, 1,
        [*Q, d*(a-b), *(d*y for y in Y), *(a*f*y for y in Y), B.det(),
         *(Y.col_join(B[i, :]).det() for i in range(2))],
    )
    assert_localized_implications(equations, {**unit_a, **second_tail}, 1,
                                  [*Y, a-b, B.det(), *(e*q for q in Q)])
    assert_localized_implications(equations, {**split, **first_tail}, 1, [*P, X[0]])
    assert_localized_implications(equations, {**split, **second_tail}, 1,
                                  [X[0], *(e*p for p in P), P[1]*X[1]])

    x, y, h, j, k = s.symbols("x y h j k")
    row = s.Matrix([[x, y]])
    rank_one = dict(zip(B, s.Matrix([h, j])*row))
    zero_yq = dict.fromkeys([*Y, *Q], 0)
    families = [
        {**unit_a, **first_tail, **rank_one, **zero_yq, b: a},
        {**unit_a, **first_tail, **rank_one, **zero_yq, d: 0},
        {**unit_a, **second_tail, **rank_one, **zero_yq, b: a},
        {**unit_a, **second_tail, **rank_one, **dict.fromkeys(Y, 0), e: 0, b: a},
        {**split, **first_tail, **dict.fromkeys([*P, *Q], 0), X[0]: 0, Y[0]: 0},
    ]
    for head in ({a: 0}, {f: 0}):
        families.append({**unit_a, **first_tail, **rank_one, **dict.fromkeys(Q, 0),
                         **dict(zip(Y, k*row)), d: 0, **head})
    for sub in families:
        assert all(s.expand(poly.xreplace(sub)) == 0 for poly in equations)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (1, 10, 16, 6)
    for zero in (dict.fromkeys(P, 0), {e: 0, P[1]: 0}, {e: 0, X[1]: 0}):
        zero = {**zero, X[0]: 0}
        sub = {**{key: value.xreplace(zero) for key, value in split.items()}, **second_tail, **zero}
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() < bound
                   for bound, rows in endomorphisms)
    print("bordered cubic complement: moving determinants or Schur obstructions")


def check_full_w_cubic():
    profile = FULL_W_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:3, 0], V[:3, 0]
    A, B = U[3:5, 1:4], V[3:5, 1:4]
    P, Q = U[3:5, 4], V[3:5, 4]
    F, R, G, T = A[0, :], A[1, :], B[0, :], B[1, :]
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 3): 1}
    k, ell, mu, u, v, w = s.symbols("k ell mu u v w")

    def put(entries, values):
        return dict(zip(entries, values))

    heads = [
        {**put(X, (1, 0, 0)), **put(Y, (0, 1, 0))},
        {**put(X, (1, 0, 0)), **put(Y, (k, 0, 0))},
        {**dict.fromkeys(X, 0), **put(Y, (1, 0, 0))},
    ]
    tails = [
        {**put(P, (1, 0)), **put(Q, (0, 1)), **dict.fromkeys(F, 0)},
        {**put(P, (1, 0)), **put(Q, (ell, 0)), **dict.fromkeys(F, 0)},
        {**dict.fromkeys(P, 0), **put(Q, (1, 0)), **dict.fromkeys(G, 0)},
    ]

    def sub(i, j, extra=None):
        extra = extra or {}
        base = {**heads[i], **tails[j]}
        return {**{x: s.sympify(y).xreplace(extra) for x, y in base.items()}, **extra}

    for i, j, invert, conclusions in (
        (0, 0, 1, [1]),
        (0, 2, 1, [1]),
        (0, 1, 1, [ell, R[1], G[0], T[0]]),
        (1, 0, 1, [*R, G[0]]),
        (2, 0, 1, list(R)),
        (1, 1, R[0], list(T-k*R)),
        (1, 1, T[0], [ell]),
        (1, 2, 1, [T[0]]),
        (1, 2, k*R[0], [F[:, [0, j]].col_join(R[:, [0, j]]).det() for j in (1, 2)]),
        (2, 1, 1, [R[0]]),
        (2, 1, T[0], list(R)),
        (2, 2, R[0], [F[:, [0, j]].col_join(R[:, [0, j]]).det() for j in (1, 2)]),
    ):
        assert_localized_implications(equations, sub(i, j), invert, conclusions)
    assert_localized_implications(equations, sub(1, 1, {R[0]: 0}), T[0], list(R[1:]))

    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    for i, j, factor in (
        (1, 1, -(u+k*v)*(u+ell*v)*(u*R[0]+v*T[0])),
        (2, 1, -v*(u+ell*v)*(u*R[0]+v*T[0])),
        (1, 2, -v*(u+k*v)*(u*R[0]+v*T[0])),
    ):
        assert s.expand(determinant.xreplace(sub(i, j))-w**2*factor) == 0

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (10, 17, 1)
    for i, j, extra in (
        (0, 1, {ell: 0, R[1]: 0, G[0]: 0, T[0]: 0}),
        (1, 0, {**dict.fromkeys(R, 0), G[0]: 0}),
        (2, 0, dict.fromkeys(R, 0)),
        (1, 1, put(T, k*R)),
        (1, 1, {**dict.fromkeys(R, 0), ell: 0}),
        (1, 2, {T[0]: 0, **put(F, mu*R)}),
        (1, 2, {T[0]: 0, k: 0}),
        (2, 1, dict.fromkeys(R, 0)),
        (2, 2, {R[0]: 0}),
        (2, 2, put(F, mu*R)),
    ):
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub(i, j, extra))).rank() < bound
                   for bound, rows in endomorphisms)
    print("cubic with rank-three W: all head and tail forms violate the Schur condition")


def check_dual_full_w_cubic():
    profile = DUAL_FULL_W_CUBIC_PROFILE
    blocks, _, (original_u, original_v, _), original_w, _, equations = chart(profile)
    reverse = s.eye(5)[:, ::-1]
    original_net = (original_u, original_v, original_w)
    U, V, W = [(reverse*M.T*reverse)[:, [0, 2, 3, 4, 1]] for M in original_net]
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 3): 1}
    X, Y = U[:3, 0], V[:3, 0]
    A, B = U[3:5, 1:4], V[3:5, 1:4]
    P, Q = U[3:5, 4], V[3:5, 4]
    F, R, G, T = A[0, :], A[1, :], B[0, :], B[1, :]
    k, ell, u, v, w = s.symbols("k ell u v w")

    def put(entries, values):
        return dict(zip(entries, values))

    heads = [
        {**put(X, (1, 0, 0)), **put(Y, (0, 1, 0))},
        {**put(X, (1, 0, 0)), **put(Y, (k, 0, 0))},
        {**dict.fromkeys(X, 0), **put(Y, (1, 0, 0))},
    ]
    tails = [
        {**put(P, (1, 0)), **put(Q, (0, 1)), **dict.fromkeys(F, 0)},
        {**put(P, (1, 0)), **put(Q, (ell, 0)), **dict.fromkeys(F, 0)},
        {**dict.fromkeys(P, 0), **put(Q, (1, 0)), **dict.fromkeys(G, 0)},
    ]

    def sub(i, j, extra=None):
        extra = extra or {}
        base = {**heads[i], **tails[j]}
        return {**{x: s.sympify(y).xreplace(extra) for x, y in base.items()}, **extra}

    minor = F.col_join(R).col_join(T).det()
    for i, j, invert, conclusions in (
        (0, 0, 1, [1]), (0, 1, 1, [1]), (0, 2, 1, [1]),
        (1, 0, 1, [1]), (2, 0, 1, [1]),
        (1, 2, 1, [T[0]-k*R[0]]),
        (1, 2, k*R[0], [minor]),
        (2, 2, R[0], [minor]),
        (2, 2, F[0], [minor]),
    ):
        assert_localized_implications(equations, sub(i, j), invert, conclusions)

    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    for i, j, factor in (
        (1, 1, -(u+k*v)*(u+ell*v)*(u*R[0]+v*T[0])),
        (2, 1, -v*(u+ell*v)*(u*R[0]+v*T[0])),
        (1, 2, -v*(u+k*v)*(u*R[0]+v*T[0])),
        (2, 2, -v**2*(u*R[0]+v*T[0])),
    ):
        assert s.expand(determinant.xreplace(sub(i, j))-w**2*factor) == 0
    for i in (1, 2):
        upper = {s.expand(poly.xreplace(sub(i, 1))) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in upper)), key=str)
        fixed = [poly.xreplace({ell: 0}) for poly in upper]
        basis = s.groebner(fixed, *variables, order="grevlex")
        original = s.groebner(upper, *variables, order="grevlex")
        assert all(basis.reduce(poly)[1] == 0 for poly in upper)
        assert all(original.reduce(poly)[1] == 0 for poly in fixed)

    m, n, x, y, g, h = s.symbols("m n x y g h")
    S = s.Matrix([[0, x, y]])
    moving = sub(1, 2, {**put(F, m*R+n*S), **put(T, k*R+S)})
    assert all(s.expand(poly.xreplace(moving)) == 0 for poly in equations)
    moving_zero = sub(1, 2, {**put(F, m*R+s.Matrix([[0, x, y]])), **put(T, k*R)})
    assert all(s.expand(poly.xreplace(moving_zero)) == 0 for poly in equations)
    independent_rows = sub(2, 2, put(F, g*R+h*T))
    assert all(s.expand(poly.xreplace(independent_rows)) == 0 for poly in equations)
    # The upper equations vanish on all matrices of rank at most two.
    for row, others in ((R, (F, T)), (T, (F, R))):
        family = sub(2, 2, put(row, g*others[0]+h*others[1]))
        assert all(s.expand(poly.xreplace(family)) == 0 for poly in equations)

    for fixed in (sub(1, 2, {k: 0, T[0]: 0}), sub(2, 2, {F[0]: 0, R[0]: 0})):
        assert all(s.expand(poly.xreplace(fixed)) == 0 for poly in equations)
        assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                     for block in blocks) == profile[3]
        assert second_differential_rank([M.xreplace(fixed) for M in original_net]) == 20
    print("dual cubic with rank-three W: moving determinants or differential rank 20")


def check_jordan_complement_cubic():
    profile = JORDAN_COMPLEMENT_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[1, 0], V[1, 0]
    P, Q = U[2:, 1], V[2:, 1]
    A, B = U[2:, 2:], V[2:, 2:]
    assert W.todok() == {(0, 0): 1, (1, 1): 1}
    u, v, w, z = s.symbols("u v w z")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w**2*(u*A+v*B).det()) == 0

    unit_a = {**dict(zip(A, s.eye(3))), **dict.fromkeys(P, 0)}
    unit_b = {**dict(zip(B, s.eye(3))), **dict.fromkeys(Q, 0)}
    heads = ({a: 1}, {a: 0, b: 1})
    for head in heads:
        assert_localized_implications(equations, {**unit_a, **head}, 1, [1])
    assert_localized_implications(equations, {**unit_b, **heads[1]}, 1, [1])
    full_a = P.row_join(A)
    minors = [full_a[:, list(cols)].det() for cols in combinations(range(4), 3)]
    assert_localized_implications(equations, {**unit_b, **heads[0]}, 1, [b-1, *minors])
    left = s.Matrix(3, 2, s.symbols("L:6"))
    right = s.Matrix(2, 4, s.symbols("K:8"))
    family = {**unit_b, a: 1, b: 1, **dict(zip(full_a, left*right))}
    assert all(s.expand(poly.xreplace(family)) == 0 for poly in equations)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (3, 4, 22, 4)
    for t in (1, 2):
        k = s.Rational(1, t)
        diagonal = s.diag(0, k, z)
        forms = (diagonal, s.Matrix([[0, 0, 1], [0, k, 0], [0, 0, 0]]),
                 s.Matrix([[0, 0, 0], [0, k, 1], [0, 0, k]]))
        for head in heads:
            for matrix, condition in zip(forms, (Q[1]*(z-k), Q[1], Q[2])):
                sub = {**head, **dict(zip(A, s.eye(3)-t*matrix)), **dict(zip(B, matrix)),
                       **dict(zip(P, -t*Q))}
                assert_localized_implications(equations, sub, 1, [condition])
            moving = {**head, **dict(zip(A, s.eye(3)-t*diagonal)), **dict(zip(B, diagonal)),
                      **dict(zip(P, (-t*Q).xreplace({Q[1]: 0}))), Q[1]: 0}
            assert all(s.expand(poly.xreplace(moving)) == 0 for poly in equations)
            assert s.expand(determinant.xreplace(moving)-k*w**2*u*v*((1-t*z)*u+z*v)) == 0
            for matrix, zero_q in ((s.diag(0, k, k), {}), (forms[1], {Q[1]: 0}),
                                   (forms[2], {Q[2]: 0})):
                sub = {**head, **dict(zip(A, s.eye(3)-t*matrix)), **dict(zip(B, matrix)),
                       **dict(zip(P, (-t*Q).xreplace(zero_q))), **zero_q}
                assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(sub)).rank() < bound
                           for bound, rows in endomorphisms)
    print("cubic Jordan complement: moving determinants or Schur obstructions")


def check_middle_rank_two_cubic():
    profile = MIDDLE_RANK_TWO_CUBIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    P, Q = U[1:3, 0], V[1:3, 0]
    X, Y = U[1:3, 1], V[1:3, 1]
    A, B = U[3:5, 2:4], V[3:5, 2:4]
    R, T = U[3:5, 4], V[3:5, 4]
    x, y = A[1, :]
    z, j = B[1, :]
    g = B[0, 0]
    e, f = A[0, :]
    p = P[1]
    q, r = Q
    ell, u, v, w = s.symbols("ell u v w")
    assert W.todok() == {(0, 0): 1, (1, 2): 1, (2, 3): 1}
    assert_localized_implications(equations, {}, 1, list(Y))
    head = {X[0]: 1, X[1]: 0, **dict.fromkeys(Y, 0), P[0]: 0}
    tails = (
        {R[0]: 1, R[1]: 0, T[0]: 0, T[1]: 1, e: 0, f: 0},
        {R[0]: 1, R[1]: 0, T[0]: ell, T[1]: 0, e: 0, f: 0},
        {R[0]: 0, R[1]: 0, T[0]: 1, T[1]: 0, **dict.fromkeys(B[0, :], 0)},
    )

    def sub(i, extra=None):
        extra = extra or {}
        base = {**head, **tails[i]}
        return {**{a: s.sympify(b).xreplace(extra) for a, b in base.items()}, **extra}

    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    for i, factor in enumerate((u*(x*u**2+z*u*v-g*v**2), u*(u+ell*v)*(x*u+z*v),
                                u*v*(x*u+z*v))):
        assert s.expand(determinant.xreplace(sub(i))-w**2*factor) == 0
    tail_condition = p*j-x*q-y*r
    for i, invert, conclusions in (
        (0, 1, [x, y, g*(p-r)]),
        (1, x, [z, j, x*q+y*r]),
        (1, z, [x, y, ell*(p-r)]),
        (2, z, [p-r, A.det()]),
        (2, 1, [A.det()*tail_condition]),
    ):
        assert_localized_implications(equations, sub(i), invert, conclusions)

    c0, c1, d0, d1 = s.symbols("c0 c1 d0 d1")
    for family in (
        sub(0, {x: 0, y: 0, r: p}),
        sub(1, {z: 0, j: 0, q: -y*r/x}),
        sub(1, {x: 0, y: 0, r: p}),
        sub(2, {**dict(zip(A, s.Matrix([c0, c1])*s.Matrix([[d0, d1]]))), r: p}),
    ):
        assert all(s.cancel(poly.xreplace(family)) == 0 for poly in equations)

    non_schur = sub(2, {z: 0, f: e*y/x})
    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(non_schur)).rank() < bound
               for bound, rows in endomorphisms)
    for fixed, rank in (
        (sub(0, {x: 0, y: 0, g: 0}), 20),
        (sub(1, {x: 0, y: 0, ell: 0}), 20),
        (sub(2, {z: 0, q: (p*j-y*r)/x}), 22),
    ):
        assert all(s.cancel(poly.xreplace(fixed)) == 0 for poly in equations)
        assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(fixed)).rank()
                     for block in blocks) == profile[3]
        assert second_differential_rank([N.xreplace(fixed) for N in (U, V, W)]) == rank
    print("rank-two middle arrow cubic: moving determinants, non-Schur branch or differential rank at most 22")


def check_middle_rank_two_companion():
    profile = MIDDLE_RANK_TWO_COMPANION_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    P, Q = U[1:3, 0], V[1:3, 0]
    X, Y = U[1:3, 1], V[1:3, 1]
    A, B = U[3:5, 2:4], V[3:5, 2:4]
    R, T = U[3:5, 4], V[3:5, 4]
    x, y = A[1, :]
    z, j = B[1, :]
    g, h = B[0, :]
    e, f = A[0, :]
    s0, p = P
    q, r = Q
    k, ell, u, v, w = s.symbols("k ell u v w")
    assert W.todok() == {(0, 0): 1, (1, 2): 1, (2, 3): 1}
    heads = (
        {X[0]: 1, X[1]: 0, Y[0]: 0, Y[1]: 1, s0: 0},
        {X[0]: 1, X[1]: 0, Y[0]: k, Y[1]: 0, s0: 0},
        {**dict.fromkeys(X, 0), Y[0]: 1, Y[1]: 0, q: 0},
    )
    tails = (
        {R[0]: 1, R[1]: 0, T[0]: 0, T[1]: 1, e: 0, f: 0},
        {R[0]: 1, R[1]: 0, T[0]: ell, T[1]: 0, e: 0, f: 0},
        {R[0]: 0, R[1]: 0, T[0]: 1, T[1]: 0, **dict.fromkeys(B[0, :], 0)},
    )

    def sub(i, t, extra=None):
        extra = extra or {}
        base = {**heads[i], **tails[t]}
        return {**{a: s.sympify(b).xreplace(extra) for a, b in base.items()}, **extra}

    for i, t, extra, invert, conclusions in (
        (0, 0, {}, 1, [1]), (0, 2, {}, 1, [1]),
        (0, 1, {}, 1, [ell, y, z, g, x*j, x*q, j*p]),
        (1, 0, {}, 1, [x, y, g, p-r, r*h]),
        (1, 1, {}, x, [z-k*x, j-k*y, x*q-(k-1)*y*r]),
        (1, 1, {}, k*x, [ell, p-r, r*(g*y-h*x)]),
        (1, 1, {k: 0}, x, [ell*(p-r), g*(p-r)]),
        (1, 1, {x: 0}, z, [y, ell, p-r, r*(g*j-h*z)]),
        (1, 2, {}, 1, [z, p-r, r*j]),
        (1, 2, {}, k*x, [A.det()]),
        (1, 2, {k: 0}, 1, [A.det()*(x*q+y*r)]),
        (2, 0, {}, 1, [x, y, p-r, s0*g+r*h]),
        (2, 1, {}, 1, [x]),
        (2, 1, {x: 0}, z, [y, ell*(p-r), ell*(s0*z+r*j)]),
        (2, 2, {}, 1, [p-r, s0*z+r*j, x*A.det(), y*r*A.det()]),
    ):
        assert_localized_implications(equations, sub(i, t, extra), invert, conclusions)

    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    for i, t, factor in (
        (0, 1, (u+ell*v)*(x*u**2+(y+z)*u*v+j*v**2)),
        (1, 0, (u+k*v)*(x*u**2+z*u*v-g*v**2)),
        (1, 1, (u+ell*v)*(u+k*v)*(x*u+z*v)),
        (1, 2, v*(u+k*v)*(x*u+z*v)),
        (2, 0, v*(x*u**2+z*u*v-g*v**2)),
        (2, 1, v*(u+ell*v)*(x*u+z*v)),
        (2, 2, v**2*(x*u+z*v)),
    ):
        assert s.expand(determinant.xreplace(sub(i, t))-w**2*factor) == 0

    L, M, N, O, C0, C1, D0, D1 = s.symbols("L M N O C0 C1 D0 D1")
    for family in (
        sub(1, 0, {x: 0, y: 0, g: 0, p: r, h: 0}),
        sub(1, 0, {x: 0, y: 0, g: 0, p: 0, r: 0}),
        sub(1, 1, {z: k*x, j: k*y, ell: 0, q: 0, p: 0, r: 0}),
        sub(1, 1, {z: k*x, j: k*y, ell: 0, q: (k-1)*y*r/x, p: r, h: g*y/x}),
        sub(1, 1, {k: 0, z: 0, j: 0, q: -y*r/x, p: r}),
        sub(1, 1, {x: 0, y: 0, ell: 0, p: r, h: g*j/z}),
        sub(1, 1, {x: 0, y: 0, ell: 0, p: 0, r: 0}),
        sub(1, 2, {z: 0, p: 0, r: 0, f: e*y/x}),
        sub(1, 2, {z: 0, p: r, j: 0, f: e*y/x}),
        sub(2, 0, {x: 0, y: 0, p: L*N, r: L*N, s0: L*M, g: -O*N, h: O*M}),
        sub(2, 1, {x: 0, y: 0, p: r, s0: -r*j/z}),
        sub(2, 2, {p: L*N, r: L*N, s0: L*M, z: -O*N, j: O*M,
                   **dict(zip(A, s.Matrix([C0, C1])*s.Matrix([[D0, D1]])))}),
    ):
        assert all(s.cancel(poly.xreplace(family)) == 0 for poly in equations)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (2, 9, 13, 4)
    for fixed in (
        sub(0, 1, {ell: 0, y: 0, z: 0, g: 0, j: 0, q: 0}),
        sub(0, 1, {ell: 0, x: 0, y: 0, z: 0, g: 0, p: 0}),
        sub(1, 1, {k: 0, ell: 0, z: 0, j: 0, g: 0, q: -y*r/x}),
        sub(1, 2, {k: 0, z: 0, p: 0, r: 0, q: 0}),
        sub(1, 2, {k: 0, z: 0, p: r, j: 0, q: -y*r/x}),
        sub(2, 1, {ell: 0, x: 0, y: 0}),
        sub(2, 2, {x: 0, p: 0, r: 0, s0: 0}),
    ):
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(fixed)).rank() < bound
                   for bound, rows in endomorphisms)
    print("rank-two middle arrow companion: moving determinants or Schur obstructions")


def check_rank_one_middle_moving_cubic():
    profile = RANK_ONE_MIDDLE_MOVING_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[2, :2], V[2, :2]
    A, B = U[3:5, 3:5], V[3:5, 3:5]
    P, Q = U[3:5, 2], V[3:5, 2]
    u, v, w = s.symbols("u v w")
    assert W.todok() == {(0, 0): 1, (1, 2): 1}
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w**2*(X[1]*u+Y[1]*v)*(u*A+v*B).det()) == 0

    wedge = X.col_join(Y).det()
    for unit, other, zero, remaining in ((A, B, P, Q), (B, A, Q, P)):
        normal = {**dict(zip(unit, s.eye(2))), **dict.fromkeys(zero, 0)}
        assert_localized_implications(equations, normal, 1, list(remaining))
        if unit == A:
            assert_localized_implications(equations, normal, 1, [wedge])
        else:
            assert_localized_implications(equations, normal, other.det(), [wedge])
        normal.update(dict.fromkeys(remaining, 0))
        reduced = {s.expand(poly.xreplace(normal)) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in reduced)), key=str)
        det_other = s.Poly(other.det(), *variables)
        head_wedge = s.Poly(wedge, *variables)
        for poly in reduced:
            poly = s.Poly(poly, *variables)
            if poly.is_zero or not set(other).intersection(poly.as_expr().free_symbols):
                continue
            if not poly.rem(head_wedge):
                if unit == B:
                    assert not poly.rem(det_other)
                continue
            quotient, remainder = poly.div(det_other)
            assert not remainder and not set(other).intersection(quotient.as_expr().free_symbols)

    split = {**dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1)))}
    assert_localized_implications(equations, {**split, **dict(zip(Q, -P))}, 1, list(P))
    assert all(s.expand(poly.xreplace({**split, **dict.fromkeys([*P, *Q], 0)})) == 0
               for poly in equations)
    print("rank-one middle arrow cubic: all regular pencils lie in moving determinant families")


def check_rank_one_middle_companion_cubic():
    profile = RANK_ONE_MIDDLE_COMPANION_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    A, B = U[3:5, 3:5], V[3:5, 3:5]
    P, Q = U[3:5, 2], V[3:5, 2]
    a, b, c, d = U[1:3, :2]
    e, f, g, h = V[1:3, :2]
    p, q = P
    assert W.todok() == {(0, 0): 1, (1, 2): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w**2*(d*u+h*v)*(u*A+v*B).det()) == 0

    first = {b: 0, c: 0, d: 1}
    second = {d: 0, f: 0, g: 0, h: 1}
    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys(P, 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys(Q, 0)}
    split = {**dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1))),
             **dict(zip(Q, -P))}
    assert_localized_implications(equations, {**first, **unit_b}, 1, [1])
    for tail in (unit_a, split):
        upper = {s.expand(poly.xreplace({**first, **tail})) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in upper)), key=str)
        fixed = [poly.xreplace({h: 0}) for poly in upper]
        basis = s.groebner(fixed, *variables, order="grevlex")
        original = s.groebner(upper, *variables, order="grevlex")
        assert all(basis.reduce(poly)[1] == 0 for poly in upper)
        assert all(original.reduce(poly)[1] == 0 for poly in fixed)

    assert_localized_implications(equations, {**second, **unit_a}, 1,
                                  [c, (a-e)*B.det()])
    joined = Q.row_join(B)
    minors = [joined[:, [i, j]].det() for i, j in ((0, 1), (0, 2), (1, 2))]
    assert_localized_implications(equations, {**second, **unit_a}, b, minors)
    assert_localized_implications(equations, {**second, **unit_b}, 1, [c, a-e, b])
    assert_localized_implications(equations, {**second, **split}, 1, [b*p, c*b, c*q])

    x, y, z, r, t = s.symbols("x y z r t")
    column = s.Matrix([r, t])
    for family in (
        {**second, **unit_a, c: 0, **dict(zip(joined, column*s.Matrix([[x, y, z]])))},
        {**second, **unit_a, c: 0, b: 0, e: a},
        {**second, **unit_a, c: 0, b: 0, **dict(zip(B, column*s.Matrix([[x, y]])))},
        {**second, **unit_b, c: 0, e: a, b: 0},
    ):
        assert all(s.expand(poly.xreplace(family)) == 0 for poly in equations)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (2, 9, 15, 7)
    for zero in ({c: 0, p: 0}, {b: 0, q: 0}, {b: 0, c: 0}):
        fixed = {**{key: s.sympify(value).xreplace(zero) for key, value in split.items()},
                 **second, **zero}
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(fixed)).rank() < bound
                   for bound, rows in endomorphisms)
    print("rank-one middle arrow companion: moving determinants or Schur obstructions")


def check_rank_one_middle_final_cubic():
    profile = RANK_ONE_MIDDLE_FINAL_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    A, B = U[3:5, 3:5], V[3:5, 3:5]
    P, Q = U[3:5, 2], V[3:5, 2]
    _, b, c, d = U[1:3, :2]
    _, f, g, h = V[1:3, :2]
    first = {b: 0, c: 0, d: 1}
    second = {d: 0, f: 0, g: 0, h: 1}
    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys(P, 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys(Q, 0)}
    split = {**dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1))),
             **dict(zip(Q, -P))}
    assert W.todok() == {(0, 0): 1, (1, 2): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w**2*(d*u+h*v)*(u*A+v*B).det()) == 0
    for head in (first, second):
        assert_localized_implications(equations, {**head, **unit_a}, 1, [1])
    for tail in (unit_b, split):
        upper = {s.expand(poly.xreplace({**first, **tail})) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in upper)), key=str)
        fixed = [poly.xreplace({h: 0}) for poly in upper]
        basis = s.groebner(fixed, *variables, order="grevlex")
        original = s.groebner(upper, *variables, order="grevlex")
        assert all(basis.reduce(poly)[1] == 0 for poly in upper)
        assert all(original.reduce(poly)[1] == 0 for poly in fixed)

    joined = P.row_join(A)
    minors = [joined[:, [i, j]].det() for i, j in ((0, 1), (0, 2), (1, 2))]
    assert_localized_implications(equations, {**second, **unit_b}, 1, minors)
    assert_localized_implications(equations, {**second, **unit_b}, c, [*joined, b])
    assert_localized_implications(equations, {**second, **split}, 1, [c, P[1]])
    x, y, z, r, t = s.symbols("x y z r t")
    moving = {**second, **unit_b, c: 0,
              **dict(zip(joined, s.Matrix([r, t])*s.Matrix([[x, y, z]])))}
    assert all(s.expand(poly.xreplace(moving)) == 0 for poly in equations)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (2, 9, 15, 7)
    for tail, zero in ((unit_b, {b: 0, **dict.fromkeys(joined, 0)}),
                       (split, {c: 0, P[1]: 0})):
        fixed = {**{key: s.sympify(value).xreplace(zero) for key, value in tail.items()},
                 **second, **zero}
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(fixed)).rank() < bound
                   for bound, rows in endomorphisms)
    print("rank-one middle arrow final cubic: moving determinants or Schur obstructions")


def check_both_bordered_cubic():
    profile = BOTH_BORDERED_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[:2, 0]
    c, d = V[:2, 0]
    m, n = U[2, 1], V[2, 1]
    X, Y = U[2, 2:4], V[2, 2:4]
    P, Q = U[3:5, 1], V[3:5, 1]
    A, B = U[3:5, 2:4], V[3:5, 2:4]
    assert W.todok() == {(0, 1): 1, (2, 4): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w**2*(b*u+d*v)*(u*A+v*B).det()) == 0

    first = {a: 0, b: 1}
    second = {b: 0, c: 0, d: 1}
    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys([*P, *X], 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys([*Q, *Y], 0)}
    split = {**dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1))),
             **dict(zip(Q, -P)), **dict(zip(Y, -X))}
    for tail in (unit_a, unit_b, split):
        upper = {s.expand(poly.xreplace({**first, **tail})) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in upper)), key=str)
        special = [poly.xreplace({d: 0}) for poly in upper]
        basis = s.groebner(special, *variables, order="grevlex")
        original = s.groebner(upper, *variables, order="grevlex")
        assert all(basis.reduce(poly)[1] == 0 for poly in upper)
        assert all(original.reduce(poly)[1] == 0 for poly in special)

    assert_localized_implications(equations, {**second, **unit_a}, 1,
                                  [m-n, *Y, *Q, a*n*B.det()])
    assert_localized_implications(equations, {**second, **unit_b}, 1, [*P, a*n])
    assert_localized_implications(equations, {**second, **unit_b}, A.det(), [m-n, *X])
    assert_localized_implications(equations, {**second, **split}, 1, list(P))

    r, s0, t, l = s.symbols("r s0 t l")
    rank_one = s.Matrix([r, s0])*s.Matrix([[t, l]])
    for family in (
        {**second, **unit_a, **dict.fromkeys([*Y, *Q], 0), a: 0, n: m},
        {**second, **unit_a, **dict.fromkeys([*Y, *Q], 0), m: 0, n: 0},
        {**second, **unit_a, **dict.fromkeys([*Y, *Q], 0), n: m, **dict(zip(B, rank_one))},
        {**second, **unit_b, **dict.fromkeys(P, 0), a: 0, **dict(zip(A, rank_one))},
        {**second, **unit_b, **dict.fromkeys(P, 0), n: 0, **dict(zip(A, rank_one))},
        {**second, **unit_b, **dict.fromkeys([*P, *X], 0), a: 0, n: m},
        {**second, **unit_b, **dict.fromkeys([*P, *X], 0), m: 0, n: 0},
    ):
        assert all(s.expand(poly.xreplace(family)) == 0 for poly in equations)

    fixed = {**split, **second, **dict.fromkeys([*P, *Q], 0)}
    (bound, rows), = graded_endomorphism_equations(*profile[:2], W, weight_only=1)
    assert bound == 6
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(fixed)).rank() == 5
    print("both-bordered cubic: moving determinants or fixed-branch Schur obstruction")


def check_both_bordered_companion_cubic():
    profile = BOTH_BORDERED_COMPANION_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    a, b = U[:2, 0]
    c, d = V[:2, 0]
    m, n = U[2, 1], V[2, 1]
    X, Y = U[2, 2:4], V[2, 2:4]
    P, Q = U[3:5, 1], V[3:5, 1]
    A, B = U[3:5, 2:4], V[3:5, 2:4]
    assert W.todok() == {(0, 1): 1, (2, 4): 1}
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant+w**2*(b*u+d*v)*(u*A+v*B).det()) == 0

    first = {a: 0, b: 1}
    second = {b: 0, c: 0, d: 1}
    unit_a = {**dict(zip(A, s.eye(2))), **dict.fromkeys([*P, *X], 0)}
    unit_b = {**dict(zip(B, s.eye(2))), **dict.fromkeys([*Q, *Y], 0)}
    split = {**dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1))),
             **dict(zip(Q, -P)), **dict(zip(Y, -X))}
    assert_localized_implications(equations, {**first, **unit_b}, 1, [1])
    for tail in (unit_a, split):
        upper = {s.expand(poly.xreplace({**first, **tail})) for poly in equations}
        variables = sorted(set().union(*(poly.free_symbols for poly in upper)), key=str)
        special = [poly.xreplace({d: 0}) for poly in upper]
        basis = s.groebner(special, *variables, order="grevlex")
        original = s.groebner(upper, *variables, order="grevlex")
        assert all(basis.reduce(poly)[1] == 0 for poly in upper)
        assert all(original.reduce(poly)[1] == 0 for poly in special)

    joined_b, joined_a = Q.row_join(B), P.row_join(A)

    def minors(matrix):
        return [matrix[:, [i, j]].det() for i, j in ((0, 1), (0, 2), (1, 2))]

    assert_localized_implications(equations, {**second, **unit_a}, 1, [m-n, *Y])
    assert_localized_implications(equations, {**second, **unit_a}, a, minors(joined_b))
    assert_localized_implications(equations, {**second, **unit_a}, a*n, list(B))
    assert_localized_implications(equations, {**second, **unit_b}, 1, [a])
    assert_localized_implications(equations, {**second, **unit_b}, A.det(), [m-n, *X])
    for entry in X:
        assert_localized_implications(equations, {**second, **unit_b}, entry, minors(joined_a))
    p, q = P
    x0, x1 = X
    assert_localized_implications(equations, {**second, **split}, 1, [x0*q, x1*q])
    assert_localized_implications(equations, {**second, **split}, a, [p, n, x0])

    r, s0, t, l, j = s.symbols("r s0 t l j")
    column = s.Matrix([r, s0])
    rank_one = column*s.Matrix([[t, l]])
    rank_one_joined = column*s.Matrix([[t, l, j]])
    for family in (
        {**second, **unit_a, **dict.fromkeys(Y, 0), a: 0, n: m},
        {**second, **unit_a, **dict.fromkeys(Y, 0), m: 0, n: 0,
         **dict(zip(joined_b, rank_one_joined))},
        {**second, **unit_b, a: 0, n: m, **dict.fromkeys(X, 0)},
        {**second, **unit_b, a: 0, **dict.fromkeys(X, 0), **dict(zip(A, rank_one))},
        {**second, **unit_b, a: 0, **dict(zip(joined_a, rank_one_joined))},
    ):
        assert all(s.expand(poly.xreplace(family)) == 0 for poly in equations)

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (1, 10, 16, 6)
    for base, extra in (
        (unit_a, {m: n, **dict.fromkeys([*Y, *B], 0)}),
        (split, {p: 0, n: 0, x0: 0, q: 0}),
        (split, {p: 0, n: 0, x0: 0, x1: 0}),
        (split, {a: 0, q: 0}),
        (split, {a: 0, x0: 0, x1: 0}),
    ):
        fixed = {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()},
                 **second, **extra}
        assert any(DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(fixed)).rank() < bound
                   for bound, rows in endomorphisms)
    print("both-bordered cubic companion: moving determinants or Schur obstructions")


def check_both_bordered_rank_two_cubic():
    profile = BOTH_BORDERED_RANK_TWO_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:2, 0], V[:2, 0]
    P, Q = U[3:5, 3], V[3:5, 3]
    A, B = U[3:5, 1:3], V[3:5, 1:3]
    F, R, G, T = A[0, :], A[1, :], B[0, :], B[1, :]
    N = V[2, 1:4]
    k, ell = s.symbols("k ell")
    assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 4): 1}

    def put(entries, values):
        return dict(zip(entries, values))

    independent = {**put(X, (1, 0)), **put(Y, (0, 1))}
    proportional = {**put(X, (1, 0)), **put(Y, (k, 0))}
    zero_x = {**dict.fromkeys(X, 0), **put(Y, (1, 0))}
    independent_tail = {**put(P, (1, 0)), **put(Q, (0, 1)), **dict.fromkeys(F, 0)}
    proportional_tail = {**put(P, (1, 0)), **put(Q, (ell, 0)), **dict.fromkeys(F, 0)}
    zero_p = {**dict.fromkeys(P, 0), **put(Q, (1, 0)), **dict.fromkeys(G, 0)}
    assert_localized_implications(equations, {**independent, **independent_tail}, 1, [1])
    assert_localized_implications(equations, {**independent, **zero_p}, 1, [1])
    mixed = {**independent, **proportional_tail}
    common = [ell, N[0], N[2], G[0], T[0]]
    assert_localized_implications(equations, mixed, 1, common)
    assert_localized_implications(equations, mixed, R[0], [G[1], T[1]])

    endomorphisms = tuple(graded_endomorphism_equations(*profile[:2], W))
    assert tuple(bound for bound, _ in endomorphisms) == (1, 10, 14, 3)
    for head, tail in product((proportional, zero_x),
                              (independent_tail, proportional_tail, zero_p)):
        matrix = s.Matrix(endomorphisms[-1][1]).xreplace({**head, **tail})
        assert DomainMatrix.from_Matrix(matrix).rank() == 2

    independent_fixed = {**mixed, **dict.fromkeys(common, 0), Q[0]: 0}
    for extra, expected in (({G[1]: 0, T[1]: 0}, 12), ({R[0]: 0}, 13)):
        matrix = s.Matrix(endomorphisms[2][1]).xreplace({**independent_fixed, **extra})
        assert DomainMatrix.from_Matrix(matrix).rank() == expected
    print("rank-two both-bordered cubic: every head and tail form violates the Schur condition")


def check_both_bordered_rank_two_boundary():
    profile = BOTH_BORDERED_RANK_TWO_FINAL_CUBIC_PROFILE
    _, _, (U, V, _), W, _, equations = chart(profile)
    X, Y = U[:2, 0], V[:2, 0]
    P, Q = U[3:5, 3], V[3:5, 3]
    F, R = U[3, 1:3], U[4, 1:3]
    G, T = V[3, 1:3], V[4, 1:3]
    m, p, a = U[2, 1:4]
    n, q, b = V[2, 1:4]
    g, h = G
    z, j = T
    k, ell, u, v, w = s.symbols("k ell u v w")

    def put(entries, values):
        return dict(zip(entries, values))

    heads = ({**put(X, (1, 0)), **put(Y, (k, 0))},
             {**dict.fromkeys(X, 0), **put(Y, (1, 0))})
    tails = (
        {**put(P, (1, 0)), **put(Q, (0, 1)), **dict.fromkeys(F, 0)},
        {**put(P, (1, 0)), **put(Q, (ell, 0)), **dict.fromkeys(F, 0)},
        {**dict.fromkeys(P, 0), **put(Q, (1, 0)), **dict.fromkeys(G, 0)},
    )
    bound, rows = tuple(graded_endomorphism_equations(*profile[:2], W))[-1]
    assert bound == 3
    for head, tail in product(heads, tails):
        assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace({**head, **tail})).rank() == 2

    normalized = {**put(X, (1, 0)), **put(Y, (0, 1)), **tails[0]}
    zeros = (*R, m, p, g)
    assert_localized_implications(equations, normalized, 1,
                                  [*zeros, n-b*z, q-a*h-b*j, h*z])
    substitution = {**normalized, **dict.fromkeys(zeros, 0), n: b*z, q: a*h+b*j}
    determinant = (u*U+v*V+w*W).xreplace(substitution).det(method="domain-ge")
    assert s.expand(determinant - w**2*v*(z*u**2+j*u*v-h*v**2)) == 0
    for zero in (h, z):
        assert all(s.expand(equation.xreplace(substitution).subs(zero, 0)) == 0
                   for equation in equations)
    print("rank-two both-bordered boundary: proportional heads and independent tails excluded")


def check_both_bordered_rank_two_zero_tail():
    profile = BOTH_BORDERED_RANK_TWO_FINAL_CUBIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    e, f = U[3, 1:3]
    r, d = U[4, 1:3]
    m, p, a = U[2, 1:4]
    n, q, _ = V[2, 1:4]
    z, j = V[4, 1:3]
    u, v, w = s.symbols("u v w")
    keys = (*U[:2, 0], *V[:2, 0], *U[3:5, 3], *V[3:5, 3], *V[3, 1:3])
    base = dict(zip(keys, (1, 0, 0, 1, 0, 0, 1, 0, 0, 0)))
    assert_localized_implications(equations, base, 1, [n, z])
    assert_localized_implications(equations, base, j, [e, r])
    assert_localized_implications(equations, base, j*d, [m, a])
    assert_localized_implications(equations, {**base, j: 0}, d,
                                  [a, d*m-r*(p-q), d*e-r*f])
    assert_localized_implications(equations, {**base, j: 0, d: 0}, r, [f])
    for sub, determinant in (
        ({**base, **dict.fromkeys((n, z, e, r, m, a), 0)}, w**2*v**2*(d*u+j*v)),
        ({**base, **dict.fromkeys((n, z, j, a), 0), m: r*(p-q)/d, e: r*f/d},
         w**2*u*v*(r*u+d*v)),
    ):
        assert all(s.cancel(equation.xreplace(sub)) == 0 for equation in equations)
        computed = (u*U+v*V+w*W).xreplace(sub).det(method="domain-ge")
        assert s.cancel(computed-determinant) == 0
    for zeros in ((n, z, e, r, d), (n, z, j, d, f)):
        sub = {**base, **dict.fromkeys(zeros, 0)}
        assert all(s.expand(equation.xreplace(sub)) == 0 for equation in equations)
        assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                     for block in blocks) == profile[3]
        assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == 22
    print("rank-two both-bordered zero first tail: moving determinants or differential rank 22")


def check_both_bordered_rank_two_proportional_tail():
    profile = BOTH_BORDERED_RANK_TWO_FINAL_CUBIC_PROFILE
    blocks, _, (U, V, _), W, _, equations = chart(profile)
    m, p, a = U[2, 1:4]
    n, q, b = V[2, 1:4]
    r, d = U[4, 1:3]
    g, h = V[3, 1:3]
    z, j = V[4, 1:3]
    ell, u, v, w = s.symbols("ell u v w")
    keys = (*U[:2, 0], *V[:2, 0], *U[3:5, 3], *V[3:5, 3], *U[3, 1:3])
    base = dict(zip(keys, (1, 0, 0, 1, 1, 0, ell, 0, 0, 0)))
    determinant = (u*U+v*V+w*W).xreplace(base).det(method="domain-ge")
    assert s.expand(determinant-w**2*(u+ell*v)*(r*u**2+(d+z)*u*v+j*v**2)) == 0
    assert_localized_implications(equations, {**base, r: 0}, d, [1])
    rr = {d: z, n: a*g+p}
    jj = {r: 0, d: 0, m: p}
    zz = {**jj, j: 0, ell: 0, b: 0, h: 0, m: q, p: q}
    rr_zero = {**rr, z: 0, d: 0, j: 0, h: 0, q: p, b: a*ell}
    jj_zero = {**jj, z: 0, g: 0, n: p, b: a*ell}
    rr_moving = {**rr, ell: 0, b: 0, j: z**2/r, h: g*z/r,
                 m: a*g+p+(p-q)*r/z}
    jj_moving = {**jj, ell: 0, b: 0, g: h*z/j, n: p+(q-p)*z/j}

    def normalize(extra):
        return {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()}, **extra}

    for initial, invert, solutions, additional in (
        ({}, r*z, rr_moving, ()),
        ({z: 0}, r, rr_zero, (ell*p,)),
        ({r: 0, d: 0}, j*z, jj_moving, ()),
        ({r: 0, d: 0, z: 0}, j, jj_zero, (ell*p,)),
        ({r: 0, d: 0, j: 0}, z, zz, ()),
    ):
        conclusions = [s.fraction(s.together(key-value))[0]
                       for key, value in solutions.items() if key not in initial]
        assert_localized_implications(equations, normalize(initial), invert,
                                      [*conclusions, *additional])

    for extra in (rr_moving, jj_moving, {**rr_zero, p: 0, q: 0, n: a*g},
                  {**jj_zero, p: 0, m: 0, n: 0}):
        assert all(s.cancel(equation.xreplace(normalize(extra))) == 0 for equation in equations)

    for extra, rank in ((rr_zero, 21), (jj_zero, 19), (zz, 21)):
        fixed = {ell: 0}
        sub = normalize({**{key: s.sympify(value).xreplace(fixed)
                            for key, value in extra.items()}, **fixed})
        assert all(s.expand(equation.xreplace(sub)) == 0 for equation in equations)
        assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                     for block in blocks) == profile[3]
        assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == rank
    print("rank-two both-bordered proportional tails: all nonzero branches excluded")


def check_last_cubic_invertible_first_endpoint():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    u, v, w = s.symbols("u v w")
    for ranks in ((0, 3, 7, 6, 2), (0, 4, 7, 6, 1)):
        constrained = ranks[1] == 4
        _, _, (U, V, _), W, _, equations = chart((x, y, (1, 1), ranks))
        assert W.todok() == {(0, 2): 1, (3, 4): 1}
        A, B = U[1:3, :2], V[1:3, :2]
        C, D = U[0, :2], V[0, :2]
        a, f, c, e = U[3, 2], U[3, 3], U[4, 2], U[4, 3]
        b, g, d, k = V[3, 2], V[3, 3], V[4, 2], V[4, 3]
        determinant = (u*U+v*V+w*W).det(method="domain-ge")
        assert s.expand(determinant+w**2*(e*u+k*v)*(u*A+v*B).det()) == 0
        if constrained:
            other_endpoint = dict(zip(B, s.eye(2)))
            assert_localized_implications(equations, {**other_endpoint, e: 1}, 1, [1])
            assert_localized_implications(equations, {**other_endpoint, e: 0, k: 1}, 1, [1])
        top = dict(zip(A, s.eye(2)))
        matched = dict(zip(D, C*B))
        minors = [B.det(), D.col_join(B[0, :]).det(), D.col_join(B[1, :]).det()]
        mixed = {g: f*k, b: a-f*(c-d)} if constrained else {
            g: f*k, d: c*k, b: a+f*c*(k-1)
        }
        zero_k = {g: 0, b: a-f*(c-d)} if constrained else {g: 0, d: 0, b: a-f*c}
        branches = (
            ({**top, e: 1}, k, {**matched, **mixed}, [B.det()] if constrained else []),
            ({**top, e: 1, k: 0}, 1, zero_k, minors if constrained else []),
            ({**top, e: 0, k: 1}, 1, matched if constrained else {**matched, c: 0},
             [B.det(), f*c] if constrained else []),
        )
        for base, invert, substitutions, relations in branches:
            assert_localized_implications(equations, base, invert,
                                          [*(key-value for key, value in substitutions.items()),
                                           *relations])
            reduced = [s.expand(eq.xreplace({**base, **substitutions})) for eq in equations]
            if relations:
                variables = sorted(set().union(*(eq.free_symbols for eq in reduced+relations)), key=str)
                ideal = s.groebner(relations, *variables)
                assert all(ideal.reduce(eq)[1] == 0 for eq in reduced)
            else:
                assert not any(reduced)
    print("last cubic layout: both rank profiles excluded at the invertible first endpoint")


def check_last_cubic_singular_endpoints():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    for ranks, fixed_ranks in (
        ((0, 3, 7, 6, 2), (18, 20, 20)),
        ((0, 4, 7, 6, 1), (19, None, None, None, 21)),
    ):
        constrained = ranks[1] == 4
        blocks, _, (U, V, _), W, _, equations = chart((x, y, (1, 1), ranks))
        A, B = U[1:3, :2], V[1:3, :2]
        R, S = U[0, 1], V[0, 0]
        a, f, c, e = U[3, 2], U[3, 3], U[4, 2], U[4, 3]
        b, g, d, k = V[3, 2], V[3, 3], V[4, 2], V[4, 3]
        top = {**dict(zip(A, (1, 0, 0, 0))), **dict(zip(B, (0, 0, 0, 1)))}
        if constrained:
            top_conditions = {S: 0}
            moving = (
                ({e: 1, R: 0}, k, {S: 0, g: f*k, b: a-f*(c-d)}),
                ({e: 1}, k*R, {S: 0, g: f*k, a: c*f, b: d*f}),
            )
            zero_k = {S: 0, g: 0, b: a-f*(c-d)}
            zero_e = [S, f*c, R*(b-d*g)]
        else:
            top_conditions = {}
            moving = (
                ({e: 1, R: 0}, k, {g: f*k, d: c*k, b: a+f*c*(k-1)}),
                ({e: 1}, k*R, {g: f*k, d: c*k, a: c*f, b: c*f*k}),
            )
            zero_k = {g: 0, d: 0, b: a-f*c}
            zero_e = [c, R*(b-d*g)]
        for values, invert, solution in moving+(({e: 1, k: 0}, 1, zero_k),):
            base = {**top, **values}
            assert_localized_implications(equations, base, invert,
                                          [key-value for key, value in solution.items()])
            assert all(s.expand(eq.xreplace({**base, **solution})) == 0 for eq in equations)
        assert_localized_implications(equations, {**top, e: 0, k: 1}, 1, zero_e)
        fixed = [{e: 1, k: 0, **zero_k}]
        for row_condition in ({R: 0}, {b: d*g}):
            for zero in ((c, f) if constrained else (c,)):
                fixed.append({e: 0, k: 1, zero: 0, **top_conditions, **row_condition})
        for values, expected in zip(fixed, fixed_ranks, strict=True):
            sub = {**top, **values}
            assert all(s.expand(eq.xreplace(sub)) == 0 for eq in equations)
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected is None:
                assert any(actual < required for actual, required in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected
    print("last cubic layout: both-singular endpoints excluded in two rank profiles")


def check_last_cubic_invertible_second_endpoint():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    ranks = (0, 3, 7, 6, 2)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (1, 1), ranks))
    A, B = U[1:3, :2], V[1:3, :2]
    C = U[0, :2]
    a, f, c, e = U[3, 2], U[3, 3], U[4, 2], U[4, 3]
    b, g, d, k = V[3, 2], V[3, 3], V[4, 2], V[4, 3]
    lam = s.Symbol("lambda")
    for matrix, row, invert, fixed_ranks in (
        ((lam, 0, 0, 0), C[1], lam, (20, 22, 21)),
        ((0, 1, 0, 0), C[0], 1, (20, 21, 21)),
        ((0, 0, 0, 0), None, 1, (None, 19)),
    ):
        base = {**dict(zip(A, matrix)), **dict(zip(B, s.eye(2)))}
        proportional = {g: f*k, d: c*k, b: a+f*c*(k-1)}
        if row is None:
            moving = (({e: 1}, k, proportional),)
        else:
            moving = (
                ({e: 1, row: 0}, invert*k, proportional),
                ({e: 1}, invert*k*row, {g: f*k, d: c*k, a: c*f, b: c*f*k}),
            )
        zero_k = {g: 0, d: 0, b: a-f*c}
        for values, active, solution in moving+(({e: 1, k: 0}, invert, zero_k),):
            assert_localized_implications(equations, {**base, **values}, active,
                                          [key-value for key, value in solution.items()])
            assert all(s.expand(eq.xreplace({**base, **values, **solution})) == 0
                       for eq in equations)
        zero_e = [c, row*(b-d*g)] if row is not None else [c]
        assert_localized_implications(equations, {**base, e: 0, k: 1}, invert, zero_e)
        fixed = [{e: 1, k: 0, **zero_k}]
        if row is None:
            fixed.append({e: 0, k: 1, c: 0})
        else:
            fixed.extend(({e: 0, k: 1, c: 0, b: d*g}, {e: 0, k: 1, c: 0, row: 0}))
        for values, expected in zip(fixed, fixed_ranks, strict=True):
            sub = {**base, **values}
            assert all(s.expand(eq.xreplace(sub)) == 0 for eq in equations)
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected is None:
                assert any(actual < required for actual, required in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected
    print("last cubic layout: remaining invertible second endpoint excluded")


def check_last_cubic_rank_two_independent_rows():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    k, ell, u, v, w = s.symbols("k ell u v w")
    for ranks in ((0, 3, 7, 6, 2), (0, 3, 8, 5, 2), (0, 3, 8, 6, 1)):
        blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
        assert W.todok() == {(0, 2): 1, (1, 3): 1, (3, 4): 1}
        head_keys = (*U[2, :2], *V[2, :2])
        tail_keys = (*U[4, 2:4], *V[4, 2:4])
        tail = dict(zip(tail_keys, (1, 0, 0, 1)))
        for values in ((1, 0, 0, 1), (1, 0, k, 0), (0, 0, 1, 0)):
            assert_localized_implications(equations, {**dict(zip(head_keys, values)), **tail}, 1, [1])
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    f, g = V[3, 3], V[3, 2]
    H = d*(a-B)+b*(D-c)
    head = dict(zip(head_keys, (1, 0, 0, 1)))
    for proportional, values, linear in (
        (True, (1, 0, ell, 0), u+ell*v),
        (False, (0, 0, 1, 0), v),
    ):
        normalized = {**head, **dict(zip(tail_keys, values))}
        assert_localized_implications(equations, normalized, 1, [A, C, U[3, 3]-f])
        base = {**normalized, A: 0, C: 0, U[3, 3]: f}
        determinant = (u*U+v*V+w*W).xreplace(base).det(method="domain-ge")
        assert s.expand(determinant-w**2*u*linear*(b*u+(B-a)*v)) == 0
        relations = [ell*b, ell*d*f, b*g+d*f] if proportional else [b, d*f]
        assert_localized_implications(equations, base, H, relations)
        families = ({D: c+d*(B-a)/b}, {d: b*(D-c)/(B-a)})
        if proportional:
            families += ({ell: 0, g: -d*f/b}, {b: 0, f: 0})
        else:
            families += ({b: 0, f: 0},)
        for extra in families:
            sub = {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()}, **extra}
            assert all(s.cancel(eq.xreplace(sub)) == 0 for eq in equations)
        if not proportional:
            assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                         for block in blocks) == ranks
            assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == 19
    print("last cubic rank-two normalization: independent tail or specified independent head excluded")


def check_last_cubic_rank_two_proportional_rows():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    ranks = (0, 3, 8, 6, 1)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    f, F, g = V[3, 3], U[3, 3], V[3, 2]
    k, ell, u, v, w = s.symbols("k ell u v w")
    net = u*U+v*V+w*W
    head_keys = (*U[2, :2], *V[2, :2])
    tail_keys = (*U[4, 2:4], *V[4, 2:4])
    delta, L, M = a*d-b*c, b*g+d*f, F-f

    def normalize(base, extra):
        return {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()}, **extra}

    def implications(base, extra, invert, conclusions):
        assert_localized_implications(equations, normalize(base, extra), invert, conclusions)

    def family(base, extra, expected=None, active=1):
        sub = normalize(base, extra)
        if active != 1:
            reduced = [s.fraction(s.cancel(eq.xreplace(sub)))[0] for eq in equations]
            variables = sorted(set().union(*(eq.free_symbols for eq in reduced+[active])), key=str)
            ideal = s.groebner([active], *variables)
            assert all(ideal.reduce(eq)[1] == 0 for eq in reduced)
            return
        assert all(s.cancel(eq.xreplace(sub)) == 0 for eq in equations)
        if expected is not None:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected == 0:
                assert any(actual < required for actual, required in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected

    for proportional, tail in ((True, (1, 0, ell, 0)), (False, (0, 0, 1, 0))):
        base = {**dict(zip(head_keys, (0, 0, 1, 0))), **dict(zip(tail_keys, tail))}
        linear = u+ell*v if proportional else v
        determinant = net.xreplace(base).det(method="domain-ge")
        assert s.expand(determinant-w**2*v*linear*(b*u+B*v)) == 0
        implications(base, {}, 1, [B, D])
        zero = {B: 0, D: 0}
        if proportional:
            implications(base, zero, ell*b, [M, f*delta])
            family(base, {**zero, F: 0, f: 0})
            family(base, {**zero, F: f, c: a*d/b})
            family(base, {**zero, ell: 0}, 20)
        else:
            implications(base, zero, 1, [f*delta])
            family(base, {**zero, f: 0}, 20)
            family(base, {**zero, c: a*d/b}, 0)

        base = {**dict(zip(head_keys, (1, 0, k, 0))), **dict(zip(tail_keys, tail))}
        determinant = net.xreplace(base).det(method="domain-ge")
        assert s.expand(determinant-w**2*(u+k*v)*linear*(b*u+B*v)) == 0
        incidence = A*d-C*b-k*delta
        implications(base, {}, k*b, [B, D])
        moving_k = {B: 0, D: 0, C: (A*d-k*delta)/b}
        if proportional:
            implications(base, {}, k*b*ell, [incidence, M])
            implications(base, {}, k*b*L, [incidence])
            family(base, {**moving_k, F: f})
            family(base, {**moving_k, ell: 0})
            family(base, {B: 0, D: 0, ell: 0, g: -d*f/b})
        else:
            implications(base, {}, k*b, [incidence])
            family(base, moving_k)

        k_zero = {k: 0}
        aligned = {C: A*d/b, D: B*d/b}
        implications(base, {**k_zero, b: 0}, B, [B*C-A*D, d*f] + ([M] if proportional else []))
        if proportional:
            for active in (ell, L):
                implications(base, k_zero, b*active, [b*C-A*d, b*D-B*d, (B-b*ell)*M])
            family(base, {**k_zero, **aligned, F: f})
            family(base, {**k_zero, **aligned, B: b*ell, D: ell*d})
            flat = {**k_zero, ell: 0, g: -d*f/b}
            implications(base, flat, b, [A*D-B*C, B*M])
            family(base, {**flat, F: f}, active=A*D-B*C)
            family(base, {**flat, B: 0, A: 0}, 23)
            family(base, {**flat, B: 0, D: 0}, 19)
            for extra in ({d: 0}, {f: 0, F: 0}):
                family(base, {**k_zero, b: 0, C: A*D/B, F: f, **extra})
        else:
            implications(base, k_zero, b, [b*C-A*d, b*D-B*d])
            family(base, {**k_zero, **aligned})
            family(base, {**k_zero, b: 0, C: A*D/B, d: 0}, 0)
            family(base, {**k_zero, b: 0, C: A*D/B, f: 0}, 20)
    print("last cubic rank-two normalization: proportional rows excluded in rank (0,3,8,6,1)")


def check_last_cubic_rank_two_rank_seven():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    ranks = (0, 3, 7, 6, 2)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    f, F, g, h = V[3, 3], U[3, 3], V[3, 2], U[3, 2]
    k, ell, u, v, w = s.symbols("k ell u v w")
    head_keys = (*U[2, :2], *V[2, :2])
    tail_keys = (*U[4, 2:4], *V[4, 2:4])
    net = u*U+v*V+w*W
    delta = a*d-b*c

    def normalize(base, extra):
        return {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()}, **extra}

    def implies(base, extra, invert, conclusions):
        assert_localized_implications(equations, normalize(base, extra), invert, conclusions)

    def family(base, extra, relation=None):
        sub = normalize(base, extra)
        reduced = [s.fraction(s.cancel(eq.xreplace(sub)))[0] for eq in equations]
        if relation is None:
            assert not any(reduced)
        else:
            variables = sorted(set().union(*(eq.free_symbols for eq in reduced+[relation])), key=str)
            ideal = s.groebner([relation], *variables)
            assert all(ideal.reduce(eq)[1] == 0 for eq in reduced)
        return sub

    for tail, factor in (((1, 0, ell, 0), u+ell*v), ((0, 0, 1, 0), v)):
        tail_form = dict(zip(tail_keys, tail))
        implies({**dict(zip(head_keys, (1, 0, 0, 1))), **tail_form}, {}, 1, [1])
        for first in (True, False):
            head = (1, 0, k, 0) if first else (0, 0, 1, 0)
            base = {**dict(zip(head_keys, head)), **tail_form}
            determinant = net.xreplace(base).det(method="domain-ge")
            assert s.expand(determinant-w**2*(u+k*v if first else v)*factor*(b*u+B*v)) == 0
            implies(base, {}, 1, [F-f])
            if tail[0]:
                implies(base, {}, 1, [B-b*ell])
                implies(base, {f: 0}, b, [g-ell*h])
                common = {f: 0, F: 0, B: b*ell, g: ell*h}
                if first:
                    aligned = {C: k*c+(A-k*a)*d/b, D: ell*d}
                    implies(base, {f: 0}, b*ell, [b*(C-k*c)-(A-k*a)*d, D-ell*d])
                    family(base, {**common, **aligned})
                    family(base, {f: 0, F: 0, B: 0, g: 0, ell: 0})
                else:
                    family(base, common)
                nonzero = {F: f, B: b*ell, g: ell*h+(D-d)*f/b}
                implies(base, {}, b, [b*g-B*h-(D-d)*f])
                if first:
                    implies(base, {}, b*ell*f, [b*(C-k*c)-(A-k*a)*d, D-ell*d])
                    implies(base, {ell: 0}, b*f, [D])
                    family(base, {**nonzero, **aligned, g: ell*h+(ell-1)*d*f/b})
                    family(base, {ell: 0, B: 0, D: 0, F: f, g: -d*f/b})
                else:
                    implies(base, {}, b*ell*f, [delta])
                    family(base, nonzero, delta)
                    sub = family(base, {ell: 0, B: 0, F: f, g: (D-d)*f/b})
                    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank() for block in blocks) == ranks
                    assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == 24
                continue
            implies(base, {}, 1, [f*(D-d)+h*(B-b)])
            if first:
                aligned = {C: k*c+(A-k*a)*d/b, D: B*d/b}
                implies(base, {}, b, [b*(C-k*c)-(A-k*a)*d, b*D-B*d])
                implies(base, {b: 0}, B*f, [d])
                implies(base, {b: 0, f: 0}, B, [h])
                family(base, {**aligned, F: f}, (B-b)*(b*h+d*f))
                family(base, {b: 0, d: 0, D: -B*h/f, F: f})
                family(base, {b: 0, f: 0, F: 0, h: 0})
            else:
                implies(base, {}, f, [delta])
                family(base, {F: f, D: d+(b-B)*h/f}, delta)
                family(base, {f: 0, F: 0, h: 0})
                sub = family(base, {f: 0, F: 0, B: b})
                assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                             for block in blocks) == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == 24
    print("last cubic rank (0,3,7,6,2): all proportional branches excluded")


def check_last_cubic_rank_two_rank_eight():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    ranks = (0, 3, 8, 5, 2)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    f, F, g = V[3, 3], U[3, 3], V[3, 2]
    k, ell, u, v, w = s.symbols("k ell u v w")
    head = (*U[2, :2], *V[2, :2])
    tail = (*U[4, 2:4], *V[4, 2:4])
    net = u*U+v*V+w*W

    def base(head_values, tail_values):
        return dict(zip((*head, *tail), (*head_values, *tail_values)))

    def normalize(form, values):
        return {**{key: s.sympify(value).xreplace(values) for key, value in form.items()}, **values}

    def require(form, values, invert, facts):
        assert_localized_implications(equations, normalize(form, values), invert, facts)

    def family(form, values, expected=None):
        sub = normalize(form, values)
        assert all(s.cancel(eq.xreplace(sub)) == 0 for eq in equations)
        if expected is not None:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected == 0:
                assert any(left < right for left, right in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected

    for proportional, tail_values in ((True, (1, 0, ell, 0)), (False, (0, 0, 1, 0))):
        L = u+ell*v if proportional else v
        form = base((1, 0, 0, 1), tail_values)
        assert s.expand(net.xreplace(form).det(method="domain-ge")
                        -w**2*L*(b*u**2+(B-a)*u*v-A*v**2)) == 0
        if proportional:
            require(form, {}, b, [ell, F-f, b*C-A*d, b*(D-c)-(B-a)*d, b*g+d*f])
            family(form, {ell: 0, F: f, C: A*d/b, D: c+(B-a)*d/b, g: -d*f/b})
        else:
            require(form, {}, b, [1])
        require(form, {b: 0}, B-a, [d, F-f, (B-a)*C-A*(D-c)])
        require(form, {b: 0, B: a}, A, [d, F-f, D-c])
        family(form, {b: 0, d: 0, F: f, C: A*(D-c)/(B-a)})
        family(form, {b: 0, d: 0, F: f, D: c+(B-a)*C/A})

        form = base((1, 0, k, 0), tail_values)
        assert s.expand(net.xreplace(form).det(method="domain-ge")
                        -w**2*L*(u+k*v)*(b*u+B*v)) == 0
        if proportional:
            require(form, {}, b, [ell, b*C-b*k*c-(A-k*a)*d, b*D-B*d, b*g+d*f, B*(F-f)])
            aligned = {ell: 0, C: k*c+(A-k*a)*d/b, g: -d*f/b}
            family(form, {**aligned, D: B*d/b, F: f})
            family(form, {**aligned, B: 0, D: 0})
        else:
            require(form, {}, b, [1])
        require(form, {b: 0}, B, [d, B*(C-k*c)-(A-k*a)*D]+([F-f] if proportional else []))
        family(form, {b: 0, d: 0, C: k*c+(A-k*a)*D/B, **({F: f} if proportional else {})})

        form = base((0, 0, 1, 0), tail_values)
        assert s.expand(net.xreplace(form).det(method="domain-ge")-w**2*L*v*(b*u+B*v)) == 0
        aligned = {c: a*d/b, D: B*d/b}
        facts = [b*c-a*d, b*D-B*d]
        if not proportional:
            require(form, {}, b, facts)
            family(form, aligned)
        else:
            require(form, {}, b*ell, [*facts, (B-b*ell)*(F-f)])
            family(form, {**aligned, F: f})
            family(form, {**aligned, B: b*ell, D: ell*d})
            J = b*g+d*f
            require(form, {ell: 0}, b*J, [*facts, B*(F-f)])
            family(form, {ell: 0, **aligned, B: 0, D: 0}, 0)
            flat = {ell: 0, g: -d*f/b}
            assert_localized_implications([*equations, J], normalize(form, {ell: 0}), b,
                                          [f*(a*d-b*c), B*(F-f)])
            family(form, {**flat, f: 0, F: 0, g: 0})
            family(form, {**flat, c: a*d/b, F: f})
            family(form, {**flat, B: 0, f: 0, g: 0}, 21)
            family(form, {**flat, B: 0, c: a*d/b}, 22)

        split = ({b: 0}, B*ell) if proportional else ({b: 0}, B)
        values, invert = split
        require(form, values, invert, [a*d, a*(B*c-D*a), d*f, c*f*(B*c-D*a)]
                + ([F-f] if proportional else []))
        zero_b = ({a: 0, f: 0}, {d: 0, c: D*a/B})
        for extra, expected in zip(zero_b, (20, 14), strict=True):
            family(form, {b: 0, **extra, **({F: extra.get(f, f)} if proportional else {})},
                   None if proportional else expected)
        if proportional:
            fixed = {b: 0, ell: 0}
            require(form, fixed, B, [F-f, d*f, a*d*g, (B*c-D*a)*(a*g+c*f)])
            for extra, expected in (
                ({a: 0, f: 0, F: 0}, 20), ({f: 0, F: 0, g: 0}, 18),
                ({d: 0, c: D*a/B, F: f}, 20), ({d: 0, g: -c*f/a, F: f}, 23),
                ({d: 0, a: 0, f: 0, F: 0}, 20),
            ):
                family(form, {**fixed, **extra}, expected)
    print("last cubic rank (0,3,8,5,2): all row forms excluded")


def check_last_cubic_final_stratum():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 2)
    ranks = (0, 4, 8, 5, 1)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    f, F, g, h = V[3, 3], U[3, 3], V[3, 2], U[3, 2]
    k, ell, u, v, w = s.symbols("k ell u v w")
    head = (*U[2, :2], *V[2, :2])
    tail = (*U[4, 2:4], *V[4, 2:4])
    independent = (1, 0, 0, 1)
    proportional = (1, 0, k, 0)
    zero = (0, 0, 1, 0)
    net = u*U+v*V+w*W
    delta = a*d-b*c

    def form(head_values, tail_values):
        return dict(zip((*head, *tail), (*head_values, *tail_values)))

    def normalize(base, extra):
        return {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()}, **extra}

    def require(base, extra, invert, facts):
        assert_localized_implications(equations, normalize(base, extra), invert, facts)

    def family(base, extra, deficient=False):
        sub = normalize(base, extra)
        assert all(s.cancel(eq.xreplace(sub)) == 0 for eq in equations)
        if deficient:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            assert any(actual < required for actual, required in zip(generic, ranks))

    def determinant(base, expected):
        computed = net.xreplace(base).det(method="domain-ge")
        assert s.expand(computed-expected) == 0

    require(form(independent, independent), {}, 1, [1])
    for tail_values, factor in (((1, 0, ell, 0), u+ell*v), (zero, v)):
        base = form(independent, tail_values)
        determinant(base, w**2*factor*(b*u**2+(B-a)*u*v-A*v**2))
        require(base, {}, 1, [A, C, F-f])
        if tail_values[0]:
            require(base, {}, b, [ell, b*(D-c)-(B-a)*d, b*g+d*f])
            family(base, {ell: 0, A: 0, C: 0, F: f, D: c+(B-a)*d/b, g: -d*f/b})
        else:
            require(base, {}, b, [1])
        require(base, {b: 0}, B-a, [d])
        family(base, {b: 0, d: 0, A: 0, C: 0, F: f}, deficient=not tail_values[0])

        base = form(proportional, tail_values)
        determinant(base, w**2*factor*(u+k*v)*(b*u+B*v))
        if tail_values[0]:
            require(base, {}, b, [ell, B*k, B*(F-f), b*D-B*d,
                                   b*(C-k*c)-(A-k*a)*d, b*g+d*f])
            family(base, {ell: 0, B: 0, D: 0, C: k*c+(A-k*a)*d/b, g: -d*f/b})
            family(base, {ell: 0, k: 0, F: f, C: A*d/b, D: B*d/b, g: -d*f/b})
        else:
            require(base, {}, b, [1])
        require(base, {b: 0}, B, [k, d, B*C-A*D]+([F-f] if tail_values[0] else []))
        family(base, {b: 0, k: 0, d: 0, C: A*D/B, **({F: f} if tail_values[0] else {})},
               deficient=not tail_values[0])

        base = form(zero, tail_values)
        determinant(base, w**2*factor*v*(b*u+B*v))
        require(base, {}, 1, [B, D])
        if tail_values[0]:
            require(base, {}, b*ell, [delta, F-f])
            family(base, {B: 0, D: 0, c: a*d/b, F: f})
            require(base, {ell: 0}, b*delta, [f, g])
            family(base, {ell: 0, B: 0, D: 0, c: a*d/b}, deficient=True)
            family(base, {ell: 0, B: 0, D: 0, f: 0, g: 0}, deficient=True)
        else:
            require(base, {}, b, [delta])
            family(base, {B: 0, D: 0, c: a*d/b}, deficient=True)

    base = form(proportional, independent)
    determinant(base, w**2*(u+k*v)*(b*u**2+(d+B)*u*v+D*v**2))
    require(base, {}, b, [d, D, g, C-k*c, B*k, B*C, B*(F-f+h)])
    family(base, {d: 0, D: 0, g: 0, B: 0, C: k*c})
    family(base, {d: 0, D: 0, g: 0, k: 0, C: 0, F: f-h})
    require(base, {b: 0}, B, [k, d, B*C-A*D, B*(F-f+h)+D*F])
    family(base, {b: 0, k: 0, d: 0, C: A*D/B, h: f-F-D*F/B})
    require(base, {b: 0, B: 0}, D, [k, d, A, F])
    family(base, {b: 0, k: 0, d: 0, A: B*C/D, F: B*(f-h)/(B+D)})

    base = form(zero, independent)
    determinant(base, w**2*v*(b*u**2+(d+B)*u*v+D*v**2))
    require(base, {}, 1, [B, D, F*d+b*g])
    require(base, {}, b, [delta])
    require(base, {b: 0}, d, [a, F])
    family(base, {B: 0, D: 0, c: a*d/b, g: -F*d/b})
    family(base, {B: 0, D: 0, a: b*c/d, F: -b*g/d})
    print("last cubic rank (0,4,8,5,1): all row forms excluded")


def check_quartic_rank_two_quotient_rows():
    x, y = (0, 0, 0, 1, 1), (1, 1, 1, 1, 2)
    ell, u, v, w = s.symbols("ell u v w")
    for ranks in ((1, 7, 7, 3), (1, 7, 8, 2)):
        _, _, (U, V, _), W, _, equations = chart((x, y, (2,), ranks))
        assert W.todok() == {(0, 3): 1, (1, 4): 1}
        A, B = U[2:4, :3], V[2:4, :3]
        keys = (*U[4, 3:5], *V[4, 3:5])
        first_full = dict(zip(A, (1, 0, 0, 0, 1, 0)))
        second_full = dict(zip(B, (1, 0, 0, 0, 1, 0)))
        both_small = dict(zip((*A, *B), (1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0)))

        def ideal(sub):
            polys = {s.expand(eq.xreplace(sub)) for eq in equations}-{0}
            variables = sorted(set().union(*(eq.free_symbols for eq in polys)), key=str)
            return s.groebner(polys, *variables, order="grevlex")

        for top in (first_full, second_full, both_small):
            assert ideal({**top, **dict(zip(keys, (1, 0, 0, 1)))}).exprs == [1]
        p, r = U[0, 2], V[0, 2]
        for top, remaining in ((first_full, B), (second_full, A)):
            for values in ((1, 0, ell, 0), (0, 0, 1, 0)):
                sub = {**top, **dict(zip(keys, values))}
                basis = ideal(sub)
                consequences = list(remaining[:, 2])
                if ranks == (1, 7, 7, 3) and top is first_full:
                    consequences.extend((r-ell*p, p*r) if values[0] else (p**2,))
                if ranks == (1, 7, 8, 2) and top is second_full:
                    consequences.extend((r, V[1, 2]))
                    if values[0]:
                        consequences.append(ell*p)
                assert all(basis.reduce(entry)[1] == 0 for entry in consequences)
    zero_columns = dict.fromkeys((*A[:, 2], *V[0:2, 2]), 0)
    for values in ((1, 0, 0, 0), (0, 0, 1, 0)):
        sub = {**second_full, **dict(zip(keys, values)), **zero_columns}
        polys = [s.expand(eq.xreplace(sub)) for eq in equations]
        if values[0]:
            assert not any(polys)
            continue
        q = U[1, 2]
        quotient = A[:, :2]
        row = p*U[1, :2]-q*U[0, :2]-(p*V[1, :2]-q*V[0, :2])*quotient
        delta = quotient.det()
        assert_localized_implications(equations, sub, p*delta, list(row))
        generators = sorted(set(delta.free_symbols).union(*(eq.free_symbols for eq in polys)), key=str)
        basis = s.groebner([delta], *generators)
        assert all(basis.reduce(eq)[1] == 0 for eq in polys)
        matched = dict(zip(U[1, :2], (q*U[0, :2]+(p*V[1, :2]-q*V[0, :2])*quotient)/p))
        assert all(s.cancel(eq.xreplace(matched)) == 0 for eq in polys)
    quotient = A[:, :2]*u+B[:, :2]*v
    upper = (u*U+v*V)[0:2, 2]
    lower = (u*U+v*V)[4, 3:5]
    net = (u*U+v*V+w*W).xreplace(dict.fromkeys((*A[:, 2], *B[:, 2]), 0))
    assert s.expand(net.det(method="domain-ge")+w*quotient.det()*(lower*upper)[0]) == 0
    print("quartic rank-two quotient: independent terminal rows and the second full-rank branch excluded")


def check_quartic_rank_two_quotient_companion():
    x, y = (0, 0, 0, 1, 1), (1, 1, 1, 1, 2)
    ranks = (1, 7, 8, 2)
    _, _, (U, V, _), W, _, equations = chart((x, y, (2,), ranks))
    A, B = U[2:4, :3], V[2:4, :3]
    p, q, r, z = U[0, 2], U[1, 2], V[0, 2], V[1, 2]
    ell = s.Symbol("ell")
    keys = (*U[4, 3:5], *V[4, 3:5])
    first_full = {**dict(zip(A, (1, 0, 0, 0, 1, 0))), **dict.fromkeys(B[:, 2], 0)}
    both_small = dict(zip((*A, *B), (1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0)))
    M = B[:, :2]
    top, lower = V[0, :2], V[1, :2]
    aligned = dict(zip(lower, U[1, :2]*M))

    def check(base, relations=(), extra=None):
        extra = extra or {}
        sub = {**{key: s.sympify(value).xreplace(extra) for key, value in base.items()}, **extra}
        polys = [s.expand(eq.xreplace(sub)) for eq in equations]
        variables = sorted(set().union(*(f.free_symbols for f in [*polys, *relations])), key=str)
        if relations:
            basis = s.groebner(relations, *variables, order="grevlex")
            assert all(basis.reduce(f)[1] == 0 for f in polys)
        else:
            assert not any(polys)

    def minors_with(row):
        return [M.det(), row.col_join(M[0, :]).det(), row.col_join(M[1, :]).det()]

    for tail in ((1, 0, ell, 0), (0, 0, 1, 0)):
        base = {**first_full, **dict(zip(keys, tail))}
        common = [*equations, M.det()]
        p_one = {**base, p: 1, q: 0}
        r_one = {**base, p: 0, r: 1, z: 0}
        if tail[0]:
            assert_localized_implications(common, r_one, 1, [1])
            assert_localized_implications(common, p_one, 1, [r-ell])
            assert_localized_implications(common, p_one, r, [z, *(key-value for key, value in aligned.items())])
            check(p_one, [M.det()], {r: ell, z: 0, **aligned})
            at_zero = {**p_one, keys[2]: 0, r: 0}
            assert_localized_implications(common, at_zero, z, minors_with(top))
            check(at_zero, minors_with(top))
            check(at_zero, [M.det()], {z: 0})
        else:
            assert_localized_implications(common, p_one, 1, [z, *(key-value for key, value in aligned.items())])
            check(p_one, [M.det()], {z: 0, **aligned})
            assert_localized_implications(common, r_one, 1, minors_with(lower))
            check(r_one, minors_with(lower))

        base = {**both_small, **dict(zip(keys, tail))}
        condition = r*V[1, 0]-z*V[0, 0]
        assert_localized_implications(equations, base, 1, [condition]+([r-ell*p] if tail[0] else []))
        if tail[0]:
            check(base, [p*ell*V[1, 0]-z*V[0, 0]], {r: ell*p})
        else:
            check(base, [condition])
    print("quartic companion: all remaining endpoint ranks excluded by moving determinants")


def check_quartic_rank_two_quotient_final():
    x, y = (0, 0, 0, 1, 1), (1, 1, 1, 1, 2)
    ranks = (1, 7, 7, 3)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2,), ranks))
    A, B = U[2:4, :3], V[2:4, :3]
    p, q, r, z = U[0, 2], U[1, 2], V[0, 2], V[1, 2]
    ell = s.Symbol("ell")
    tail = (*U[4, 3:5], *V[4, 3:5])
    first_full = {**dict(zip(A, (1, 0, 0, 0, 1, 0))), **dict.fromkeys(B[:, 2], 0)}
    second_full = {**dict(zip(B, (1, 0, 0, 0, 1, 0))), **dict.fromkeys(A[:, 2], 0)}
    both_small = dict(zip((*A, *B), (1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0)))
    p_one = {p: 1, q: 0}
    r_one = {p: 0, r: 1, z: 0}

    def ideal(sub, invert=1):
        polys = [s.expand(eq.xreplace(sub)) for eq in equations]
        if invert != 1:
            polys.append(s.Symbol("witness")*invert-1)
        variables = sorted(set().union(*(eq.free_symbols for eq in polys)), key=str)
        return s.groebner(polys, *variables, order="grevlex")

    def require(sub, facts, invert=1):
        basis = ideal(sub, invert)
        assert all(basis.reduce(fact)[1] == 0 for fact in facts)

    def family(sub, relations=(), expected=None):
        polys = [s.expand(eq.xreplace(sub)) for eq in equations]
        if relations:
            variables = sorted(set().union(*(eq.free_symbols for eq in [*polys, *relations])), key=str)
            basis = s.groebner(relations, *variables, order="grevlex")
            assert all(basis.reduce(eq)[1] == 0 for eq in polys)
        else:
            assert not any(polys)
        if expected is not None:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected == 0:
                assert any(actual < required for actual, required in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected


    for tail_values in ((1, 0, ell, 0), (0, 0, 1, 0)):
        tail_form = dict(zip(tail, tail_values))
        base = {**first_full, **tail_form}
        match = dict(zip(V[1, :2], U[1, :2]*B[:, :2]))
        facts = [key-value for key, value in match.items()]
        if tail_values[0]:
            assert ideal({**base, **r_one}).exprs == [1]
            require({**base, **p_one}, [ell, r, z, *facts])
            family({**base, **p_one, tail[2]: 0, r: 0, z: 0, **match})
        else:
            assert ideal({**base, **p_one}).exprs == [1]
            require({**base, **r_one}, [q, *facts])
            family({**base, **r_one, q: 0, **match})

        base = {**second_full, **tail_form}
        M = A[:, :2]
        match = dict(zip(U[1, :2], V[1, :2]*M))
        facts = [key-value for key, value in match.items()]
        delta = M.det()
        if tail_values[0]:
            assert ideal({**base, **r_one}).exprs == [1]
            require({**base, **p_one}, [r-ell])
            require({**base, **p_one}, [delta], r)
            for entry in M:
                require({**base, **p_one}, [z, *facts], r*entry)
            family({**base, **p_one, r: ell, z: 0, **match}, [delta])
            family({**base, **p_one, r: ell, **dict.fromkeys(M, 0)})
            at_zero = {**base, **p_one, tail[2]: 0, r: 0}
            require(at_zero, [z, *facts], delta)
            family({**at_zero, z: 0, **match})
            family(at_zero, [delta])
        else:
            assert all(r not in f.free_symbols for f in ideal({**base, **p_one}).exprs)
            stacked = U[0, :2].col_join(M)
            minors = [stacked[list(pair), :].det() for pair in combinations(range(3), 2)]
            for minor in minors:
                require({**base, **r_one}, [q, *facts], minor)
            family({**base, **r_one}, minors)
            family({**base, **r_one, q: 0, **match})

        base = {**both_small, **tail_form}
        if tail_values[0]:
            assert ideal({**base, **r_one}).exprs == [1]
            require({**base, **p_one}, [r-ell])
            require({**base, **p_one}, [U[1, 1], V[1, 0], z], r)
            family({**base, **p_one, r: ell, U[1, 1]: 0, V[1, 0]: 0, z: 0})
            family({**base, **p_one, tail[2]: 0, r: 0}, expected=21)
        else:
            assert all(r not in f.free_symbols for f in ideal({**base, **p_one}).exprs)
            require({**base, **r_one}, [U[1, 1], q, V[1, 0]], U[0, 1])
            family({**base, **r_one, U[0, 1]: 0}, expected=19)
            family({**base, **r_one, U[1, 1]: 0, q: 0, V[1, 0]: 0}, expected=0)
    print("quartic common-kernel final stratum: moving determinants or differential obstructions")


def check_two_quadratic_pencils_first_endpoints():
    x, y = (0, 0, 0, 1, 1), (0, 1, 1, 2, 2)
    u, v, w = s.symbols("u v w")
    for w_ranks in ((1, 1), (1, 2)):
        blocks, _, (U, V, _), W, _, equations = chart((x, y, w_ranks, (2, 6, 7, 3, 0)))
        A, B = U[1:3, 1:3], V[1:3, 1:3]
        C, D = U[3:5, 3:5], V[3:5, 3:5]
        X, Y = U[1:3, 0], V[1:3, 0]
        net = u*U+v*V+w*W
        assert s.expand(net.det(method="domain-ge")-w*(u*A+v*B).det()*(u*C+v*D).det()) == 0
        identity = (1, 0, 0, 1)
        first = dict(zip((*A, *C), identity+identity))
        assert_localized_implications(equations, dict(zip((*A, *D), identity+identity)), 1, [1])

        if w_ranks == (1, 2):
            relation = D.det()
            aligned = {**dict(zip(B, D)), **dict(zip(Y, D*X))}
            assert_localized_implications(equations, first, 1, [
                *(B-D), *(Y-D*X), relation
            ])
            polys = [s.expand(eq.xreplace({**first, **aligned})) for eq in equations]
            variables = sorted(set().union(*(eq.free_symbols for eq in polys+[relation])), key=str)
            ideal = s.groebner([relation], *variables)
            assert all(ideal.reduce(eq)[1] == 0 for eq in polys)
            assert_localized_implications(equations, dict(zip((*B, *C), identity+identity)), 1, [1])
            singular = (1, 0, 0, 0, 0, 0, 0, 1)
            bottom_singular = dict(zip((*C, *D), singular))
            top_singular = dict(zip((*A, *B), singular))
            for sub in ({**bottom_singular, **dict(zip(B, identity))},
                        {**top_singular, **dict(zip(C, identity))}):
                assert_localized_implications(equations, sub, 1, [1])
            sub = {**bottom_singular, **dict(zip(A, identity))}
            zeros = [*B[0, :], Y[0]]
            assert_localized_implications(equations, sub, 1, zeros)
            assert all(s.expand(eq.xreplace({**sub, **dict.fromkeys(zeros, 0)})) == 0
                       for eq in equations)
            sub = {**top_singular, **dict(zip(D, identity))}
            zeros = [C[0, 0], C[1, 0], C[1, 1], X[1]]
            assert_localized_implications(equations, sub, 1, zeros)
            sub.update(dict.fromkeys(zeros, 0))
            assert all(s.expand(eq.xreplace(sub)) == 0 for eq in equations)
            assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                         for block in blocks) == (2, 6, 7, 2, 0)
        else:
            a, b, lower, d = B
            e, f, g, h = D
            facts = [lower, f, e-a, *(Y-B*X), a*h]
            assert_localized_implications(equations, first, 1, facts)
            for zero in ({a: 0, e: 0}, {h: 0}):
                sub = {**first, lower: 0, f: 0, e: a,
                       **dict(zip(Y, B.xreplace({lower: 0, **zero})*X)), **zero}
                assert all(s.expand(eq.xreplace(sub)) == 0 for eq in equations)

            mixed = dict(zip((*B, *C), identity+identity))
            a, b, lower, d = A
            e, f, g, h = D
            assert_localized_implications(equations, mixed, 1,
                                          [lower, f, a*e-1, *(X-A*Y), d*h])
            for zero in ({d: 0}, {h: 0}):
                sub = {**mixed, lower: 0, f: 0, e: 1/a,
                       **dict(zip(X, A.xreplace({lower: 0, **zero})*Y)), **zero}
                assert all(s.cancel(eq.xreplace(sub)) == 0 for eq in equations)
    print("two quadratic pencils: invertible endpoint cases and adjacent singular boundaries verified")


def check_two_quadratic_pencils_rank_two_boundary():
    x, y = (0, 0, 0, 1, 1), (0, 1, 1, 2, 2)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (1, 2), (2, 6, 7, 3, 0)))
    A, B = U[1:3, 1:3], V[1:3, 1:3]
    C, D = U[3:5, 3:5], V[3:5, 3:5]
    X, Y = U[1:3, 0], V[1:3, 0]
    alpha, beta = s.symbols("alpha beta")
    identity = dict(zip((*B, *D), (1, 0, 0, 1)*2))

    def check(sub, relations=()):
        polys = [s.expand(eq.xreplace(sub)) for eq in equations]
        if relations:
            variables = sorted(set().union(*(f.free_symbols for f in [*polys, *relations])), key=str)
            basis = s.groebner(relations, *variables)
            assert all(basis.reduce(eq)[1] == 0 for eq in polys)
        else:
            assert not any(polys)

    diagonal = {**identity, **dict(zip(C, (alpha, 0, 0, beta)))}
    assert_localized_implications(equations, diagonal, alpha-beta, [alpha*beta])
    for eigenvalue, normal, coefficient in (
        (alpha, (alpha, 0, 0, 0), s.Matrix([[alpha, 0], [A[1, 0], 0]])),
        (beta, (0, 0, 0, beta), s.Matrix([[0, A[0, 1]], [0, beta]])),
    ):
        sub = {**identity, **dict(zip(C, normal))}
        values = {**dict(zip(A, coefficient)), **dict(zip(X, coefficient*Y))}
        assert_localized_implications(equations, sub, eigenvalue,
                                      [key-value for key, value in values.items()])
        check({**sub, **values})

    scalar = {**identity, **dict(zip(C, (alpha, 0, 0, alpha)))}
    assert_localized_implications(equations, scalar, 1, [alpha])
    stack = X.row_join(A)
    minors = [stack[:, list(pair)].det() for pair in combinations(range(3), 2)]
    sub = {**identity, **dict.fromkeys(C, 0)}
    assert_localized_implications(equations, sub, 1, minors)
    check(sub, minors)

    jordan = {**identity, **dict(zip(C, (alpha, 1, 0, alpha)))}
    assert_localized_implications(equations, jordan, 1, [alpha, X[1], A[1, 0], A[1, 1]])
    check({**identity, **dict(zip(C, (0, 1, 0, 0))), **dict.fromkeys((X[1], *A[1, :]), 0)})

    singular = {**dict(zip((*A, *B), (1, 0, 0, 0, 0, 0, 0, 1))),
                **dict.fromkeys((*C[1, :], *D[0, :]), 0)}
    a, b = C[0, :]
    c, d = D[1, :]
    assert_localized_implications(equations, singular, a*d-b*c, [b, Y[0]])
    sub = {**singular, b: 0, Y[0]: 0}
    check(sub)
    assert tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                 for block in blocks) == (2, 6, 7, 2, 0)
    print("two quadratic pencils: rank-two boundary verified")


def check_two_quadratic_pencils_rank_one_boundary():
    x, y = (0, 0, 0, 1, 1), (0, 1, 1, 2, 2)
    ranks = (2, 6, 7, 3, 0)
    blocks, _, (U, V, _), _, _, equations = chart((x, y, (1, 1), ranks))
    A, B = U[1:3, 1:3], V[1:3, 1:3]
    C, D = U[3:5, 3:5], V[3:5, 3:5]
    X, Y = U[1:3, 0], V[1:3, 0]
    identity = (1, 0, 0, 1)
    forms = ((1, 0, 0, 0, 0, 0, 0, 1),
             (0, 0, 1, 0, 0, 1, 0, 0),
             (0, 0, 1, 0, 0, 1, 0, 1))

    def family(sub, relations=(), deficient=False):
        polys = [s.cancel(eq.xreplace(sub)) for eq in equations]
        if relations:
            variables = sorted(set().union(*(eq.free_symbols for eq in [*polys, *relations])), key=str)
            basis = s.groebner(relations, *variables)
            assert all(basis.reduce(eq)[1] == 0 for eq in polys)
        else:
            assert not any(polys)
        if deficient:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            assert any(actual < required for actual, required in zip(generic, ranks))

    def require(sub, facts, invert=1):
        assert_localized_implications(equations, sub, invert, facts)

    def transpose_pair(values):
        return tuple(values[i] for i in (0, 2, 1, 3, 4, 6, 5, 7))

    for i, values in enumerate(forms):
        bottom = dict(zip((*C, *D), transpose_pair(values)))
        sub = {**bottom, **dict(zip(A, identity))}
        a, b, c, d = B
        if i == 0:
            relation = a*(X[1]*d-Y[1])-c*(X[1]*b-Y[0])
            require(sub, [relation])
            family(sub, [relation])
        else:
            require(sub, [c, Y[1]-X[1]*d])
            family({**sub, c: 0, Y[1]: X[1]*d})
        sub = {**bottom, **dict(zip(B, identity))}
        a, b, c, d = A
        if i == 0:
            require(sub, [X[1]-c*Y[0]-d*Y[1]])
            family({**sub, X[1]: c*Y[0]+d*Y[1]})
        else:
            require(sub, [c, X[1]-d*Y[1]])
            family({**sub, c: 0, X[1]: d*Y[1]})

        top = dict(zip((*A, *B), values))
        sub = {**top, **dict(zip(C, identity))}
        if i == 0:
            zeros = (X[1], *D[0, :], Y[0])
            require(sub, zeros)
            family({**sub, **dict.fromkeys(zeros, 0)})
        else:
            require(sub, [1])
        sub = {**top, **dict(zip(D, identity))}
        a, b, c, d = C
        if i == 0:
            require(sub, [X[1], C.det()])
            family({**sub, X[1]: 0}, [C.det()])
        elif i == 1:
            require(sub, [X[0], C.det()])
            require(sub, [a, b, d], Y[1])
            family({**sub, X[0]: 0, Y[1]: 0}, [C.det()])
            family({**sub, **dict.fromkeys((X[0], a, b, d), 0)}, deficient=True)
        else:
            require(sub, [X[0], b, d])
            require(sub, [Y[0]-Y[1]], a)
            family({**sub, X[0]: 0, b: 0, d: 0, Y[0]: Y[1]})
            family({**sub, **dict.fromkeys((X[0], a, b, d), 0)}, deficient=True)

        for j, lower in enumerate(forms):
            sub = {**top, **dict(zip((*C, *D), transpose_pair(lower)))}
            if i == 2 and j:
                require(sub, [1])
                continue
            extra = ({X[1]: 0} if j else {}) if i == 0 else (
                {Y[1]: 0} if i == 1 else {Y[1]: Y[0]})
            require(sub, [key-value for key, value in extra.items()])
            family({**sub, **extra}, deficient=True)

    alpha, beta, parameter = s.symbols("alpha beta parameter")
    base = dict(zip((*B, *D), identity+identity))

    def varies(sub, coordinate, invert=1):
        polys = [s.expand(eq.xreplace(sub)) for eq in equations]
        witness = s.Symbol("inverse")
        extended = [*polys, witness*invert-1]
        variables = sorted(set().union(*(eq.free_symbols for eq in extended)), key=str)
        ideal = s.groebner(extended, *variables, order="grevlex")
        for eq in polys:
            coefficients = s.Poly(eq.xreplace({coordinate: parameter}), parameter).all_coeffs()
            assert all(ideal.reduce(coefficient)[1] == 0 for coefficient in coefficients)

    diagonal = {**base, **dict(zip(C, (alpha, 0, 0, beta)))}
    aligned = {A[0, 0]: alpha, A[1, 0]: 0, A[1, 1]: 0,
               X[0]: alpha*Y[0]+A[0, 1]*Y[1], X[1]: 0}
    require(diagonal, [key-value for key, value in aligned.items()], alpha*beta)
    family({**diagonal, **aligned})
    varies({**base, **dict(zip(C, (alpha, 0, 0, 0)))}, alpha, alpha)
    varies({**base, **dict(zip(C, (0, 0, 0, beta)))}, beta, beta)

    stack = X.row_join(A)
    minors = [stack[:, list(pair)].det() for pair in combinations(range(3), 2)]
    for lower in (0, 1):
        zero = {**base, **dict(zip(C, (0, 0, lower, 0)))}
        require(zero, minors)
        family(zero, minors)
    jordan = {**base, **dict(zip(C, (alpha, 0, 1, alpha)))}
    require(jordan, [key-value for key, value in aligned.items()], alpha)
    family({**jordan, **aligned})
    cyclic = {**base, **dict(zip(C, (0, 1, alpha, beta)))}
    require(cyclic, [alpha])
    varies({**base, **dict(zip(C, (0, 1, 0, beta)))}, beta)
    print("two quadratic pencils: rank-one boundary verified")


def check_quartic_three_by_four_rank_one_arrow():
    x, y = (0, 1, 1, 1, 1), (1, 1, 2, 2, 2)
    ranks = (3, 8, 6, 1)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (1,), ranks))
    assert W.todok() == {(0, 1): 1}
    a, b, c, d = (*U[:2, 0], *V[:2, 0])
    A, B = U[2:5, 2:5], V[2:5, 2:5]
    zeros = dict.fromkeys((*U[2:5, 1], *V[2:5, 1]), 0)
    matrix = [dense(block).xreplace(zeros) for block, _ in compressed]
    assert tuple(rank for _, rank in compressed) == (3, 6, 5, 1)
    assert dense(compressed[0][0]) == V[2:5, 1:5].col_join(-U[2:5, 1:5])
    assert matrix[0] == s.zeros(6, 1).row_join(B.col_join(-A))
    X = s.Matrix([d, -b])
    assert matrix[1][:, 7] == s.zeros(8, 1)
    assert matrix[1][:, [6, 0, 1, 2, 3, 4, 5, 8, 9, 10]] == s.diag(X, (-B).row_join(A), A)
    head = s.Matrix([[-d, b, 0], [c, -a, a], [0, 0, b]])
    assert matrix[2] == s.diag(head, B)
    assert matrix[3] == s.Matrix([c, d])
    u, v, w = s.symbols("u v w")
    net = (u*U+v*V+w*W).xreplace(zeros)
    assert s.expand(net.det(method="domain-ge")+w*(b*u+d*v)*(u*A+v*B).det()) == 0
    for other in ((3, 8, 6, 1), (3, 9, 5, 1)):
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (2,), other))
        assert W.todok() == {(0, 1): 1, (1, 2): 1}
        assert compressed[0][1] == 3
        assert dense(compressed[0][0]) == V[2:5, 1:5].col_join(-U[2:5, 1:5])
        zeros = dict.fromkeys((*U[2:5, 1], *V[2:5, 1]), 0)
        net = (u*U+v*V+w*W).xreplace(zeros)
        assert s.expand(net.det(method="domain-ge")
                        +w*(U[1, 0]*u+V[1, 0]*v)*(u*U[2:5, 2:5]+v*V[2:5, 2:5]).det()) == 0
    print("quartic three-by-four rank-one arrow: common-kernel block ranks verified")


def check_quartic_three_by_four_rank_two_arrow():
    x, y = (0, 1, 1, 1, 1), (1, 1, 2, 2, 2)
    for ranks, middle, last in (
        ((3, 8, 6, 1), 4, 4),
        ((3, 9, 5, 1), 5, 3),
    ):
        _, compressed, (U, V, _), _, _, _ = chart((x, y, (2,), ranks))
        assert tuple(rank for _, rank in compressed) == (3, middle, last, 1)
        a, b, c, d = (*U[:2, 0], *V[:2, 0])
        P, Q = U[2:5, 2], V[2:5, 2]
        R, S = U[2:5, 3:5], V[2:5, 3:5]
        common_kernel = dict.fromkeys((*U[2:5, 1], *V[2:5, 1]), 0)
        matrix = [dense(block).xreplace(common_kernel) for block, _ in compressed]
        assert matrix[1] == (
            (-S).row_join(R).row_join(d*P-b*Q).row_join(s.zeros(3, 1))
            .row_join(Q).row_join(s.zeros(3, 2))
        ).col_join(s.zeros(3, 6).row_join(P).row_join(R))
        assert matrix[2] == s.Matrix([[c, -a, a, 0, 0], [d, -b, b, 0, 0]]).col_join(
            (d*Q).row_join(-b*Q).row_join(s.zeros(3, 1)).row_join(S)
        ).applyfunc(s.expand)
        assert matrix[3] == s.Matrix([c, d])
        t = s.Symbol("t", nonzero=True)
        scale = {entry: t*entry for entry in (c, d, *Q, *S)}
        assert matrix[0].xreplace(scale) == s.diag(t, t, t, 1, 1, 1)*matrix[0]
        assert matrix[1].xreplace(scale).applyfunc(s.expand) == (
            s.diag(t, t, t, 1, 1, 1)*matrix[1]*s.diag(1, 1, 1/t, 1/t, 1, 1, 1, 1, 1)
        ).applyfunc(s.expand)
        assert matrix[2].xreplace(scale) == s.diag(1, 1, t, t, t)*matrix[2]*s.diag(t, 1, 1, 1, 1)
        assert matrix[3].xreplace(scale) == t*matrix[3]
    print("quartic three-by-four rank-two arrow: normalized blocks and scaling verified")


def check_quartic_three_rows_with_terminal_scalar():
    x, y = (0, 0, 0, 0, 1), (0, 1, 1, 1, 2)
    u, v, w = s.symbols("u v w")
    for ranks, second, third, fourth in (
        ((1, 5, 8, 4, 0), 3, 5, 3),
        ((1, 6, 7, 4, 0), 4, 4, 3),
        ((1, 6, 8, 3, 0), 4, 5, 2),
    ):
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), ranks))
        assert W.todok() == {(0, 0): 1, (1, 4): 1}
        assert tuple(rank for _, rank in compressed) == (1, second, third, fourth, 0)
        F, G = U[1:4, :4], V[1:4, :4]
        A, B = F[:, 1:4], G[:, 1:4]
        a, b = U[4, 4], V[4, 4]
        assert s.expand((u*U+v*V+w*W).det(method="domain-ge")
                        -w*(a*u+b*v)*(u*A+v*B).det()) == 0
        matrices = [dense(block) for block, _ in compressed]
        assert matrices[0] == s.Matrix([b, -a])
        second_block = G[1:3, :].col_join(-F[1:3, :]).row_join(s.zeros(4, 1))
        second_block = second_block.col_join((a*G[0, :]-b*F[0, :]).row_join(s.Matrix([[b]])))
        second_block = second_block.col_join(s.zeros(1, 4).row_join(s.Matrix([[a]])))
        assert matrices[1] == second_block.applyfunc(s.expand)
        third_block = matrices[2].copy()
        third_block[5, :] = (third_block[5, :]-b*third_block[2, :]).applyfunc(s.expand)
        assert third_block[:3, :6] == s.diag(1, 1, -1)*(-B).row_join(A)[[1, 2, 0], :]
        assert third_block[3:6, :6] == s.zeros(3, 6)
        assert third_block[3:6, 6:10] == F[1:3, :].col_join(-b*F[0, :])
        assert matrices[3] == B
    print("quartic terminal scalar: determinant and reduced ranks verified in three strata")


def check_quartic_bordered_terminal_scalar():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 3)
    ranks = (1, 3, 7, 6, 1)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
    assert W.todok() == {(0, 2): 1, (1, 3): 1, (3, 4): 1}
    x_keys = (*U[2, :2], *V[2, :2])
    p_keys = (*U[3, 2:4], *V[3, 2:4])
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    e, f = U[4, 4], V[4, 4]
    k, ell, t, u, v, w = s.symbols("k ell t u v w")
    heads = ((1, 0, 0, 1), (1, 0, k, 0), (0, 0, 1, 0))
    tails = ((1, 0, 0, 1), (1, 0, ell, 0), (0, 0, 1, 0))
    detB = A*D-B*C

    def form(i, j, scalars):
        return dict(zip((*x_keys, *p_keys, e, f), (*heads[i], *tails[j], *scalars)))

    def normalize(base, values):
        return {**{key: s.sympify(value).xreplace(values) for key, value in base.items()}, **values}

    def require(base, values, invert, facts):
        assert_localized_implications(equations, normalize(base, values), invert, facts)

    def family(base, values, relations=(), expected=None):
        sub = normalize(base, values)
        polys = [s.cancel(eq.xreplace(sub)) for eq in equations]
        if relations:
            variables = sorted(set().union(*(eq.free_symbols for eq in [*polys, *relations])), key=str)
            basis = s.groebner(relations, *variables)
            assert all(basis.reduce(eq)[1] == 0 for eq in polys)
        else:
            assert not any(polys)
        if expected is not None:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected == 0:
                assert any(actual < required for actual, required in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected

    for scalars in ((1, t), (0, 1)):
        for i, j in ((0, 0), (0, 1), (0, 2), (1, 0), (2, 0)):
            require(form(i, j, scalars), {}, 1, [1])
    for i, H in ((1, u+k*v), (2, v)):
        for j, L in ((1, u+ell*v), (2, v)):
            sub = {**dict(zip(x_keys, heads[i])), **dict(zip(p_keys, tails[j]))}
            determinant = (u*U+v*V+w*W).xreplace(sub).det(method="domain-ge")
            assert s.expand(determinant+w*H*L*(b*u+B*v)*(e*u+f*v)) == 0
        require(form(i, 2, (1, t)), {}, 1, [1])

    base = form(1, 1, (1, 0))
    require(base, {}, 1, [ell, k*B, k*D, detB])
    family(base, {ell: 0, B: 0, D: 0})
    family(base, {ell: 0, k: 0}, [detB])

    base = form(1, 1, (0, 1))
    require(base, {}, 1, [B-ell*b])
    require(base, {}, b*ell, [k, D-ell*d, b*C-A*d])
    family(base, {k: 0, B: ell*b, D: ell*d, C: A*d/b})
    require(base, {ell: 0}, D, [k, A])
    family(base, {ell: 0, B: 0, D: 0})
    family(base, {ell: 0, B: 0, k: 0, A: 0}, expected=20)

    base = form(1, 1, (1, t))
    require(base, {}, 1, [ell-t])
    require(base, {}, t, [B-t*b])
    require(base, {}, b*t, [k, D-t*d, b*C-A*d])
    family(base, {ell: t, k: 0, B: t*b, D: t*d, C: A*d/b})

    base = form(1, 2, (0, 1))
    require(base, {}, 1, [k*B, k*D, detB])
    require(base, {}, b, [b*D-d*B, b*C-A*d+k*(a*d-b*c)])
    family(base, {B: 0, D: 0, C: (A*d-k*(a*d-b*c))/b})
    family(base, {k: 0, D: d*B/b, C: A*d/b})
    family(base, {b: 0, k: 0, C: A*D/B}, expected=18)

    for scalars in ((1, 0), (0, 1)):
        base = form(2, 1, scalars)
        require(base, {}, b, [ell, B, D])
        family(base, {ell: 0, B: 0, D: 0}, expected=0)
    base = form(2, 1, (1, t))
    require(base, {}, t, [b, B])
    base = form(2, 2, (0, 1))
    require(base, {}, 1, [B, D])
    family(base, {B: 0, D: 0}, expected=20)
    print("quartic bordered terminal scalar: rank (1,3,7,6,1) excluded")


def check_quartic_bordered_terminal_companion():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 3)
    ranks = (1, 4, 7, 5, 1)
    blocks, _, (U, V, _), W, _, equations = chart((x, y, (2, 1), ranks))
    x_keys = (*U[2, :2], *V[2, :2])
    p_keys = (*U[3, 2:4], *V[3, 2:4])
    a, b, c, d = (*U[0, :2], *U[1, :2])
    A, B, C, D = (*V[0, :2], *V[1, :2])
    e, f = U[4, 4], V[4, 4]
    k, ell, t, u, v, w = s.symbols("k ell t u v w")
    heads = ((1, 0, 0, 1), (1, 0, k, 0), (0, 0, 1, 0))
    tails = ((1, 0, 0, 1), (1, 0, ell, 0), (0, 0, 1, 0))
    delta = a*d-b*c
    net = u*U+v*V+w*W

    def form(i, j, scalars=(e, f)):
        return dict(zip((*x_keys, *p_keys, e, f), (*heads[i], *tails[j], *scalars)))

    def normalize(base, values):
        return {**{key: s.sympify(value).xreplace(values) for key, value in base.items()}, **values}

    def require(base, values, invert, facts):
        assert_localized_implications(equations, normalize(base, values), invert, facts)

    def family(base, values, relation=None, expected=None):
        sub = normalize(base, values)
        polys = [s.fraction(s.cancel(eq.xreplace(sub)))[0] for eq in equations]
        if relation is not None:
            variables = sorted(set().union(*(eq.free_symbols for eq in polys+[relation])), key=str)
            basis = s.groebner([relation], *variables)
            assert all(basis.reduce(eq)[1] == 0 for eq in polys)
        else:
            assert not any(polys)
        if expected is not None:
            generic = tuple(DomainMatrix.from_Matrix(dense(block).xreplace(sub)).rank()
                            for block in blocks)
            if expected == 0:
                assert any(actual < required for actual, required in zip(generic, ranks))
            else:
                assert generic == ranks
                assert second_differential_rank(tuple(mat.xreplace(sub) for mat in (U, V, W))) == expected

    def determinant(base, factors):
        assert s.expand(net.xreplace(base).det(method="domain-ge")+w*(e*u+f*v)*factors) == 0

    for scalars in ((1, t), (0, 1)):
        for j in (0, 2):
            require(form(0, j, scalars), {}, 1, [1])
    determinant(form(0, 1), (u+ell*v)*(b*u**2+(B-a)*u*v-A*v**2))
    require(form(0, 1, (0, 1)), {}, 1, [1])
    base = form(0, 1, (1, t))
    require(base, {}, 1, [t, ell-1, b, A, C])
    require(base, {}, B-a, [d])
    family(base, {t: 0, ell: 1, b: 0, A: 0, C: 0, d: 0}, expected=20)

    for i, H in ((1, u+k*v), (2, v)):
        for j, factor in ((0, b*u**2+(d+B)*u*v+D*v**2),
                          (1, (u+ell*v)*(b*u+B*v)), (2, v*(b*u+B*v))):
            determinant(form(i, j), H*factor)
        require(form(i, 0, (0, 1)), {}, 1, [1])
        require(form(i, 0, (1, t)), {}, 1, [t])

    base = form(1, 0, (1, 0))
    require(base, {}, 1, [d])
    require(base, {}, b, [D, C-k*c, k*B])
    family(base, {d: 0, D: 0, B: 0, C: k*c})
    family(base, {d: 0, D: 0, k: 0, C: 0})
    require(base, {b: 0}, B, [k, B*C-A*D])
    require(base, {b: 0, B: 0}, D, [k, A])
    family(base, {b: 0, d: 0, k: 0, C: A*D/B})
    family(base, {b: 0, d: 0, k: 0, A: B*C/D})

    base = form(1, 1, (1, 0))
    require(base, {}, b, [ell, b*D-d*B, b*C-A*d+k*delta, k*B])
    family(base, {ell: 0, B: 0, D: 0, C: (A*d-k*delta)/b})
    family(base, {ell: 0, k: 0, D: d*B/b, C: A*d/b})
    require(base, {b: 0}, B, [k, d, B*C-A*D])
    family(base, {b: 0, k: 0, d: 0, C: A*D/B})
    for scalars, active in (((0, 1), 1), ((1, t), t)):
        base = form(1, 1, scalars)
        require(base, {b: 0}, active*B, [1])
        require(base, {}, active*b, [ell, B, D, b*C-A*d+k*delta])
        family(base, {ell: 0, B: 0, D: 0, C: (A*d-k*delta)/b})

    for scalars, active in (((0, 1), 1), ((1, t), t)):
        require(form(1, 2, scalars), {}, active*b, [1])
        require(form(1, 2, scalars), {b: 0}, active*B, [k, d, B*C-A*D])
    base = form(1, 2, (1, 0))
    require(base, {}, b, [1])
    require(base, {b: 0}, B, [k, d, B*C-A*D])
    family(form(1, 2), {b: 0, k: 0, d: 0, C: A*D/B})

    base = form(2, 0, (1, 0))
    require(base, {}, 1, [B, D, delta])
    family(base, {B: 0, D: 0}, delta)
    base = form(2, 1, (1, 0))
    require(base, {}, 1, [B, D])
    require(base, {}, b*ell, [delta])
    family(base, {B: 0, D: 0}, delta)
    family(base, {B: 0, D: 0, ell: 0}, expected=0)
    for scalars, active in (((0, 1), 1), ((1, t), t)):
        require(form(2, 1, scalars), {}, active*b, [ell, B, D])
    family(form(2, 1), {ell: 0, B: 0, D: 0})

    for scalars, active in (((1, 0), 1), ((0, 1), 1), ((1, t), 1)):
        require(form(2, 2, scalars), {}, active*b, [B, D, delta])
    family(form(2, 2), {B: 0, D: 0}, delta)
    print("quartic bordered terminal companion: all normalized row pairs excluded")


def check_quartic_bordered_rank_one_terminal():
    x, y = (0, 0, 1, 1, 2), (1, 1, 1, 2, 3)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), (1, 4, 6, 5, 2)))
    assert W.todok() == {(0, 2): 1, (3, 4): 1}
    assert tuple(rank for _, rank in compressed) == (1, 2, 3, 4, 2)
    A, B = U[1:3, :2], V[1:3, :2]
    X, Y = U[0, :2], V[0, :2]
    p, q = U[3, 2:4]
    r, s_ = V[3, 2:4]
    e, f = U[4, 4], V[4, 4]
    matrix = [dense(block) for block, _ in compressed]
    assert matrix[0] == s.Matrix([f, -e])
    assert matrix[1] == s.Matrix([[e*r-f*p, e*s_-f*q, f], [0, 0, e]])
    third = matrix[2].copy()
    third[5, :] = (third[5, :]-f*third[4, :]).applyfunc(s.expand)
    assert third[:4, :] == s.zeros(4, 2).row_join(B.col_join(-A)).row_join(s.zeros(4, 2))
    assert third[4:6, [0, 1, 4, 5]] == s.Matrix([[s_, -q, p-r, q], [0, 0, -f*p, -f*q]])
    assert matrix[3] == (
        (-B).row_join(A).row_join(s.zeros(2, 3))
        .col_join(Y.row_join(-X).row_join(X).row_join(s.zeros(1, 1)))
        .col_join(s.zeros(2, 4).row_join(A).row_join(s.zeros(2, 1)))
        .col_join((r*Y).row_join(-r*X).row_join(s.zeros(1, 2)).row_join(s.Matrix([[s_]])))
    )
    assert matrix[4] == Y.col_join(B)
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w*(q*u+s_*v)*(e*u+f*v)*(u*A+v*B).det()) == 0
    print("quartic bordered terminal scalar: rank-one normalization blocks verified")


def check_quartic_two_linear_tail():
    x, y = (0, 0, 1, 2, 2), (1, 1, 2, 2, 3)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), (1, 5, 6, 4, 2)))
    assert W.todok() == {(0, 2): 1, (2, 3): 1}
    assert tuple(rank for _, rank in compressed) == (1, 3, 3, 3, 2)
    a, c, b, d = U[:1, :2], U[1:2, :2], V[:1, :2], V[1:2, :2]
    p, q = tuple(U[2:4, 2]), tuple(V[2:4, 2])
    e, f = tuple(U[4, 3:5]), tuple(V[4, 3:5])
    first, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
    assert first == s.Matrix([f, [-i for i in e]])
    assert second == s.Matrix([
        [0, 0, q[1], 0, 0], [0, 0, -p[1], 0, 0],
        [-f[1], e[1], e[0]*q[0]-f[0]*p[0], f[0], 0], [0, 0, 0, *e],
    ])
    assert third[:, -1] == s.Matrix([0, 0, 0, 0, 0, f[1]])
    assert not (set(f) & third[:-1, :].free_symbols)
    assert third[:, 3:].subs(dict.fromkeys(f, 0)) == s.zeros(6, 1)
    assert fourth == s.Matrix([
        [*-d, *c, 0, 0], [*b, *-a, *a], [0, 0, 0, 0, *c],
        [*(q[0]*b), *(-q[0]*a), 0, 0], [*(q[1]*b), *(-q[1]*a), 0, 0],
    ])
    assert fifth == b.col_join(d)
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    pencil = u*a.col_join(c)+v*b.col_join(d)
    assert s.expand(determinant+w*(u*p[1]+v*q[1])*(u*e[1]+v*f[1])*pencil.det()) == 0
    print("quartic two linear tail: normalized blocks and determinant verified")


def check_quartic_proportional_tail_open():
    x, y = (0, 0, 1, 2, 2), (1, 1, 2, 2, 3)
    profiles = (
        ((1, 5, 6, 4, 2), (1, 1, 2, 3, 2)),
        ((1, 5, 6, 5, 1), (1, 1, 2, 4, 1)),
        ((1, 6, 6, 4, 1), (1, 2, 2, 3, 1)),
    )
    parameter, u, v, w = s.symbols("t u v w")
    for profile, ranks in profiles:
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 2), profile))
        assert tuple(rank for _, rank in compressed) == ranks
        a, c, b, d = U[:1, :2], U[1:2, :2], V[:1, :2], V[1:2, :2]
        p, q = U[2:4, 2], V[2:4, 2]
        e, f = U[4, 3:5], V[4, 3:5]
        proportional = dict(zip(f, parameter*e))
        first, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
        k, ell = (e*p)[0], (e*q)[0]
        assert first == f.col_join(-e)
        assert second.subs(proportional).applyfunc(s.expand) == s.Matrix([
            [ell-parameter*k, *parameter*e], [0, *e],
        ]).applyfunc(s.expand)
        middle = s.Matrix([[*(qi*a-pi*b), pi-qi] for pi, qi in zip(p, q)])
        assert third[:-1, :] == s.Matrix([[*d, 0], [*-c, 0]]).col_join(middle)
        last = third[-1:, :].subs(proportional) - parameter*e*middle
        assert last.applyfunc(s.expand) == s.Matrix([[0, 0, -parameter*k]]).applyfunc(s.expand)
        zero_e = dict.fromkeys(e, 0)
        last = third[-1:, :].subs(zero_e) - f*middle
        assert (last-s.Matrix([[0, 0, -(f*p)[0]]])).applyfunc(s.expand) == s.zeros(1, 3)
        assert second.subs(zero_e) == s.Matrix([[-(f*p)[0], *f], [0, 0, 0]])
        assert fourth == s.Matrix([
            [*-d, *c, 0, 0], [*b, *-a, *a], [0, 0, 0, 0, *c],
            [*(q[0]*b), *(-q[0]*a), 0, 0], [*(q[1]*b), *(-q[1]*a), 0, 0],
        ])
        assert fifth == b.col_join(d)
        determinant = (u*U+v*V+w*W).det(method="domain-ge")
        pencil = u*a.col_join(c)+v*b.col_join(d)
        assert s.expand(determinant.subs(proportional)+w*(u+parameter*v)*(k*u+ell*v)*pencil.det()) == 0
        assert s.expand(determinant.subs(zero_e)+w*v*(u*(f*p)[0]+v*(f*q)[0])*pencil.det()) == 0
    print("quartic proportional tail: normalized blocks and determinant verified")


def check_quartic_proportional_tail_rank_two():
    x, y = (0, 0, 1, 2, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (1, 2), (1, 6, 6, 4, 1)))
    alpha, beta, p, q, e, f = s.symbols("alpha beta p q e f")
    normal = {
        **dict(zip(U[:2, :2], [alpha, 0, 1, 0])),
        **dict(zip(V[:2, :2], [0, beta, 0, 1])),
        **dict(zip(U[2:4, 2], [p, q])),
        **dict(zip(V[2:4, 2], [p, q])),
        **dict(zip(U[4, 3:5], [e, f])),
        **dict.fromkeys(V[4, 3:5], 0),
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-2)
    equations = s.Matrix(rows).xreplace(normal)
    assert bound == equations.cols == 6
    assert DomainMatrix.from_Matrix(equations).rank() == 5
    print("quartic proportional tail rank two: boundary has a nonzero weight -2 endomorphism")


def check_quartic_proportional_tail_invertible():
    x, y = (0, 0, 1, 2, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (1, 2), (1, 5, 6, 4, 2)))
    z, p, q, e, f, m = s.symbols("z p q e f m")
    head = {**dict(zip(U[:2, :2], [1, z, 0, 0])), **dict(zip(V[:2, :2], s.eye(2)))}
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=0)
    equations = s.Matrix(rows)
    for middle, other_middle, tail, other_tail in (
        (U[2:4, 2], V[2:4, 2], U[4, 3:5], V[4, 3:5]),
        (V[2:4, 2], U[2:4, 2], V[4, 3:5], U[4, 3:5]),
    ):
        normal = {
            **head,
            **dict(zip(middle, [p, q])),
            **dict(zip(other_middle, [-m*f, m*e])),
            **dict(zip(tail, [e, f])),
            **dict.fromkeys(other_tail, 0),
        }
        assert bound == 11
        assert DomainMatrix.from_Matrix(equations.xreplace(normal)).rank() == 10
    print("quartic proportional tail invertible: both fixed branches are non-Schur")


def check_quartic_proportional_tail_final():
    x, y = (0, 0, 1, 2, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (1, 2), (1, 5, 6, 5, 1)))
    z, p, q, e, f, m = s.symbols("z p q e f m")
    head = {**dict(zip(U[:2, :2], s.eye(2))), **dict(zip(V[:2, :2], [1, z, 0, 0]))}
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=0)
    equations = s.Matrix(rows)
    for middle, other_middle, tail, other_tail in (
        (U[2:4, 2], V[2:4, 2], U[4, 3:5], V[4, 3:5]),
        (V[2:4, 2], U[2:4, 2], V[4, 3:5], U[4, 3:5]),
    ):
        normal = {
            **head,
            **dict(zip(middle, [p, q])),
            **dict(zip(other_middle, [-m*f, m*e])),
            **dict(zip(tail, [e, f])),
            **dict.fromkeys(other_tail, 0),
        }
        assert bound == 11
        assert DomainMatrix.from_Matrix(equations.xreplace(normal)).rank() == 10
    print("quartic proportional tail final: both fixed branches are non-Schur")


def check_quartic_double_pencil_lower_rank():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    u, v, w, z = s.symbols("u v w z")
    for profile, ranks in (
        ((0, 4, 7, 5, 2), (0, 2, 2, 3, 2)),
        ((0, 4, 8, 4, 2), (0, 2, 3, 2, 2)),
    ):
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (2, 1), profile))
        assert W.todok() == {(0, 2): 1, (1, 3): 1, (2, 4): 1}
        assert tuple(rank for _, rank in compressed) == ranks
        A, B = U[:2, :2], V[:2, :2]
        C, D = U[3:5, 2:4], V[3:5, 2:4]
        X, Y = U[2:3, 2:4], V[2:3, 2:4]
        _, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
        assert second == D.col_join(-C)
        assert third == (
            (C*B-D*A).row_join(D).col_join((Y*A-X*B).row_join(X-Y))
            .col_join(s.zeros(2, 2).row_join(C))
        )
        assert fourth == (
            B.row_join(-A).row_join(A).col_join((Y*B).row_join(-Y*A).row_join(s.zeros(1, 2)))
            .col_join((D*B).row_join(-D*A).row_join(s.zeros(2, 2)))
        )
        assert fifth == B
        determinant = (u*U+v*V+w*W).det(method="domain-ge")
        assert s.expand(determinant-w*(u*A+v*B).det()*(u*C+v*D).det()) == 0

    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    equations = s.Matrix(rows)
    c_zero = dict.fromkeys(C, 0)
    normal = {
        **c_zero, **dict(zip(B, s.eye(2))), **dict(zip(D, s.eye(2))),
        **dict(zip(A, s.diag(1, 0))), **dict(zip(X, [z, 0])),
    }
    zero_ends = {**c_zero, **dict.fromkeys(A, 0)}
    assert bound == 10
    assert DomainMatrix.from_Matrix(equations.xreplace(normal)).rank() == 8
    assert DomainMatrix.from_Matrix(equations.xreplace(zero_ends)).rank() == 6
    print("quartic double pencil: both strata require lower first coefficient of rank one")


def check_quartic_double_pencil_minimal_third():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (0, 4, 7, 5, 2)))
    b, z, y1, y2 = s.symbols("b z y1 y2")
    normal = {
        **dict(zip(U[:2, :2], [1, b, 0, 0])),
        **dict(zip(V[:2, :2], s.eye(2))),
        **dict(zip(U[3:5, 2:4], [0, 1, 0, 0])),
        **dict(zip(V[3:5, 2:4], s.eye(2))),
        **dict(zip(U[2:3, 2:4], [z, y1-z*(1-b)])),
        **dict(zip(V[2:3, 2:4], [y1, y2])),
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(normal)).rank() == 9
    print("quartic double pencil: minimal third block fixed branch is non-Schur")


def check_quartic_double_pencil_fourth_two():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (0, 4, 8, 4, 2)))
    head = {**dict.fromkeys(U[:2, :2], 0), **dict(zip(V[:2, :2], s.eye(2)))}
    nilpotent = {
        **head,
        **dict(zip(U[3:5, 2:4], [0, 1, 0, 0])),
        **dict(zip(V[3:5, 2:4], s.eye(2))),
    }
    singular_second = {
        **head,
        **dict(zip(U[3:5, 2:4], s.diag(1, 0))),
        **dict(zip(V[3:5, 2:4], s.diag(0, 1))),
        U[2, 3]: 0,
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    equations = s.Matrix(rows)
    for normal in (nilpotent, singular_second):
        assert DomainMatrix.from_Matrix(equations.xreplace(normal)).rank() == 8
    print("quartic double pencil fourth two: both fixed branches are non-Schur")


def check_quartic_double_pencil_last_lower_rank():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (2, 1), (0, 4, 8, 5, 1)))
    assert tuple(rank for _, rank in compressed) == (0, 2, 3, 3, 1)
    A, B = U[:2, :2], V[:2, :2]
    C, D = U[3:5, 2:4], V[3:5, 2:4]
    X, Y = U[2:3, 2:4], V[2:3, 2:4]
    _, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
    assert second == D.col_join(-C)
    assert third == s.BlockMatrix([[C*B-D*A, D], [Y*A-X*B, X-Y], [s.zeros(2, 2), C]]).as_explicit()
    assert fourth == s.BlockMatrix([[B, -A, A], [Y*B, -Y*A, s.zeros(1, 2)],
                                     [D*B, -D*A, s.zeros(2, 2)]]).as_explicit()
    assert fifth == B
    normal = {
        **dict(zip(A, s.diag(1, 0))),
        **dict(zip(B, s.diag(0, 1))),
        **dict.fromkeys(C, 0),
        **dict(zip(D, s.eye(2))),
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(normal)).rank() == 8
    print("quartic double pencil last: zero lower first coefficient is non-Schur")


def check_quartic_double_pencil_last():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (0, 4, 8, 5, 1)))
    a, b, e, f, t = s.symbols("a b e f t")
    A, B = U[:2, :2], V[:2, :2]
    C, D = U[3:5, 2:4], V[3:5, 2:4]
    nilpotent = {
        **dict(zip(A, s.diag(1, 0))), **dict(zip(B, s.diag(0, 1))),
        **dict(zip(C, [0, t, 0, 0])), **dict(zip(D, s.eye(2))),
    }
    singular_second = {
        **dict(zip(A, [a, 0, b, 0])), **dict(zip(B, [0, e, 0, f])),
        **dict(zip(C, s.diag(1, 0))), **dict(zip(D, s.diag(0, 1))),
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    equations = s.Matrix(rows)
    assert DomainMatrix.from_Matrix(equations.xreplace(nilpotent)).rank() == 9
    singular_equations = equations.xreplace(singular_second)
    for boundary in ({e: 0}, {U[2, 3]: -V[2, 2]*a/b}):
        assert DomainMatrix.from_Matrix(singular_equations.xreplace(boundary)).rank() == 8
    print("quartic double pencil last: three fixed branches are non-Schur")


def check_quartic_double_pencil_one_one_fourth():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    u, v, w = s.symbols("u v w")
    for profile, ranks in (
        ((0, 4, 7, 5, 2), (0, 2, 4, 4, 2)),
        ((0, 4, 8, 4, 2), (0, 2, 5, 3, 2)),
        ((0, 4, 8, 5, 1), (0, 2, 5, 4, 1)),
    ):
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), profile))
        assert W.todok() == {(0, 2): 1, (2, 4): 1}
        assert tuple(rank for _, rank in compressed) == ranks
        a, c, b, d = U[:1, :2], U[1:2, :2], V[:1, :2], V[1:2, :2]
        C, D = U[3:5, 2:4], V[3:5, 2:4]
        X, Y = U[2:3, 2:4], V[2:3, 2:4]
        _, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
        assert second == D.col_join(-C)
        assert third == s.Matrix(
            [[0, 0, *d, 0, 0], [0, 0, *-c, 0, 0]]
            + [[-dr[1], cr[1], *(cr[0]*b-dr[0]*a), dr[0], 0]
               for cr, dr in zip(C.tolist(), D.tolist())]
            + [[Y[1], -X[1], *(Y[0]*a-X[0]*b), X[0]-Y[0], X[1]]]
            + [[0, 0, 0, 0, *row] for row in C.tolist()]
        )
        assert fourth == s.Matrix(
            [[*-d, *c, 0, 0, 0], [*b, *-a, *a, 0], [0, 0, 0, 0, *c, 0]]
            + [[*(r*b), *(-r*a), 0, 0, z] for r, z in Y.col_join(D).tolist()]
        )
        assert fifth == b.col_join(d)
        determinant = (u*U+v*V+w*W).det(method="domain-ge")
        assert s.expand(determinant-w*(u*a.col_join(c)+v*b.col_join(d)).det()*(u*C+v*D).det()) == 0
    print("quartic double pencil one-one: compressed blocks verified")


def check_quartic_double_pencil_one_one_fourth_three():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, compressed, (U, V, _), _, _, _ = chart((x, y, (1, 1), (0, 4, 8, 4, 2)))
    A, B = U[:2, :2], V[:2, :2]
    C, D = U[3:5, 2:4], V[3:5, 2:4]
    X, Y = U[2:3, 2:4], V[2:3, 2:4]
    alpha = A[0, 0]
    normal = {**dict.fromkeys(A[1:2, :], 0), **dict(zip(B, s.eye(2)))}
    third = dense(compressed[2][0]).xreplace(normal)
    assert third[:2, :] == s.Matrix([[0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 0]])
    projected = third[2:, [0, 1, 2, 4, 5]]
    assert projected[-2:, :] == s.zeros(2, 3).row_join(C)
    reduced = (-projected[2:3, :3]).col_join(projected[:2, :3])
    N, M = X.col_join(C), Y.col_join(D)
    assert reduced == (-M[:, 1]).row_join(N[:, 1]).row_join(N[:, 0]-alpha*M[:, 0])
    print("quartic double pencil fourth three: projected rank formula verified")


def check_quartic_double_pencil_one_one_zero_row():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    k = s.Symbol("k")
    cases = (
        ((0, 4, 8, 5, 1), s.Matrix([[0, k], [0, 1]]), 5, False),
        ((0, 4, 7, 5, 2), s.eye(2), 4, True),
    )
    for profile, head, rank, invertible in cases:
        _, compressed, (U, V, _), _, _, _ = chart((x, y, (1, 1), profile))
        A, B = U[:2, :2], V[:2, :2]
        C, D = U[3:5, 2:4], V[3:5, 2:4]
        X, Y = U[2:3, 2:4], V[2:3, 2:4]
        assert tuple(r for _, r in compressed) == (0, 2, rank, 4, profile[-1])
        normal = {**dict.fromkeys(A[1:2, :], 0), **dict(zip(B, head))}
        third = dense(compressed[2][0]).xreplace(normal)
        assert third[:2, :] == s.Matrix([[0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 0, 0]])
        projected = third[2:, [0, 1, 2, 4, 5]]
        assert projected[-2:, :] == s.zeros(2, 3).row_join(C)
        N, M = X.col_join(C), Y.col_join(D)
        reduced = (-projected[2:3, :3]).col_join(projected[:2, :3])
        expected = (-M[:, 1]).row_join(N[:, 1]).row_join(int(invertible)*N[:, 0]-A[0, 0]*M[:, 0])
        assert reduced == expected
    print("quartic double pencil zero row: both projected block formulas verified")


def check_quartic_double_pencil_one_one_third_four():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, compressed, (U, V, _), _, _, _ = chart((x, y, (1, 1), (0, 4, 7, 5, 2)))
    A, B = U[:2, :2], V[:2, :2]
    C, D = U[3:5, 2:4], V[3:5, 2:4]
    X, Y = U[2:3, 2:4], V[2:3, 2:4]
    normal = {**dict.fromkeys(A[1:2, :], 0), **dict(zip(B, s.eye(2)))}
    third = dense(compressed[2][0]).xreplace(normal)
    projected = third[2:5, [0, 1, 2, 4, 5]]
    projected = (-projected[2:3, :]).col_join(projected[:2, :])
    M, N = Y.col_join(D), X.col_join(C)
    e = s.Matrix([1, 0, 0])
    n1, n2 = s.symbols("n1 n2")
    n = s.Matrix([n1, n2])
    quotient = projected[:, :3].row_join(projected[:, 3:]*n)
    formula = (-M[:, 1]).row_join(N[:, 1]).row_join(N[:, 0]-A[0, 0]*M[:, 0])
    formula = formula.row_join(n1*M[:, 0]-e*(X*n)[0])
    assert (quotient-formula).applyfunc(s.expand) == s.zeros(3, 4)
    print("quartic double pencil third four: kernel quotient formula verified")


def check_quartic_double_pencil_one_one_final():
    x, y = (0, 0, 1, 1, 2), (1, 1, 2, 2, 2)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), (0, 4, 8, 5, 1)))
    third = dense(compressed[2][0])
    A, B = U[:2, :2], V[:2, :2]
    C, D = U[3:5, 2:4], V[3:5, 2:4]
    X, Y = U[2:3, 2:4], V[2:3, 2:4]
    M, N = Y.col_join(D), X.col_join(C)
    n1, n2, a, b = s.symbols("n1 n2 a b")
    n = s.Matrix([n1, n2])
    e = s.Matrix([1, 0, 0])
    independent = {
        **dict(zip(A, [a, 0, 1, 0])),
        **dict(zip(B, [0, b, 0, 1])),
    }
    projected = third[2:5, [0, 1, 4, 5]].xreplace(independent)
    projected = (-projected[2:3, :]).col_join(projected[:2, :])
    quotient = projected[:, :2].row_join(projected[:, 2:]*n)
    formula = (-M[:, 1]).row_join(N[:, 1]).row_join(n1*M[:, 0]-e*(X*n)[0])
    assert (quotient-formula).applyfunc(s.expand) == s.zeros(3, 3)
    d_zero = {**dict(zip(A[1:2, :], [0, 1])), **dict(zip(B, s.diag(1, 0)))}
    c_zero = {**dict.fromkeys(A[1:2, :], 0), **dict(zip(B, s.eye(2)))}
    assert third[2:, [0, 1, 2, 4, 5]].xreplace(d_zero) == third[2:, [0, 1, 2, 4, 5]].xreplace(c_zero)
    fixed = {**independent, **dict.fromkeys(C, 0), **dict(zip(D, s.eye(2)))}
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(fixed)).rank() == 8
    print("quartic double pencil final: quotient formulas and negative-weight rank verified")


def check_quartic_two_linear_head():
    x, y = (0, 1, 2, 2, 2), (1, 2, 2, 3, 3)
    u, v, w = s.symbols("u v w")
    for profile, ranks in (
        ((2, 6, 6, 3, 1), (2, 4, 3, 2, 1)),
        ((3, 6, 6, 3, 0), (3, 4, 3, 2, 0)),
    ):
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), profile))
        a, b = U[0, 0], V[0, 0]
        p, q = U[1, 1], V[1, 1]
        r, z = U[2, 1], V[2, 1]
        e, f = U[3:, 2], V[3:, 2]
        A, B = U[3:, 3:], V[3:, 3:]
        assert W.todok() == {(0, 1): 1, (1, 2): 1}
        assert tuple(rank for _, rank in compressed) == ranks
        first, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
        assert first == f.row_join(B).col_join((-e).row_join(-A))
        assert second == s.Matrix([[0, 0, 0, 0, z, 0, 0, 0], [0, 0, 0, 0, -r, 0, 0, 0]]
                                  + [[*-B[i, :], *A[i, :], q*e[i]-p*f[i], f[i], 0, 0] for i in range(2)]
                                  + [[0, 0, 0, 0, 0, e[i], *A[i, :]] for i in range(2)])
        assert third == s.Matrix([[b*r-a*z, z, 0, 0], [a*q-b*p, p-q, 0, 0], [0, r, 0, 0]]
                                 + [[(a*q-b*p)*f[i], -q*f[i], *B[i, :]] for i in range(2)]).applyfunc(s.expand)
        assert fourth == s.Matrix([[b, -a, a], [b*q, -a*q, 0], [b*z, -a*z, 0]])
        assert fifth == s.Matrix([[b]])
        determinant = (u*U+v*V+w*W).det(method="domain-ge")
        assert s.expand(determinant+w*(u*a+v*b)*(u*r+v*z)*(u*A+v*B).det()) == 0
    print("quartic two linear head: both rank-one normalizations verified")


def check_quartic_two_linear_head_rank_two():
    x, y = (0, 1, 2, 2, 2), (1, 2, 2, 3, 3)
    u, v, w = s.symbols("u v w")
    profiles = (
        ((2, 6, 6, 3, 1), (2, 2, 2, 2, 1)),
        ((2, 7, 5, 3, 1), (2, 3, 1, 2, 1)),
        ((2, 7, 6, 2, 1), (2, 3, 2, 1, 1)),
        ((2, 7, 6, 3, 0), (2, 3, 2, 2, 0)),
        ((3, 7, 5, 3, 0), (3, 3, 1, 2, 0)),
    )
    for profile, ranks in profiles:
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 2), profile))
        a, b = U[0, 0], V[0, 0]
        p, q, r, z = U[1, 1], V[1, 1], U[2, 1], V[2, 1]
        E, F = U[3:, 2:], V[3:, 2:]
        e, g, h = [E[:, i] for i in range(3)]
        f, j, k = [F[:, i] for i in range(3)]
        assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 3): 1}
        assert tuple(rank for _, rank in compressed) == ranks
        first, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
        assert first == F.col_join(-E)
        assert second == (
            (-k).row_join(h).row_join(q*e-p*f+z*g-r*j).row_join(f).row_join(j)
            .row_join(s.zeros(2, 1)).col_join(s.zeros(2, 3).row_join(E))
        )
        reduced = s.Matrix([[a*q-b*p, p-q, 0], [a*z-b*r, r-z, 0]])
        assert third == reduced.col_join(((a*q-b*p)*f+(a*z-b*r)*j).row_join(-q*f-z*j).row_join(k)).applyfunc(s.expand)
        assert fourth == s.Matrix([[b, -a, a], [b*q, -a*q, 0], [b*z, -a*z, 0]])
        assert fifth == s.Matrix([[b]])
        pencil = s.Matrix([[u*r+v*z, -u*p-v*q, 0]]).col_join(u*E+v*F)
        determinant = (u*U+v*V+w*W).det(method="domain-ge")
        assert s.expand(determinant+w*(u*a+v*b)*pencil.det()) == 0
    print("quartic two linear head rank two: five compressed profiles verified")


def check_quartic_two_linear_head_third_one_fixed():
    x, y = (0, 1, 2, 2, 2), (1, 2, 2, 3, 3)
    a, i1, i2, i3, j1, j2, j3 = s.symbols("a i1 i2 i3 j1 j2 j3")
    for profile, b, p, low_u, low_v in (
        ((3, 7, 5, 3, 0), 0, 0, [i1, i2, 1, 0, 0, 0], [0, j1, 0, 1, j2, 0]),
        ((2, 7, 5, 3, 1), a, 1, [i1, i2, i3, 0, 0, 0], [0, 0, 0, j2, j3, 1]),
    ):
        _, _, (U, V, _), W, _, _ = chart((x, y, (1, 2), profile))
        normal = {
            U[0, 0]: a, V[0, 0]: b,
            U[1, 1]: p, V[1, 1]: 1,
            U[2, 1]: 0, V[2, 1]: 0,
            **dict(zip(U[3:, 2:], low_u)),
            **dict(zip(V[3:, 2:], low_v)),
        }
        ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=0)
        assert bound == 12
        assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(normal)).rank() == 11
    print("quartic two linear head third one: both fixed branches are non-Schur")


def check_quartic_two_linear_head_third_one_final():
    x, y = (0, 1, 2, 2, 2), (1, 2, 2, 3, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (1, 2), (2, 7, 5, 3, 1)))
    a, i1, i2 = s.symbols("a i1 i2")
    head = {
        U[0, 0]: a, V[0, 0]: a, U[1, 1]: 1, V[1, 1]: 0,
        U[2, 1]: 0, V[2, 1]: 1,
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=0)
    equations = s.Matrix(rows)
    assert bound == 12
    for low_u, low_v, rank in (
        ([i1, i2, 1, 0, 0, 0], [0, 0, 0, 0, 1, 0], 11),
        ([0, i2, 1, 1, 0, 0], [0, 0, 0, 0, 0, 0], 10),
    ):
        normal = {**head, **dict(zip(U[3:, 2:], low_u)), **dict(zip(V[3:, 2:], low_v))}
        assert DomainMatrix.from_Matrix(equations.xreplace(normal)).rank() == rank
    print("quartic two linear head third one: both independent-column branches are non-Schur")


def check_quartic_two_linear_head_second_two():
    x, y = (0, 1, 2, 2, 2), (1, 2, 2, 3, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (1, 2), (2, 6, 6, 3, 1)))
    a, e, l, t = s.symbols("a e l t")
    head = {
        U[0, 0]: a, V[0, 0]: a, U[1, 1]: 1, V[1, 1]: 0,
        U[2, 1]: 0, V[2, 1]: 1,
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=0)
    equations = s.Matrix(rows)
    assert bound == 12
    for low_u, low_v, rank in (
        ([0, 0, 0, 0, e, 0], [0, 1, 0, l, 0, 1], 11),
        ([e, 0, 0, 0, 0, 0], [0, 0, 0, l, t, 1], 11),
        ([0, 0, 0, 0, 0, 0], [0, 1, 0, l, 0, 1], 10),
    ):
        normal = {**head, **dict(zip(U[3:, 2:], low_u)), **dict(zip(V[3:, 2:], low_v))}
        assert DomainMatrix.from_Matrix(equations.xreplace(normal)).rank() == rank
    print("quartic two linear head second two: three fixed branches are non-Schur")


def check_quartic_two_linear_head_final_two():
    x, y = (0, 1, 2, 2, 2), (1, 2, 2, 3, 3)
    t = s.Symbol("t")
    for profile in ((2, 7, 6, 2, 1), (2, 7, 6, 3, 0)):
        _, compressed, (U, V, _), _, _, _ = chart((x, y, (1, 2), profile))
        a, b = U[0, 0], V[0, 0]
        p, q, r, z = U[1, 1], V[1, 1], U[2, 1], V[2, 1]
        E, F = U[3:, 2:], V[3:, 2:]
        second, third = [dense(block) for block, _ in compressed[1:3]]
        q_vector = s.Matrix([q, z])
        proportional = {p: t*q, r: t*z}
        assert second[:2, 2].xreplace(proportional).applyfunc(s.expand) == (
            (E[:, :2]-t*F[:, :2])*q_vector
        ).applyfunc(s.expand)
        lower = third[2:, :2].xreplace(proportional)
        top = s.Matrix([[a-b*t, t-1]])
        residual = top[0, 0]*lower[:, 1]-top[0, 1]*lower[:, 0]
        assert (residual+t*(a-b*t)*F[:, :2]*q_vector).applyfunc(s.expand) == s.zeros(2, 1)
    print("quartic head final two: proportional coefficient and quotient equations verified")


def check_quartic_bordered_two_third_three():
    for profile, ranks in (
        ((1, 5, 6, 5, 1), (1, 3, 3, 4, 1)),
        ((1, 5, 7, 4, 1), (1, 3, 4, 3, 1)),
        ((1, 5, 7, 5, 0), (1, 3, 4, 4, 0)),
    ):
        check_quartic_bordered_two_blocks(profile, ranks)
    print("quartic bordered two: three compressed block formulas verified")


def check_quartic_bordered_two_blocks(profile, ranks):
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (1, 1), profile))
    a, p, b, q = U[0, 0], U[1, 0], V[0, 0], V[1, 0]
    X, Z, Y, T = U[2:3, 1:4], U[3:4, 1:4], V[2:3, 1:4], V[3:4, 1:4]
    e, f = U[4, 4], V[4, 4]
    first, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
    assert W.todok() == {(0, 1): 1, (2, 4): 1}
    assert tuple(rank for _, rank in compressed) == ranks
    assert first == s.Matrix([f, -e])
    assert second == s.Matrix([[*T, 0], [*-Z, 0], [*(e*Y-f*X), f], [0, 0, 0, e]])
    assert third[:5, :] == s.Matrix([
        [0, 0, 0, 0, q, 0, 0, 0], [0, 0, 0, 0, -p, 0, 0, 0],
        [*-T[:, 1:], *Z[:, 1:], b*Z[0]-a*T[0], T[0], 0, 0],
        [*Y[:, 1:], *-X[:, 1:], a*Y[0]-b*X[0], X[0]-Y[0], *X[:, 1:]],
        [0, 0, 0, 0, 0, *Z],
    ])
    assert (third[5:6, :]-f*third[3:4, :]).applyfunc(s.expand) == s.Matrix([[0, 0, 0, 0, 0, *(-f*X)]])
    assert fourth == s.Matrix([
        [-q, p, 0, 0, 0], [b, -a, a, 0, 0], [0, 0, p, 0, 0],
        [b*Y[0], -a*Y[0], 0, *Y[:, 1:]],
        [b*T[0], -a*T[0], 0, *T[:, 1:]],
    ])
    assert fifth == s.Matrix([b, q])
    u, v, w = s.symbols("u v w")
    pencil = u*X.col_join(Z)[:, 1:]+v*Y.col_join(T)[:, 1:]
    assert s.expand((u*U+v*V+w*W).det(method="domain-ge")+w*(u*p+v*q)*(u*e+v*f)*pencil.det()) == 0


def check_quartic_bordered_two_one_one_final():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (1, 1), (1, 5, 7, 4, 1)))
    r, t = s.symbols("r t")
    normal = {
        U[1, 0]: 0, U[4, 4]: 0,
        **dict(zip(U[2:3, 1:4], r*U[3:4, 1:4])),
        **dict(zip(V[2:3, 1:4], t*V[3:4, 1:4])),
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(normal)).rank() == 9
    check_quartic_bordered_two_blocks((1, 4, 7, 5, 1), (1, 2, 4, 4, 1))
    print("quartic bordered two one-one final: fixed branch is non-Schur")


def check_quartic_bordered_two_two_one_ranks():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    u, v, w = s.symbols("u v w")
    cases = (
        ((1, 4, 7, 5, 1), (1, 2, 2, 3, 1)),
        ((1, 4, 8, 4, 1), (1, 2, 3, 2, 1)),
        ((1, 5, 7, 4, 1), (1, 3, 2, 2, 1)),
        ((1, 5, 8, 3, 1), (1, 3, 3, 1, 1)),
        ((1, 5, 8, 4, 0), (1, 3, 3, 2, 0)),
    )
    for profile, ranks in cases:
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (2, 1), profile))
        c, d = U[:2, 0], V[:2, 0]
        X, Z, Y, T = U[2:3, 1:4], U[3:4, 1:4], V[2:3, 1:4], V[3:4, 1:4]
        E, F = X.col_join(Z), Y.col_join(T)
        e, f = U[4, 4], V[4, 4]
        first, second, third, fourth, fifth = [dense(block) for block, _ in compressed]
        assert W.todok() == {(0, 1): 1, (1, 2): 1, (2, 4): 1}
        assert tuple(rank for _, rank in compressed) == ranks
        assert first == s.Matrix([f, -e])
        assert second == s.Matrix([[*T, 0], [*-Z, 0], [*(e*Y-f*X), f], [0, 0, 0, e]])
        assert third[:3, :] == s.Matrix([
            [-T[2], Z[2], (Z[:, :2]*d-T[:, :2]*c)[0], T[0], T[1], 0],
            [Y[2], -X[2], (Y[:, :2]*c-X[:, :2]*d)[0], X[0]-Y[0], X[1]-Y[1], X[2]],
            [0, 0, 0, *Z],
        ])
        assert (third[3:4, :]-f*third[1:2, :]).applyfunc(s.expand) == s.Matrix([[0, 0, 0, *(-f*X)]])
        assert fourth == (
            d.row_join(-c).row_join(c).row_join(s.zeros(2, 1))
            .col_join((F[:, :2]*d).row_join(-F[:, :2]*c).row_join(s.zeros(2, 1)).row_join(F[:, 2]))
        )
        assert fifth == d
        pencil = s.Matrix([[-u*c[1]-v*d[1], u*c[0]+v*d[0], 0]]).col_join(u*E+v*F)
        assert s.expand((u*U+v*V+w*W).det(method="domain-ge")-w*(u*e+v*f)*pencil.det()) == 0
    print("quartic bordered two-two-one: five compressed block formulas verified")


def check_quartic_bordered_two_zero_central():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (1, 4, 7, 5, 1)))
    t = s.Symbol("t")
    normal = {
        **dict(zip(U[:2, 0], [1, 0])),
        **dict(zip(V[:2, 0], [0, 1])),
        **dict.fromkeys(U[2:4, 1:4], 0),
        U[4, 4]: 0,
        **dict(zip(V[2:4, 1:4], [t, 0, 1, 0, 1, 0])),
    }
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(normal)).rank() == 9
    print("quartic bordered two: zero central first coefficient fixed branch is non-Schur")


def check_quartic_bordered_two_fourth_one():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (2, 1), (1, 5, 8, 3, 1)))
    X, Z, Y, T = U[2:3, 1:4], U[3:4, 1:4], V[2:3, 1:4], V[3:4, 1:4]
    f = V[4, 4]
    base = {**dict.fromkeys(U[:2, 0], 0), **dict(zip(V[:2, 0], [1, 0])),
            V[2, 3]: 0, V[3, 3]: 0}
    third = dense(compressed[2][0]).xreplace(base)
    assert third[:, 0] == s.zeros(4, 1)
    third[3:4, :] = (third[3:4, :]-f*third[1:2, :]).applyfunc(s.expand)
    assert third[:, 1:] == s.Matrix([
        [Z[2], Z[0], T[0], T[1], 0],
        [-X[2], -X[0], X[0]-Y[0], X[1]-Y[1], X[2]],
        [0, 0, *Z], [0, 0, *(-f*X)],
    ])
    normal = {**base, U[4, 4]: 0, **dict.fromkeys(X, 0), Z[2]: 1}
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-2)
    assert bound == 3
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(normal)).rank() == 2
    print("quartic bordered two fourth one: projected block and fixed branch verified")


def check_quartic_bordered_two_zero_d_final():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (1, 5, 8, 4, 0)))
    t = s.Symbol("t")
    head = {**dict(zip(U[:2, 0], [1, 0])), **dict.fromkeys(V[:2, 0], 0), U[4, 4]: 0}
    proportional = dict(zip(V[2:4, 1], t*V[2:4, 3]))
    zero_first_end = {**head, **dict.fromkeys(U[2:4, 3], 0), **proportional}
    ((bound, rows),) = graded_endomorphism_equations(x, y, W, weight_only=-1)
    assert bound == 10
    assert DomainMatrix.from_Matrix(s.Matrix(rows).xreplace(zero_first_end)).rank() == 9
    lower = {**head, **dict.fromkeys(U[2:3, 1:4], 0), U[3, 3]: 1}
    for boundary in (proportional, dict.fromkeys(V[2:4, 3], 0)):
        normal = {**lower, **boundary}
        assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == 19
    print("quartic bordered two zero d: fixed branch ranks verified")


def check_quartic_bordered_two_second_third_two():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (1, 4, 7, 5, 1)))
    r = s.Symbol("r")
    X, Z, Y, T = U[2:3, 1:4], U[3:4, 1:4], V[2:3, 1:4], V[3:4, 1:4]
    head = {**dict(zip(U[:2, 0], [1, 0])), **dict(zip(V[:2, 0], [0, 1])), U[4, 4]: 0}
    rank_two = {**dict.fromkeys(Z, 0), T[0]: 0, T[2]: 0,
                **dict(zip(X, [0, r*T[1], 0]))}
    rank_one = dict.fromkeys(U[2:4, 2:4], 0)
    for boundary, expected in (
        (rank_two, 19),
        ({**rank_one, **dict.fromkeys(X, 0), **dict.fromkeys(T, 0)}, 20),
        ({**rank_one, **dict.fromkeys(Z, 0), **dict.fromkeys(Y, 0)}, 21),
    ):
        normal = {**head, **boundary}
        assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == expected
    print("quartic bordered two second and third two: fixed branch ranks 19, 20, 21 verified")


def check_quartic_bordered_two_second_three_third_two():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (1, 5, 7, 4, 1)))
    r = s.Symbol("r")
    X, Z, Y, T = U[2:3, 1:4], U[3:4, 1:4], V[2:3, 1:4], V[3:4, 1:4]
    c, d = U[:2, 0], V[:2, 0]
    first = dict(zip(c, [1, 0]))
    along = dict(zip(d, [1, 0]))
    independent = dict(zip(d, [0, 1]))
    f_zero = {V[4, 4]: 0}
    c_zero = dict.fromkeys(c, 0)
    cases = (
        ({**c_zero, **along, U[4, 4]: 0, **dict.fromkeys(X, 0), Y[2]: 0,
          **dict(zip(Z, [r*Y[0], r*Y[1], 0]))}, 19),
        ({**first, **along, **f_zero, X[2]: 0, Z[2]: 1,
          **dict(zip(Y, [X[0], X[1], 0])), **dict(zip(T, [r*X[0], r*X[1], 0]))}, 23),
        ({**first, **independent, **f_zero, Z[1]: 0, Z[2]: 0, Y[0]: 0, Y[2]: 0,
          **dict.fromkeys(T, 0)}, 23),
        ({**c_zero, **along, **f_zero, **dict.fromkeys(X, 0), Y[2]: 0, T[2]: 1,
          **dict(zip(Z, [r*Y[0], r*Y[1], 0]))}, 23),
    )
    for normal, expected in cases:
        assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == expected
    print("quartic bordered two second three third two: fixed ranks 19, 23, 23, 23 verified")


def check_quartic_bordered_two_final():
    x, y = (0, 1, 1, 1, 2), (1, 1, 2, 2, 3)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2, 1), (1, 4, 8, 4, 1)))
    t, a = s.symbols("t a")
    c, d = U[:2, 0], V[:2, 0]
    X, Z = U[2:3, 1:4], U[3:4, 1:4]
    F = V[2:4, 1:4]
    independent = {**dict(zip(c, [1, 0])), **dict(zip(d, [0, 1])),
                   U[4, 4]: 0, **dict.fromkeys(F[:, [0, 2]], 0)}
    zero_c = {**dict.fromkeys(c, 0), **dict(zip(d, [1, 0])), U[4, 4]: 0}
    cases = (
        (independent, dict.fromkeys(Z, 0), 20),
        (independent, {F[1, 1]: 0, Z[1]: 0, Z[2]: 0}, 22),
        (independent, {**dict.fromkeys(F, 0), **dict(zip(U[2:4, 2], t*U[2:4, 3]))}, 20),
        (independent, {F[1, 1]: 0, **dict(zip(X, a*Z))}, 18),
        (zero_c, {**dict(zip(X, a*Z)), **dict.fromkeys(F[1:2, :], 0)}, 17),
        (zero_c, {**dict.fromkeys(Z, 0), X[2]: 0, F[1, 2]: 0}, 19),
    )
    for head, boundary, expected in cases:
        normal = {**head, **boundary}
        assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == expected
    print("quartic bordered two final: six fixed branch differential ranks verified")


def check_quartic_final_layout_rank_one():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    _, compressed, (U, V, _), W, _, _ = chart((x, y, (1,), (2, 7, 7, 2)))
    X, Y = U[:1, :2], V[:1, :2]
    A, B = U[1:3, :2], V[1:3, :2]
    p, q = U[3:5, 2], V[3:5, 2]
    C, D = U[3:5, 3:5], V[3:5, 3:5]
    first, second, third, fourth = [dense(block) for block, _ in compressed]
    assert W.todok() == {(0, 2): 1}
    assert tuple(rank for _, rank in compressed) == (2, 5, 6, 2)
    assert first == q.row_join(D).col_join((-p).row_join(-C))
    second_top = s.zeros(4, 4).row_join(B.col_join(-A)).row_join(s.zeros(4, 3))
    second_middle = ((-D).row_join(C).row_join(p*Y-q*X).row_join(q).row_join(s.zeros(2, 2)))
    second_bottom = s.zeros(2, 6).row_join(p).row_join(C)
    assert second == second_top.col_join(second_middle).col_join(second_bottom)
    assert third == (
        (-B).row_join(A).row_join(s.zeros(2, 4))
        .col_join(Y.row_join(-X).row_join(X).row_join(s.zeros(1, 2)))
        .col_join(s.zeros(2, 4).row_join(A).row_join(s.zeros(2, 2)))
        .col_join((q*Y).row_join(-q*X).row_join(s.zeros(2, 2)).row_join(D))
    )
    assert fourth == Y.col_join(B)
    u, v, w = s.symbols("u v w")
    determinant = (u*U+v*V+w*W).det(method="domain-ge")
    assert s.expand(determinant-w*(u*A+v*B).det()*(u*C+v*D).det()) == 0
    print("quartic final layout rank one: all compressed block formulas verified")


def check_quartic_final_layout_common_kernel():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    u, v, w = s.symbols("u v w")
    profiles = {
        (2,): (
            ((2, 7, 7, 2), (2, 3, 5, 2)),
            ((2, 8, 6, 2), (2, 4, 4, 2)),
            ((2, 8, 7, 1), (2, 4, 5, 1)),
            ((2, 9, 5, 2), (2, 5, 3, 2)),
            ((2, 9, 6, 1), (2, 5, 4, 1)),
        ),
        (3,): (
            ((2, 8, 6, 2), (2, 2, 3, 2)),
            ((2, 8, 7, 1), (2, 2, 4, 1)),
            ((2, 9, 5, 2), (2, 3, 2, 2)),
            ((2, 9, 6, 1), (2, 3, 3, 1)),
        ),
    }
    for normalization, candidates in profiles.items():
        for profile, ranks in candidates:
            _, compressed, (U, V, _), W, _, _ = chart((x, y, normalization, profile))
            P, Q = U[:3, :2], V[:3, :2]
            E, F = U[3:, 2:], V[3:, 2:]
            first, second, third, fourth = [dense(block) for block, _ in compressed]
            assert tuple(rank for _, rank in compressed) == ranks
            assert first == F.col_join(-E)
            if normalization == (3,):
                assert W[:3, 2:] == s.eye(3)
                assert second == (E*Q-F*P).row_join(F).col_join(s.zeros(2, 2).row_join(E))
                assert third == Q.row_join(-P).row_join(P).col_join(
                    (F*Q).row_join(-F*P).row_join(s.zeros(2, 2))
                )
                assert fourth == Q
                determinant = (u*U+v*V+w*W).det(method="domain-ge")
                assert s.expand(determinant-w*((u*E+v*F)*(u*P+v*Q)).det()) == 0
    print("quartic final layout: common kernel and rank-three normalization formulas verified")


def check_quartic_final_layout_second_two():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    h = s.Symbol("h")
    zero, identity, nilpotent = s.zeros(2), s.eye(2), s.Matrix([[0, 1], [0, 0]])
    first, second = s.diag(1, 0), s.diag(0, 1)
    for profile, C, D, M, N, expected in (
        ((2, 8, 6, 2), zero, identity, zero, identity, 17),
        ((2, 8, 6, 2), nilpotent, identity, zero, identity, 23),
        ((2, 8, 6, 2), first, second, first, second, 20),
        ((2, 8, 7, 1), zero, identity, first, second, 20),
        ((2, 8, 7, 1), nilpotent, identity, first, s.Matrix([[0, h], [0, 1]]), 22),
    ):
        _, _, (U, V, _), W, _, _ = chart((x, y, (3,), profile))
        normal = {
            **dict(zip(U[3:, 2:], C.row_join(s.zeros(2, 1)))),
            **dict(zip(V[3:, 2:], D.row_join(s.zeros(2, 1)))),
            **dict(zip(U[:2, :2], M)), **dict(zip(V[:2, :2], N)),
        }
        if profile[-1] == 1:
            normal[V[2, 0]] = 0
        assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == expected
    print("quartic final layout second two: five fixed differential ranks verified")


def check_quartic_final_layout_rank_three_final():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    _, _, (U, V, _), W, _, _ = chart((x, y, (3,), (2, 9, 6, 1)))
    h = s.Symbol("h")
    normal = {
        **dict(zip(U[3:, 2:], [1, 0, 0, 0, 0, 0])),
        **dict(zip(V[3:, 2:], [0, 0, 0, 0, 1, 0])),
        **dict(zip(U[:2, :2], [1, 0, 0, 0])),
        **dict(zip(V[:2, :2], [0, h, 0, 1])),
        V[2, 0]: 0,
    }
    assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == 20
    print("quartic final layout rank three final: differential rank 20 verified")


def check_quartic_final_layout_rank_two_blocks():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    u, v, w = s.symbols("u v w")
    for profile, ranks in (
        ((2, 7, 7, 2), (2, 3, 5, 2)),
        ((2, 8, 6, 2), (2, 4, 4, 2)),
        ((2, 8, 7, 1), (2, 4, 5, 1)),
        ((2, 9, 5, 2), (2, 5, 3, 2)),
        ((2, 9, 6, 1), (2, 5, 4, 1)),
    ):
        _, compressed, (U, V, _), W, _, _ = chart((x, y, (2,), profile))
        P, Q = U[:3, :2], V[:3, :2]
        X0, A, X = P[:1, :], P[1:2, :], P[2:, :]
        Y0, B, Y = Q[:1, :], Q[1:2, :], Q[2:, :]
        C, D = U[3:, 3:], V[3:, 3:]
        c, p, d, q = C[:, 0], C[:, 1], D[:, 0], D[:, 1]
        normal = dict.fromkeys(U[3:, 2].col_join(V[3:, 2]), 0)
        first, second, third, fourth = [dense(block).xreplace(normal) for block, _ in compressed]
        assert W.todok() == {(0, 2): 1, (1, 3): 1}
        assert tuple(rank for _, rank in compressed) == ranks
        assert first == s.zeros(4, 1).row_join(D.col_join(-C))
        assert second == (
            s.zeros(2, 2).row_join(Y.col_join(-X)).row_join(s.zeros(2, 3))
            .col_join((-q).row_join(p).row_join(c*B-d*A).row_join(s.zeros(2, 1)).row_join(d)
                      .row_join(s.zeros(2, 1)))
            .col_join(s.zeros(2, 5).row_join(C))
        )
        assert third == (
            (-Y).row_join(X).row_join(s.zeros(1, 3))
            .col_join(Y0.row_join(-X0).row_join(X0).row_join(s.zeros(1, 1)))
            .col_join(B.row_join(-A).row_join(A).row_join(s.zeros(1, 1)))
            .col_join(s.zeros(1, 4).row_join(X).row_join(s.zeros(1, 1)))
            .col_join((d*B).row_join(-d*A).row_join(s.zeros(2, 2)).row_join(q))
        )
        assert fourth == Q
        pencil = (u*U+v*V+w*W).xreplace(normal)
        assert s.expand(pencil.det(method="domain-ge")-w*(u*P[1:, :]+v*Q[1:, :]).det()*(u*C+v*D).det()) == 0
    print("quartic final layout rank two: normalized formulas for five strata verified")


def check_quartic_final_layout_rank_two_fourth_one():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2,), (2, 9, 6, 1)))
    a, b, t, l = s.symbols("a b t l")
    normal = {
        **dict(zip(U[3:, 2:], [0, l, 1, 0, 0, 0])),
        **dict(zip(V[3:, 2:], [0, 0, 0, 0, 1, 0])),
        **dict(zip(U[1:3, :2], [a, 0, 1, 0])),
        **dict(zip(V[:3, :2], [0, t, 0, b, 0, 1])),
    }
    assert second_differential_rank([matrix.xreplace(normal) for matrix in (U, V, W)]) == 19
    print("quartic final layout rank-two fourth one: fixed differential rank 19 verified")


def check_quartic_final_layout_rank_two_third_five_fourth_one():
    x, y = (0, 0, 1, 1, 1), (1, 1, 1, 2, 2)
    _, _, (U, V, _), W, _, _ = chart((x, y, (2,), (2, 8, 7, 1)))
    a, b, t, l = s.symbols("a b t l")
    normal = {
        **dict(zip(U[3:, 2:], [0, l, 0, 0, 0, 0])),
        **dict(zip(V[3:, 2:], [0, 0, 1, 0, 1, 0])),
        **dict(zip(U[1:3, :2], [a, 0, 1, 0])),
        **dict(zip(V[:3, :2], [0, t, 0, b, 0, 1])),
    }
    normalized = [matrix.xreplace(normal) for matrix in (U, V, W)]
    assert second_differential_rank(normalized) == 20
    assert second_differential_rank([matrix.subs(l, 0) for matrix in normalized]) <= 20
    print("quartic final layout rank-two third five fourth one: fixed differential rank bound 20 verified")


if __name__ == "__main__":
    check_moving_family()
    check_companion()
    check_moving_quartic()
    check_free_linear_factor()
    check_singular_quartic_tails()
    check_fixed_quartic_tail()
    check_non_schur_quartic()
    check_moving_pencil_quartic()
    check_moving_pencil_companion()
    check_moving_cubic()
    check_parallel_tail_cubic()
    check_double_rank_two_cubic()
    check_mixed_rank_cubic()
    check_reverse_mixed_cubic()
    check_single_rank_cubic()
    check_proportional_quartic()
    check_proportional_companion()
    check_rank_one_pencil_quartic()
    check_rank_one_companion()
    check_tail_normal_form_quartic()
    check_zero_column_quartic()
    check_head_boundary_quartic()
    check_lower_incidence_quartic()
    check_independent_rows_quartic()
    check_rank_one_w_quartic()
    check_two_quadratics_quartic()
    check_cubic_factor_quartic()
    check_invariant_line_quartic()
    check_rectangular_pencil_invertible_ends()
    check_rectangular_pencil_cyclic_rows()
    check_rectangular_pencil_eigenrow()
    check_complement_quadratic_cubic()
    check_two_column_complement_cubic()
    check_bordered_complement_cubic()
    check_full_w_cubic()
    check_dual_full_w_cubic()
    check_jordan_complement_cubic()
    check_middle_rank_two_cubic()
    check_middle_rank_two_companion()
    check_rank_one_middle_moving_cubic()
    check_rank_one_middle_companion_cubic()
    check_rank_one_middle_final_cubic()
    check_both_bordered_cubic()
    check_both_bordered_companion_cubic()
    check_both_bordered_rank_two_cubic()
    check_both_bordered_rank_two_boundary()
    check_both_bordered_rank_two_zero_tail()
    check_both_bordered_rank_two_proportional_tail()
    check_last_cubic_invertible_first_endpoint()
    check_last_cubic_singular_endpoints()
    check_last_cubic_invertible_second_endpoint()
    check_last_cubic_rank_two_independent_rows()
    check_last_cubic_rank_two_proportional_rows()
    check_last_cubic_rank_two_rank_seven()
    check_last_cubic_rank_two_rank_eight()
    check_last_cubic_final_stratum()
    check_quartic_rank_two_quotient_rows()
    check_quartic_rank_two_quotient_companion()
    check_quartic_rank_two_quotient_final()
    check_two_quadratic_pencils_first_endpoints()
    check_two_quadratic_pencils_rank_two_boundary()
    check_two_quadratic_pencils_rank_one_boundary()
    check_quartic_three_by_four_rank_one_arrow()
    check_quartic_three_by_four_rank_two_arrow()
    check_quartic_three_rows_with_terminal_scalar()
    check_quartic_bordered_terminal_scalar()
    check_quartic_bordered_terminal_companion()
    check_quartic_bordered_rank_one_terminal()
    check_quartic_two_linear_tail()
    check_quartic_proportional_tail_open()
    check_quartic_proportional_tail_rank_two()
    check_quartic_proportional_tail_invertible()
    check_quartic_proportional_tail_final()
    check_quartic_double_pencil_lower_rank()
    check_quartic_double_pencil_minimal_third()
    check_quartic_double_pencil_fourth_two()
    check_quartic_double_pencil_last_lower_rank()
    check_quartic_double_pencil_last()
    check_quartic_double_pencil_one_one_fourth()
    check_quartic_double_pencil_one_one_fourth_three()
    check_quartic_double_pencil_one_one_zero_row()
    check_quartic_double_pencil_one_one_third_four()
    check_quartic_double_pencil_one_one_final()
    check_quartic_two_linear_head()
    check_quartic_two_linear_head_rank_two()
    check_quartic_two_linear_head_third_one_fixed()
    check_quartic_two_linear_head_third_one_final()
    check_quartic_two_linear_head_second_two()
    check_quartic_two_linear_head_final_two()
    check_quartic_bordered_two_third_three()
    check_quartic_bordered_two_one_one_final()
    check_quartic_bordered_two_two_one_ranks()
    check_quartic_bordered_two_zero_central()
    check_quartic_bordered_two_fourth_one()
    check_quartic_bordered_two_zero_d_final()
    check_quartic_bordered_two_second_third_two()
    check_quartic_bordered_two_second_three_third_two()
    check_quartic_bordered_two_final()
    check_quartic_final_layout_rank_one()
    check_quartic_final_layout_common_kernel()
    check_quartic_final_layout_second_two()
    check_quartic_final_layout_rank_three_final()
    check_quartic_final_layout_rank_two_blocks()
    check_quartic_final_layout_rank_two_fourth_one()
    check_quartic_final_layout_rank_two_third_five_fourth_one()
