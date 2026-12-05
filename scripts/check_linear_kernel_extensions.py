#!/usr/bin/env python3
"""Exact certificates for the Schur first nets with a linear primitive kernel.

The five regular 2x2 quotient types, their cross Hom spaces and Ext dimension
are checked first.  The subsequent certificates describe complete extension
orbit data: eight non-scalar double-line orbits, ten split-conic orbits,
the smooth-conic binary-quintic representation, and eighteen parameter-free
nodal orbits plus two one-parameter families.  Completion and AS
recognition are separate questions and are not asserted by this script.
"""
from itertools import combinations_with_replacement, product

import sympy as s

from check_rank_drop_completion import U, V, W, VARIABLES, K, J, unit, linear_vector
from check_jordanian_completion import net_schur_rank
from check_relation_net import net_gauge
from check_tensor_obstruction import matrix_rank

JORDAN_Q = W*s.eye(2)+U*J
SPLIT_Q = s.diag(U, V)
CROSS_Q = s.Matrix([[U, W], [0, V]])
SMOOTH_Q = s.Matrix([[U, V], [W, -U]])
JORDAN_QUADRICS = (U**2, U*V, V**2)
FIRST_QUADRICS = (V**2, V*W, W**2)
SECOND_QUADRICS = (U**2, U*W, W**2)
X, Y = s.symbols('s t')
CONIC = s.Matrix([X*Y, X**2, -Y**2])
SPINOR = s.Matrix([X, -Y])


def hom_equations(source, target):
    """Coefficient matrix of target*A-B*source for square Kronecker nets."""
    n, m = source.cols, target.cols
    elements = [unit(row, col, (m, n)) for row in range(m) for col in range(n)]
    return s.Matrix.hstack(*(linear_vector(target*a) for a in elements),
                           *(linear_vector(-a*source) for a in elements))


def extension_gauge(q):
    columns = []
    for row in range(3):
        for col in range(2):
            e = unit(row, col, (3, 2))
            columns.extend((linear_vector(K*e), linear_vector(e*q)))
    return s.Matrix.hstack(*columns)


def check_five_quotients():
    cases = [('scalar', W*s.eye(2), W**2, 1, 4),
             ('Jordan', JORDAN_Q, W**2, 2, 2),
             ('split', SPLIT_Q, U*V, 2, 2),
             ('cross', CROSS_Q, U*V, 3, 1),
             ('smooth', SMOOTH_Q, -U**2-V*W, 3, 1)]
    assert matrix_rank(hom_equations(K, K)) == 17
    for name, q, determinant, arrow_rank, end_dim in cases:
        assert s.expand(q.det()-determinant) == 0
        coefficients = s.Matrix.hstack(*(s.Matrix(list(q.diff(z))) for z in VARIABLES))
        assert matrix_rank(coefficients) == arrow_rank
        assert 8-matrix_rank(hom_equations(q, q)) == end_dim
        assert matrix_rank(hom_equations(K, q)) == 12
        assert matrix_rank(hom_equations(q, K)) == 12
        assert matrix_rank(extension_gauge(q)) == 12
        print(name, 'quotient: determinant', determinant, 'arrow rank', arrow_rank,
              'End dimension', end_dim, 'cross Hom zero; Ext dimension 6.', flush=True)


def jordan_ext_pair(c):
    f0, g0 = list(s.Matrix([[U, V, W]])*c)
    f = s.expand(f0.subs(W, 0))
    h = s.expand((f0-f)/W)
    g = s.expand((g0-U*h).subs(W, 0))
    return s.Matrix([f, g])


def jordan_ext_vector(c):
    return s.Matrix([s.Poly(q, U, V).coeff_monomial(m)
                     for q in jordan_ext_pair(c) for m in JORDAN_QUADRICS])


def jordan_lift(f, g):
    def column(q):
        p = s.Poly(q, U, V)
        return s.Matrix([p.coeff_monomial(U**2)*U+p.coeff_monomial(U*V)*V,
                         p.coeff_monomial(V**2)*V, 0])
    return column(f).row_join(column(g))


def check_jordan_extension_space():
    columns = []
    for i in range(3):
        for j in range(2):
            e = unit(i, j, (3, 2))
            for c in (K*e, e*JORDAN_Q):
                assert jordan_ext_pair(c) == s.zeros(2, 1)
                columns.append(linear_vector(c))
    gauge = s.Matrix.hstack(*columns)
    assert matrix_rank(gauge) == 12
    basis = [jordan_lift(m, 0) for m in JORDAN_QUADRICS]+[jordan_lift(0, m) for m in JORDAN_QUADRICS]
    assert s.Matrix.hstack(*(jordan_ext_vector(c) for c in basis)) == s.eye(6)
    t = s.Matrix.hstack(*(jordan_ext_vector(c*J) for c in basis))
    assert t == s.zeros(3, 6).col_join(s.eye(3).row_join(s.zeros(3)))
    print('Ext quotient: dimension 6; normal pair (f,g); J(f,g)=(0,f).', flush=True)


def check_jordan_finite_arrow_action():
    a, d, h = s.symbols('a d h', nonzero=True)
    b, c, e = s.symbols('b c e')
    aa = s.Matrix([[a, 0, b], [c, d, e], [0, 0, h]])
    substitution = dict(zip(VARIABLES, list(aa*s.Matrix(VARIABLES))))
    aq = s.diag(a/h, 1)
    bq = s.Matrix([[a, b], [0, h]])
    assert (JORDAN_Q.subs(substitution, simultaneous=True)-bq*JORDAN_Q*aq.inv()).applyfunc(s.factor) == s.zeros(2)
    assert (K.subs(substitution, simultaneous=True)
            -aa.det()*aa.inv().T*K*aa.inv()).applyfunc(s.factor) == s.zeros(3)
    fvars, gvars = s.symbols('f0:3'), s.symbols('g0:3')
    f = sum(x*m for x, m in zip(fvars, JORDAN_QUADRICS))
    g = sum(x*m for x, m in zip(gvars, JORDAN_QUADRICS))
    cp = aa.T*jordan_lift(f, g).subs(substitution, simultaneous=True)*aq
    binary_sub = {U: a*U, V: c*U+d*V}
    expected_f = (a/h)*f.subs(binary_sub, simultaneous=True)
    # U outside the derivatives is a new-coordinate U, so substitute first.
    expected_g = g.subs(binary_sub, simultaneous=True)-(a/h)*U*(
        b*s.diff(f, U).subs(binary_sub, simultaneous=True)
        +e*s.diff(f, V).subs(binary_sub, simultaneous=True))
    assert (jordan_ext_pair(cp)-s.Matrix([expected_f, expected_g])).applyfunc(s.factor) == s.zeros(2, 1)
    print('Finite Borel arrow action verified as a rational-function identity.', flush=True)


def check_partner_rank_bound(matrix, quotient_zero, expected_rank):
    koszul_incidence = sum(
        (s.kronecker_product(matrix.diff(z), K.diff(z)) for z in VARIABLES),
        s.zeros(15),
    )
    assert matrix_rank(koszul_incidence) == 13
    assert matrix_rank(matrix.subs(quotient_zero)) == expected_rank


def check_jordan_eight_representatives():
    cases = [(U**2, 0), (U**2, U*V), (U**2, V**2),
             (U*V, 0), (U*V, V**2), (V**2, 0),
             (V**2, U**2), (V**2-U**2, 0)]
    for number, (f, g) in enumerate(cases, 1):
        c = jordan_lift(f, g)
        m = K.row_join(c).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
        matrices = [m.diff(z) for z in VARIABLES]
        assert net_schur_rank(matrices) == 49
        right = s.Matrix([U, V, W, 0, 0])
        left = s.Matrix([[W**2*U, W**2*V, W**3, -W*f, U*f-W*g]])
        assert (m*right).applyfunc(s.expand) == s.zeros(5, 1)
        assert (left*m).applyfunc(s.expand) == s.zeros(1, 5)
        assert (m.adjugate()-right*left).applyfunc(s.expand) == s.zeros(5)
        assert s.gcd_list(list(left)) == 1
        assert matrix_rank(m) == 4
        check_partner_rank_bound(m, {U: 0, V: 1, W: 0}, 3 if number in (3, 5, 6, 7, 8) else 2)
        stabilizer_dim = 59-matrix_rank(net_gauge(matrices))
        print(number, 'f,g=', (f, g), 'Theta=49, kernel degrees=(1,3), stabilizer=',
              stabilizer_dim, flush=True)


def split_ext_pair(c):
    f, g = list(s.Matrix([[U, V, W]])*c)
    return s.Matrix([s.expand(f.subs(U, 0)), s.expand(g.subs(V, 0))])


def split_ext_vector(c):
    f, g = split_ext_pair(c)
    return s.Matrix([s.Poly(f, V, W).coeff_monomial(m) for m in FIRST_QUADRICS]
                    +[s.Poly(g, U, W).coeff_monomial(m) for m in SECOND_QUADRICS])


def split_lift(f, g):
    p, q = s.Poly(f, V, W), s.Poly(g, U, W)
    return s.Matrix([[0, q.coeff_monomial(U**2)*U+q.coeff_monomial(U*W)*W],
                     [p.coeff_monomial(V**2)*V+p.coeff_monomial(V*W)*W, 0],
                     [p.coeff_monomial(W**2)*W, q.coeff_monomial(W**2)*W]])


def check_split_extension_space():
    gauge = []
    for i in range(3):
        for j in range(2):
            e = unit(i, j, (3, 2))
            for c in (K*e, e*SPLIT_Q):
                assert split_ext_pair(c) == s.zeros(2, 1)
                gauge.append(linear_vector(c))
    assert matrix_rank(s.Matrix.hstack(*gauge)) == 12
    basis = [split_lift(f, 0) for f in FIRST_QUADRICS]+[split_lift(0, g) for g in SECOND_QUADRICS]
    assert s.Matrix.hstack(*(split_ext_vector(c) for c in basis)) == s.eye(6)
    print('Split Ext quotient: dimension 6, binary pairs on the two components.', flush=True)


def check_split_finite_arrow_action():
    a, b, c = s.symbols('a b c', nonzero=True)
    alpha, beta = s.symbols('alpha beta')
    aa = s.Matrix([[a, 0, 0], [0, b, 0], [alpha, beta, c]])
    substitution = dict(zip(VARIABLES, aa*s.Matrix(VARIABLES)))
    assert SPLIT_Q.subs(substitution, simultaneous=True) == s.diag(a, b)*SPLIT_Q
    assert (K.subs(substitution, simultaneous=True)
            -aa.det()*aa.inv().T*K*aa.inv()).applyfunc(s.factor) == s.zeros(3)
    ff, gg = s.symbols('f0:3'), s.symbols('g0:3')
    f = sum(x*m for x, m in zip(ff, FIRST_QUADRICS))
    g = sum(x*m for x, m in zip(gg, SECOND_QUADRICS))
    cp = aa.T*split_lift(f, g).subs(substitution, simultaneous=True)
    expected = s.Matrix([f.subs({V: b*V, W: beta*V+c*W}, simultaneous=True),
                         g.subs({U: a*U, W: alpha*U+c*W}, simultaneous=True)])
    assert (split_ext_pair(cp)-expected).applyfunc(s.expand) == s.zeros(2, 1)
    # The four affine parameters are independent: c/b, beta/b, c/a, alpha/a.
    p, q = s.symbols('p q', nonzero=True)
    r, t = s.symbols('r t')
    specialization = {c: 1, b: 1/p, beta: r/p, a: 1/q, alpha: t/q}
    assert s.Matrix([c/b, beta/b, c/a, alpha/a]).subs(specialization) == s.Matrix([p, r, q, t])
    print('Full finite arrow action and surjection onto Aff1 x Aff1 verified.', flush=True)


def split_representatives():
    fs = [V**2, V*W, W**2, W**2-V**2]
    gs = [U**2, U*W, W**2, W**2-U**2]
    return fs, gs


def check_split_sixteen_and_ten():
    fs, gs = split_representatives()
    for i, j in product(range(4), repeat=2):
        m = K.row_join(split_lift(fs[i], gs[j])).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
        assert net_schur_rank([m.diff(z) for z in VARIABLES]) == 49
    print('All sixteen ordered split representatives are Schur (Theta rank 49).', flush=True)
    right = s.Matrix([U, V, W, 0, 0])
    for i, j in combinations_with_replacement(range(4), 2):
        f, g = fs[i], gs[j]
        m = K.row_join(split_lift(f, g)).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
        left = s.Matrix([[U**2*V, U*V**2, U*V*W, -V*f, -U*g]])
        assert (m*right).applyfunc(s.expand) == s.zeros(5, 1)
        assert (left*m).applyfunc(s.expand) == s.zeros(1, 5)
        assert (m.adjugate()-right*left).applyfunc(s.expand) == s.zeros(5)
        assert s.gcd_list(list(left)) == 1
        assert matrix_rank(m) == 4
        check_partner_rank_bound(m, {U: 0, V: 0, W: 1}, 3 if max(i, j) >= 2 else 2)
        print('unordered type', (i, j), 'primitive kernel degrees (1,3), h=1.', flush=True)


def smooth_quintic(extension):
    at = extension.subs(dict(zip(VARIABLES, CONIC)), simultaneous=True)
    return s.expand((CONIC.T*at*SPINOR)[0])


def smooth_arrow_matrix(g):
    a, b, c, d = list(g)
    return s.Matrix([[a*d+b*c, a*c, -b*d],
                     [2*a*b, a*a, -b*b],
                     [-2*c*d, -c*c, d*d]])


def check_smooth_conic():
    assert matrix_rank(hom_equations(SMOOTH_Q, K)) == 12
    assert matrix_rank(hom_equations(K, SMOOTH_Q)) == 12
    assert matrix_rank(hom_equations(K, K)) == 17
    assert matrix_rank(hom_equations(SMOOTH_Q, SMOOTH_Q)) == 7
    print('Smooth quotient: cross Hom zero and End(K)=End(Q)=C.', flush=True)

    gauge = extension_gauge(SMOOTH_Q)
    ambient = [variable*unit(row, column, (3, 2))
               for row in range(3) for column in range(2) for variable in VARIABLES]
    monomials = [X**(5-j)*Y**j for j in range(6)]
    restriction = s.Matrix([[s.Poly(smooth_quintic(e), X, Y).coeff_monomial(m)
                             for e in ambient] for m in monomials])
    assert matrix_rank(gauge) == 12 and matrix_rank(restriction) == 6
    assert restriction*gauge == s.zeros(6, 12)
    b = s.symbols('b0:6')
    c = s.Matrix([[b[1]*V+b[2]*U, 0], [b[0]*V, 0],
                  [-b[3]*U+b[4]*W, -b[5]*W]])
    assert smooth_quintic(c) == sum(b[j]*monomials[j] for j in range(6))
    print('Smooth Ext quotient -> Sym^5(C^2): six monomial lifts verified.',
          flush=True)

    assert SMOOTH_Q.subs(dict(zip(VARIABLES, CONIC)), simultaneous=True) == SPINOR*s.Matrix([[Y, X]])
    r = s.Matrix([U, V, W, 0, 0])
    ell = (SMOOTH_Q.det()*s.Matrix([[U, V, W]])).row_join(-s.Matrix([[U, V, W]])*c*SMOOTH_Q.adjugate())
    m = K.row_join(c).col_join(s.zeros(2, 3).row_join(SMOOTH_Q))
    assert (m.adjugate()-r*ell).applyfunc(s.expand) == s.zeros(5)
    restricted = ell[:, 3:].subs(dict(zip(VARIABLES, CONIC)), simultaneous=True)
    assert (restricted-smooth_quintic(c)*s.Matrix([[Y, X]])).applyfunc(s.expand) == s.zeros(1, 2)
    print('Universal adjugate identity and the degree-five conic rank-drop divisor verified.',
          flush=True)

    parameter = s.symbols('a', nonzero=True)
    diagonal = s.diag(1, -1)
    for g in (s.Matrix([[1, parameter], [0, 1]]),
              s.Matrix([[1, 0], [parameter, 1]]), s.diag(parameter, 1/parameter)):
        a = smooth_arrow_matrix(g)
        r2 = diagonal*g*diagonal
        transformed_z = a*s.Matrix(VARIABLES)
        substitution = dict(zip(VARIABLES, transformed_z))
        assert (a.T*K.subs(substitution, simultaneous=True)*a-K).applyfunc(s.cancel) == s.zeros(3)
        assert (r2.inv()*SMOOTH_Q.subs(substitution, simultaneous=True)*r2-SMOOTH_Q).applyfunc(s.cancel) == s.zeros(2)
        changed_c = a.T*c.subs(substitution, simultaneous=True)*r2
        xg, yg = g*s.Matrix([X, Y])
        assert s.cancel(smooth_quintic(changed_c)-smooth_quintic(c).subs({X: xg, Y: yg}, simultaneous=True)) == 0
    print('SL2 upper/lower unipotents and torus act by F(s,t) -> F(g(s,t)).', flush=True)


def cross_restrictions(extension):
    r = s.Matrix([[U, V, W]])*extension
    f = s.expand(r[0].subs(U, 0))
    g = s.expand((U*r[1]-W*r[0]).subs(V, 0))
    return f, g


def cross_lift(f, g):
    """Lift a glued quadratic/cubic pair to its six-coefficient extension."""
    f, g = s.sympify(f), s.sympify(g)
    assert s.expand(g.subs(U, 0)+W*f.subs(V, 0)) == 0
    a2 = s.Poly(f, V, W).coeff_monomial(W**2)
    second = s.cancel((g+a2*W**3)/U)
    result = split_lift(f, second)
    actual = cross_restrictions(result)
    assert s.expand(actual[0]-f) == s.expand(actual[1]-g) == 0
    return result


def check_cross_conic():
    assert matrix_rank(hom_equations(CROSS_Q, CROSS_Q)) == 7
    assert matrix_rank(hom_equations(CROSS_Q, K)) == matrix_rank(hom_equations(K, CROSS_Q)) == 12
    gauge = extension_gauge(CROSS_Q)
    ambient = [z*unit(row, col, (3, 2))
               for row in range(3) for col in range(2) for z in VARIABLES]
    images = []
    for c in ambient:
        f, g = cross_restrictions(c)
        assert s.expand(g.subs(U, 0)+W*f.subs(V, 0)) == 0
        images.append(s.Matrix([s.Poly(f, V, W).coeff_monomial(m)
                                for m in (V**2, V*W, W**2)] +
                               [s.Poly(g, U, W).coeff_monomial(m)
                                for m in (U**3, U**2*W, U*W**2)]))
    quotient = s.Matrix.hstack(*images)
    assert matrix_rank(gauge) == 12 and matrix_rank(quotient) == 6
    assert quotient*gauge == s.zeros(6, 12)
    a0, a1, a2, b0, b1, b2 = s.symbols('a0:3 b0:3')
    c = s.Matrix([[0, b0*U+b1*W], [a0*V+a1*W, 0], [a2*W, b2*W]])
    f, g = cross_restrictions(c)
    assert f == a0*V**2+a1*V*W+a2*W**2
    assert g == b0*U**3+b1*U**2*W+b2*U*W**2-a2*W**3

    la, lb, le = s.symbols('alpha beta epsilon', nonzero=True)
    lc, ld = s.symbols('gamma delta')
    arrow = s.Matrix([[la, 0, 0], [0, lb, 0], [lc, ld, le]])
    source = s.Matrix([[le/la, -lc/la], [0, 1]])
    target = s.Matrix([[le, ld], [0, lb]])
    substitution = dict(zip(VARIABLES, arrow*s.Matrix(VARIABLES)))
    assert (CROSS_Q.subs(substitution, simultaneous=True)-target*CROSS_Q*source.inv()).applyfunc(s.cancel) == s.zeros(2)
    assert (arrow.T*K.subs(substitution, simultaneous=True)*arrow-arrow.det()*K).applyfunc(s.cancel) == s.zeros(3)
    transformed = la*arrow.T*c.subs(substitution, simultaneous=True)*source
    fp, gp = cross_restrictions(transformed)
    assert s.cancel(fp-le*f.subs({V: lb*V, W: ld*V+le*W}, simultaneous=True)) == 0
    assert s.cancel(gp-g.subs({U: la*U, W: lc*U+le*W}, simultaneous=True)) == 0

    m = K.row_join(c).col_join(s.zeros(2, 3).row_join(CROSS_Q))
    r = s.Matrix([U, V, W, 0, 0])
    zrow = s.Matrix([[U, V, W]])
    ell = (CROSS_Q.det()*zrow).row_join(-zrow*c*CROSS_Q.adjugate())
    assert (m.adjugate()-r*ell).applyfunc(s.expand) == s.zeros(5)
    assert (ell[:, 3:].subs(U, 0)-s.Matrix([[-V*f, W*f]])).applyfunc(s.expand) == s.zeros(1, 2)
    assert (ell[:, 3:].subs(V, 0)-s.Matrix([[0, -g]])).applyfunc(s.expand) == s.zeros(1, 2)
    print('Cross quotient: Hom cross=0, End=1, gauge rank12, glued restriction rank6.', flush=True)
    print('Canonical six coefficients, full triangular stabilizer action, and universal adjugate verified.', flush=True)


def check_cross_orbit_representatives():
    # The zero-node strata: fourteen projective orbits, including a zero
    # section on one component.  These zeros must not be discarded.
    cases = [(f, g) for f, g in product(
        (s.Integer(0), V**2, V*W),
        (s.Integer(0), U**3, U**2*W, U*W**2, U*W*(W-U))) if f != 0 or g != 0]
    # Four further discrete types where the two node values are nonzero.
    cases += [(f, g) for f, g in product(
        (W**2, W*(W-V)), (-W**3, -W**2*(W-U)))]
    assert len(cases) == 18
    right = s.Matrix([U, V, W, 0, 0])
    zrow = s.Matrix([[U, V, W]])
    factors = {1: 0, U: 0, V: 0}
    for f, g in cases:
        c = cross_lift(f, g)
        m = K.row_join(c).col_join(s.zeros(2, 3).row_join(CROSS_Q))
        assert net_schur_rank([m.diff(z) for z in VARIABLES]) == 49
        left = (U*V*zrow).row_join(-zrow*c*CROSS_Q.adjugate())
        assert (m.adjugate()-right*left).applyfunc(s.expand) == s.zeros(5)
        expected = U if f == 0 else V if g == 0 else s.Integer(1)
        actual = s.Poly(s.gcd_list(list(left)), *VARIABLES).monic().as_expr()
        assert actual == expected
        factors[expected] += 1
    assert factors == {1: 12, U: 4, V: 2}

    parameter = s.symbols('lambda', nonzero=True)
    g = -W*(W-U)*(W-parameter*U)
    for f in (W**2, W*(W-V)):
        c = cross_lift(f, g)
        # The class is nonzero at every parameter: its W^2 coefficient is 1.
        # Together with End(Q)=C and the exact Ext quotient above, this
        # certifies Schur at every point, rather than only at a generic point.
        assert s.Poly(cross_restrictions(c)[0], V, W).coeff_monomial(W**2) == 1
    # The two generators of the anharmonic S3 identifications are affine
    # changes of the cubic's three roots.  These are rational identities.
    assert s.expand(g.subs(W, U-W)+g.subs(parameter, 1-parameter)) == 0
    assert s.cancel(g.subs(W, parameter*W)
                    -parameter**3*g.subs(parameter, 1/parameter)) == 0
    print('Cross orbit table: all 18 parameter-free orbit representatives are Schur; '
          'adjugate factors (1,u,v) occur (12,4,2) times.', flush=True)
    print('Both one-parameter families have nonzero class everywhere; '
          'the anharmonic S3 identities hold exactly.', flush=True)


def main():
    check_five_quotients()
    check_jordan_extension_space()
    check_jordan_finite_arrow_action()
    check_jordan_eight_representatives()
    check_split_extension_space()
    check_split_finite_arrow_action()
    check_split_sixteen_and_ten()
    check_smooth_conic()
    check_cross_conic()
    check_cross_orbit_representatives()


if __name__ == '__main__':
    main()
