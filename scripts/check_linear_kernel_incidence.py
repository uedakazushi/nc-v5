#!/usr/bin/env python3
"""Exact block-incidence certificates; no universal linear-kernel exclusion.

The manuscript proves the general rank and tangent statements and the
all-parameter simple-spectrum exclusion.  This entry checks Laurent and
Cauchy identities symbolically, verifies the finite support partition,
and checks rational examples, including a full-incidence nonquadratic point.
The support representatives are not a substitute for the all-point proof.
"""
from pathlib import Path
import sys
from collections import Counter
from itertools import combinations

SCRIPT_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(SCRIPT_DIR))

import sympy as s
from analyze_candidate import analyze
from check_jordanian_completion import net_schur_rank

U, V, W = s.symbols('u v w')
Z = (U, V, W)
X = s.symbols('x')
K = s.Matrix([[0, -W, V], [W, 0, -U], [-V, U, 0]])
Q = s.Matrix([[U, V], [W, -U]])


def unit(row, column):
    result = s.zeros(3, 2)
    result[row, column] = 1
    return result


EXT_BASIS = (-V*unit(1, 0), -V*unit(0, 0), V*unit(0, 1),
             W*unit(0, 0), -W*unit(0, 1), W*unit(2, 1))


def coefficients(matrix):
    return [matrix.diff(z) for z in Z]


def evaluate(matrix, net):
    return sum((s.kronecker_product(a, b)
                for a, b in zip(coefficients(matrix), net)),
               s.zeros(5*matrix.rows, 5*matrix.cols))


def laurent_extension(c):
    answer = 0
    for row, multiplier in enumerate((1, X, -1/X)):
        alpha, beta, gamma = [c[row, 0].coeff(z) for z in Z]
        eta, epsilon, zeta = [c[row, 1].coeff(z) for z in Z]
        answer += multiplier*(gamma+eta+(epsilon-alpha)*X-beta*X**2-zeta/X)
    return s.expand(answer)


def coefficient_vector(c):
    return s.Matrix([c[row, col].coeff(z)
                     for row in range(3) for col in range(2) for z in Z])


def block_data(net):
    kn, qn = evaluate(K, net), evaluate(Q, net)
    left = s.Matrix.hstack(*kn.T.nullspace()).T
    right = s.Matrix.hstack(*qn.nullspace())
    extension_map = s.Matrix.hstack(*(
        s.Matrix(list(left*evaluate(c, net)*right)) for c in EXT_BASIS))
    return kn, qn, left, right, extension_map


def first_net(c):
    return K.row_join(c).col_join(s.zeros(2, 3).row_join(Q))


def pair_from_nets(m, net):
    first = s.zeros(15, 5)
    for arrow, matrix in enumerate(coefficients(m)):
        for row in range(5):
            for column in range(5):
                first[3*row+arrow, column] = matrix[row, column]
    second = s.Matrix.hstack(*s.Matrix.hstack(*net).nullspace())
    assert first.shape == (15, 5) and second.shape == (15, 10)
    return first, second


def check_extension_coordinates():
    assert [laurent_extension(c) for c in EXT_BASIS] == [X**j for j in (3, 2, 1, 0, -1, -2)]
    gauge = [K*unit(row, col) for row in range(3) for col in range(2)]
    gauge += [unit(row, col)*Q for row in range(3) for col in range(2)]
    assert all(laurent_extension(c) == 0 for c in gauge)
    vectors = s.Matrix.hstack(*(coefficient_vector(c) for c in gauge))
    assert vectors.rank() == 12
    assert vectors.row_join(s.Matrix.hstack(*(coefficient_vector(c) for c in EXT_BASIS))).rank() == 18
    print('Extension coordinates: 18 coefficients / 12 gauge directions = 6 Laurent monomials.')


def check_rankone_open_examples():
    for values, r_values, s_values in (
        ((1, 2, 3, 4, 5), (1, 1, 1, 1, 1), (1, 1, 1, 1, 1)),
        ((-3, -1, 2, 4, 7), (1, 2, -1, 3, 2), (2, 1, -2, 1, 3)),
    ):
        a = s.diag(*values)
        r, row_s = s.Matrix(r_values), s.Matrix(1, 5, s_values)
        b = (-s.eye(5)+r*row_s)*a.inv()
        net = [s.eye(5), a, b]
        assert net_schur_rank(net) == 49
        assert (a*b-b*a).rank() == 2 and (s.eye(5)+b*a).rank() == 1
        kn, qn, _, _, extension_map = block_data(net)
        assert kn.rank() == 12 and qn.rank() == 6
        assert extension_map.rank() == 6

        # Independently check the weighted bilinear identity for every
        # extension basis vector, with arbitrary nonzero weights in the
        # second example. The general identity is proved algebraically.
        diagonal = s.diag(*r_values)
        normalized_b = diagonal.inv()*b*diagonal
        normalized_s = row_s*diagonal
        p = s.Matrix.hstack(*s.Matrix.vstack(s.ones(1, 5), s.Matrix(1, 5, values)).nullspace()).T
        y = s.Matrix.hstack(*normalized_s.nullspace())
        lk = p.row_join(p*a).row_join(-p*a.inv())
        rq = (-a*y).col_join(y)
        normalized_net = [s.eye(5), a, normalized_b]
        for c in EXT_BASIS:
            f = laurent_extension(c)
            t = c[2, 1].coeff(W)
            fa = s.diag(*(f.subs(X, value) for value in values))
            expected = p*(fa-t*a.inv()*s.ones(5, 1)*normalized_s*a.inv())*y
            assert lk*evaluate(c, normalized_net)*rq == expected
        c = sum(EXT_BASIS, s.zeros(3, 2))
        phi = evaluate(first_net(c), net)
        assert phi.rank() == kn.rank()+qn.rank()+s.Matrix(
            block_data(net)[2]*evaluate(c, net)*block_data(net)[3]).rank()
    print('Two exact open-branch examples: Schur N, ranks K/Q = 12/6, extension map rank 6.')


def cauchy_example():
    a = s.diag(1, 2, 3, 4, 5)
    r = s.zeros(5)
    for row in range(2):
        for col in range(2, 5):
            r[row, col] = 1/(a[row, row]-a[col, col])
    b = (-s.eye(5)+r)*a.inv()
    c = s.Matrix([[s.Rational(17, 24)*U-s.Rational(1, 8)*V+s.Rational(15, 8)*W,
                   s.Rational(137, 60)*W],
                  [s.Rational(1, 120)*V, 0], [0, W]])
    return first_net(c), [s.eye(5), a, b], c


def check_cauchy_example():
    m, net, c = cauchy_example()
    a, b = net[1:]
    assert (a*b-b*a).rank() == 1 and (s.eye(5)+b*a).rank() == 2
    kn, qn, left, right, extension_map = block_data(net)
    assert (kn.rank(), qn.rank(), extension_map.rank()) == (11, 7, 5)
    assert left*evaluate(c, net)*right == s.zeros(4, 3)
    assert evaluate(m, net).rank() == 18
    assert laurent_extension(c) == s.expand(-s.prod(X-j for j in range(1, 6))/(120*X**2))
    s0, t0 = s.symbols('s0 t0')
    q0 = {U: s0*t0, V: s0**2, W: -t0**2}
    fc = (s.Matrix([[s0*t0, s0**2, -t0**2]])*c.subs(q0)*s.Matrix([s0, -t0]))[0]
    assert s.expand(fc-s.prod(s0-j*t0 for j in range(1, 6))/120) == 0
    result = analyze(*pair_from_nets(m, net))
    assert result['incidence_rank'] == 18
    assert result['one_factor_ranks'] == [5, 3, 5, 7]
    assert result['adjacent_ranks'] == [5, 10, 5, 10]
    assert result['bilateral_schur_rigidity_ranks'] == {'first': [49, 18], 'second': [49, 24]}
    assert result['dual_quadratic_dimensions']['3'] == [7, 5, 4, 5]
    assert not result['dual_is_quadratic']
    assert result['first_net']['primitive_kernel_degrees'] == [1, 3]
    assert result['first_net']['rank_drop_divisor_degree'] == 0
    assert result['status'] == 'excluded'
    print('Cauchy example: full support, Phi18, both Theta49, Psi(first/second)=18/24; '
          'degree-three overlaps (7,5,4,5), hence nonquadratic and non-AS.')



def _row_nullspace(matrix):
    return s.Matrix.hstack(*matrix.nullspace()).T


def _vec(matrix):
    return s.Matrix(list(matrix))


def check_rankone_support_boundaries():
    values = (1, 2, 3, 5, 7)
    a = s.diag(*values)
    ai = a.inv()
    monomials = (3, 2, 1, 0, -1, -2)
    summary = Counter()
    schur_count = 0
    rankone_normal_checks = 0
    direct_checks = 0
    representative_masks = {(1, 31), (1, 30), (31, 1), (30, 1),
                            (3, 28), (3, 31), (7, 28), (31, 31)}
    for rmask in range(1, 32):
        I = [i for i in range(5) if rmask & (1 << i)]
        for smask in range(1, 32):
            J = [i for i in range(5) if smask & (1 << i)]
            # With simple A the commutant is diagonal; these are exactly
            # the equality constraints on its five diagonal entries.
            rows = []
            for i in I:
                for j in J:
                    if i != j:
                        row = [0]*5
                        row[i], row[j] = 1, -1
                        rows.append(row)
            center_equations = s.Matrix(rows) if rows else s.zeros(0, 5)
            end_dimension = 5-center_equations.rank()
            assert end_dimension == 6-len(set(I) | set(J))
            if end_dimension != 1:
                summary['non_schur'] += 1
                continue
            schur_count += 1
            r = s.Matrix([(i+1) if i in I else 0 for i in range(5)])
            row_s = s.Matrix(1, 5, [(-1)**i*(i+2) if i in J else 0
                                   for i in range(5)])
            b = (-s.eye(5)+r*row_s)*ai
            net = [s.eye(5), a, b]
            right_y = s.Matrix.hstack(*row_s.nullspace())
            if len(I) >= 2 and len(J) >= 2:
                p = _row_nullspace(s.Matrix.vstack(r.T, (a*r).T))
                expected_commutator_rank = 2
                blocks = []
                for exponent in monomials:
                    f = s.diag(*(value**exponent if exponent >= 0
                                 else s.Rational(1, value**(-exponent)) for value in values))
                    correction = ai*r*row_s*ai if exponent == -2 else s.zeros(5)
                    blocks.append(p*(f-correction)*right_y)
                extension_map = s.Matrix.hstack(*(_vec(m) for m in blocks))
                if len(I) == 2:
                    assert extension_map.rank() == 3
                    summary['three_dimensional_rank_zero_locus'] += 1
                else:
                    assert extension_map.rank() == 6
                    summary['forced_split'] += 1
            else:
                expected_commutator_rank = 1
                if len(I) == 1:
                    distinguished = I[0]
                    p = _row_nullspace(r.T)
                else:
                    distinguished = J[0]
                    p = _row_nullspace(((a-values[distinguished]*s.eye(5))*r).T)
                blocks = [p*s.diag(*(value**exponent if exponent >= 0
                                    else s.Rational(1, value**(-exponent)) for value in values))*right_y
                          for exponent in monomials]
                extension_map = s.Matrix.hstack(*(_vec(m) for m in blocks))
                assert extension_map.rank() == 4
                others = [i for i in range(5) if i != distinguished]
                for selected in others:
                    f = s.prod((X-values[j])/(values[selected]-values[j])
                               for j in others if j != selected).expand()
                    coefficients = [f.coeff(X, exponent) if exponent >= 0 else 0
                                    for exponent in monomials]
                    point = sum((coefficient*m for coefficient, m
                                 in zip(coefficients, blocks)), s.zeros(4))
                    assert point.rank() == 1
                    left_normal = _row_nullspace(point.T)
                    right_normal = s.Matrix.hstack(*point.nullspace())
                    normal = s.Matrix.hstack(*(_vec(left_normal*m*right_normal)
                                               for m in blocks))
                    assert normal.rank() == 3
                    rankone_normal_checks += 1
                summary['four_three_dimensional_rank_one_strata'] += 1
            assert (a*b-b*a).rank() == expected_commutator_rank
            if (rmask, smask) in representative_masks:
                kn, qn = evaluate(K, net), evaluate(Q, net)
                lk = p.row_join(p*a).row_join(p*b)
                rq = (-a*right_y).col_join(right_y)
                assert lk*kn == s.zeros(lk.rows, 15)
                assert qn*rq == s.zeros(10, rq.cols)
                assert lk.rank() == 5-expected_commutator_rank
                assert rq.rank() == 4
                for c, block in zip(EXT_BASIS, blocks):
                    assert lk*evaluate(c, net)*rq == block
                direct_checks += 1
    assert schur_count == 241 and rankone_normal_checks == 80 and direct_checks == 8
    assert summary == {
        'non_schur': 720,
        'forced_split': 181,
        'three_dimensional_rank_zero_locus': 40,
        'four_three_dimensional_rank_one_strata': 20,
    }
    print('All 31x31 support pairs:', dict(summary))
    print('All 80 rank-one stratum representatives have extension normal rank 3; '
          '8 weighted representatives also match the direct K/Q block calculation.')
    print('The manuscript, not these parameter values, proves all nonzero coefficients '
          'and every simple nonzero spectrum are covered.')


def zero(value):
    return s.cancel(value) == 0


def cauchy_matrix(values, m, shifts):
    """Normalize [A,B] to 1_I 1_J^t, with I the first m indices."""
    a = s.diag(*values)
    b = s.diag(*(shifts[i] - 1/values[i] for i in range(5)))
    for i in range(m):
        for j in range(m, 5):
            b[i, j] = 1/(values[i] - values[j])
    return a, b


def extension_operator(a, b, coefficients):
    f3, f2, f1, f0, fm1, fm2 = coefficients
    return f3*a**3 + f2*a**2 + f1*a + f0*s.eye(5) - fm1*b + fm2*b**2


def check_free_algebra_identity():
    a, b = s.symbols('A B', commutative=False)
    f3, f2, f1, f0, fm1, fm2 = s.symbols('f3 f2 f1 f0 fm1 fm2')
    evaluated_c = s.Matrix([[-f2*a+f0*b, f1*a-fm1*b],
                             [-f3*a, 0], [0, fm2*b]])
    product = (s.Matrix([[1, a, b]])*evaluated_c*s.Matrix([-a, 1]))[0]
    expected = f3*a**3+f2*a**2+f1*a+f0-fm1*b+fm2*b**2
    assert s.expand(product-expected+f0*(1+b*a)) == 0
    print('Six-coefficient gluing formula: identity verified in the free algebra on A,B.')


def check_two_by_three_identity():
    a, b, c, d, e, ea, eb, x = s.symbols('a b c d e epsilon_a epsilon_b x')
    values = (a, b, c, d, e)
    am, bm = cauchy_matrix(values, 2, (ea, eb, 0, 0, 0))
    r = s.eye(5) + bm*am
    hpoly = ((x-a)*(x-b)
             + a*b*x/(a-b)*(ea*(x-b) - eb*(x-a)))
    pj = (x-c)*(x-d)*(x-e)
    f = s.Poly(s.expand(pj*hpoly), x)
    coefficients = [f.nth(j+2) for j in (3, 2, 1, 0, -1, -2)]
    op = extension_operator(am, bm, coefficients)
    t = coefficients[-1]
    assert zero(t + a*b*c*d*e)

    alpha, beta = ea-1/a, eb-1/b
    kappa = a*b*(a-b)
    za = (t*(beta-alpha) + kappa*(c+d+e-a))/(b-a)
    zb = kappa-za
    for j in range(5):
        assert zero(op[0, j]-op[1, j]-za*r[0, j]-zb*r[1, j])
    for i in range(2, 5):
        for j in range(5):
            assert zero(op[i, j])

    # The two normalized diagonal-shift directions of H are independent.
    h_ea = s.diff(hpoly, ea)
    h_eb = s.diff(hpoly, eb)
    derivative = s.Matrix([[s.expand(h_ea).coeff(x, j),
                            s.expand(h_eb).coeff(x, j)] for j in (1, 2)])
    assert not zero(derivative.det())

    # Necessity: every extension in the kernel is this one-dimensional line.
    # The three J evaluations first force F=P_J H/x^2.  Comparing the row
    # identity over the three J columns gives the following coefficient
    # identity, without dividing by either diagonal-shift parameter.
    h0, h1, h2, z0, z1 = s.symbols('h0 h1 h2 z0 z1')
    sigma1, sigma2, sigma3 = c+d+e, c*d+c*e+d*e, c*d*e
    t_general = -sigma3*h0
    h_general = sigma2*h0-sigma3*h1
    numerator = ((z0+z1)*x**3
                 + (t_general*(beta-alpha)-b*z0-a*z1)*x**2
                 + (h_general*(a-b)+t_general*(b*alpha-a*beta))*x
                 + t_general*(a-b))
    remainder = s.Poly(s.expand(numerator-(z0+z1)*pj), x)
    assert zero(remainder.nth(0)-sigma3*(z0+z1-h0*(a-b)))
    assert zero(remainder.nth(1).subs(z1, h0*(a-b)-z0)
                + sigma3*(h1*(a-b)+h0*(b*alpha-a*beta)))
    necessary_h1 = -h0*(b*alpha-a*beta)/(a-b)
    residual_h = h2*x**2 + necessary_h1*x + h0 - h0/(a*b)*hpoly
    assert zero(residual_h-x**2*(h2-h0/(a*b)*s.expand(hpoly).coeff(x, 2)))
    print('Cauchy 2/3: seven-parameter row identity, nonzero extension, and universal kernel-line constraints verified.')


def check_cauchy_minor_formula():
    """Verify the all-minors identity used in the support-rank proof."""
    x0, x1, y0, y1, y2 = s.symbols('x0 x1 y0 y1 y2')
    xs, ys = (x0, x1), (y0, y1, y2)
    matrix = s.Matrix([[y/(x-y) for y in ys] for x in xs])
    for columns in combinations(range(3), 2):
        j, k = columns
        expected = ((xs[1]-xs[0])*(ys[j]-ys[k])*ys[j]*ys[k]
                    / s.prod(x-y for x in xs for y in (ys[j], ys[k])))
        assert zero(matrix[:, columns].det()-expected)
    print('All 2x2 Cauchy minors: exact nonvanishing formula verified.')


def check_partition_rank_enumeration():
    """Enumerate zero/nonzero diagonal support using the proved formula.

    The formula rank R=min(m+t,n+s) follows by pivoting the s and t
    nonzero diagonal entries and using a Cauchy submatrix.  This function
    only checks the finite logical consequence of that formula.
    """
    expected = {
        1: {(si, 1) for si in range(2)},
        2: {(si, 0) for si in range(3)},
        3: {(0, tj) for tj in range(3)},
        4: {(1, tj) for tj in range(2)},
    }
    for m in range(1, 5):
        n = 5-m
        actual = {(si, tj) for si in range(m+1) for tj in range(n+1)
                  if min(m+tj, n+si) == 2}
        assert actual == expected[m]
    print('All diagonal-support possibilities: the four rank-two partition cases verified.')


def check_easy_partition_operators():
    """Verify the three evaluation-kernel descriptions with indeterminates."""
    values = s.symbols('a0:5')
    f = s.symbols('f3 f2 f1 f0 fm1 fm2')
    ea, eb = s.symbols('epsilon_a epsilon_b')
    evaluations = [sum(f[k]*values[i]**p
                       for k, p in enumerate((3, 2, 1, 0, -1, -2)))
                   for i in range(5)]

    # For (3,2) and (4,1), ker R is a fixed three-coordinate space.
    for m, shifts, allowed in (
        (3, (0, 0, 0, ea, eb), (0, 1, 2)),
        (4, (0, 0, 0, ea, eb), (0, 1, 2)),
    ):
        a, b = cauchy_matrix(values, m, shifts)
        op = extension_operator(a, b, f)
        for j in allowed:
            for i in range(5):
                expected = evaluations[j] if i == j else 0
                assert zero(op[i, j]-expected)

    # For (1,4), the exceptional nonzero diagonal entry is at index 1.
    # The left annihilator of im[A,B] sees only rows 1,...,4.
    a, b = cauchy_matrix(values, 1, (ea, eb, 0, 0, 0))
    op = extension_operator(a, b, f)
    for i in range(2, 5):
        for j in range(5):
            expected = evaluations[i] if i == j else 0
            assert zero(op[i, j]-expected)
    for j in (0, 2, 3, 4):
        assert zero(op[1, j])
    print('The other three partitions: all-parameter evaluation-operator identities verified.')


def main():
    check_extension_coordinates()
    check_rankone_open_examples()
    check_rankone_support_boundaries()
    check_free_algebra_identity()
    check_cauchy_minor_formula()
    check_partition_rank_enumeration()
    check_two_by_three_identity()
    check_easy_partition_operators()
    check_cauchy_example()
    print('All exact certificates passed. No universal exclusion of non-scalar quotient types is asserted.')


if __name__ == '__main__':
    main()
