#!/usr/bin/env python3
"""Exact block-incidence certificates; no universal linear-kernel exclusion.

The general rank and tangent statements, and the all-parameter rank-one
open-branch exclusion, are proved in the manuscript. This entry checks the
Laurent extension coordinates identically and verifies exact rational
examples, including a full-incidence, nonquadratic Cauchy example.
"""
from pathlib import Path
import sys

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


def main():
    check_extension_coordinates()
    check_rankone_open_examples()
    check_cauchy_example()
    print('All exact certificates passed. No universal exclusion of non-scalar quotient types is asserted.')


if __name__ == '__main__':
    main()
