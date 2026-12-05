#!/usr/bin/env python3
"""Check rigidity ranks for the split (0,3) chain forms."""
import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_linear_kernel_extensions import K, SPLIT_Q, U, V, W, split_lift
from check_paired_linear_kernels import contract


def main():
    t = s.Symbol('t')
    identity = s.eye(5)
    L = s.zeros(3)
    L[1, 0] = L[2, 0] = 1
    X = s.diag(1/t, 1/(t+1), 1/(t-1))
    X_normalized = (s.eye(3)-L)*X
    outgoing_D = s.diag(L, s.eye(2))
    outgoing_A = s.diag(X_normalized, s.zeros(2))
    outgoing_A[3:5, 1:3] = s.eye(2)

    F = s.Matrix([[0, 0], [1, 0]])
    D1 = (s.eye(2)+t*F).inv()
    incoming_D = s.diag(L, D1)
    incoming_A = s.diag(X_normalized, D1*F)
    incoming_A[:3, 4] = (X-s.eye(3)/t)*L[:, 0]

    aligned_L = s.zeros(4)
    aligned_L[2:, :2] = s.eye(2)
    aligned_D = s.diag(aligned_L, 1)
    aligned_A = s.diag(s.eye(4)/t, 0)
    aligned_A[:4, :4] = (s.eye(4)-aligned_L)/t
    aligned_A[2, 3] = 1
    aligned_A[:, 4] = s.Matrix([0, 1, 0, -1, 0])
    aligned_A[4, 3] = -1/(t**2*(1-t**2))

    top_L = s.zeros(4)
    top_L[1, 0] = top_L[2, 1] = 1
    top_S = (s.eye(4)+top_L).inv()
    root_1, root_2 = 1/(t+1), 1/(t-1)
    terminal = s.Matrix([[0, -root_1*root_2], [1, root_1+root_2]])
    top_D = s.diag(top_S*top_L, 1)
    top_A = s.diag(top_S*s.diag(1/t, 1/t, terminal), 0)
    top_A[4, 0] = 1

    short_L = s.zeros(4)
    short_L[1, 0] = 1
    short_S = s.eye(4)-short_L
    short_D = s.diag(short_L, 1)
    upper_cases = []
    for repeated in (root_1, root_2):
        upper_A = s.diag(short_S*s.diag(1/t, terminal, repeated), 0)
        upper_A[:4, 4] = s.Matrix([0, -repeated, 1, 1])
        upper_cases.append((short_D, upper_A, 18))
    a = 1/t
    cubic = s.Matrix([[0, 0, a*root_1*root_2],
                      [1, 0, -a*(root_1+root_2)-root_1*root_2],
                      [0, 1, a+root_1+root_2]])
    upper_A = s.diag(short_S*s.diag(a, cubic), 0)
    upper_A[:4, 4] = short_S[:, 0]
    upper_cases.append((short_D, upper_A, 21))

    lower_cases = []
    for alpha in (root_1, root_2):
        X = s.diag(alpha, alpha, root_1, root_2)
        X[2, 0] = X[3, 0] = 1
        lower_A = s.diag(short_S*X, 0)
        lower_A[:4, 4] = short_S[:, 0]
        lower_cases.append((short_D, lower_A, 21))

    mixed_cases = []
    for alpha in (a, root_1, root_2):
        for mu in (root_1, root_2):
            x, y = (root_1, root_2) if alpha == a else (a, alpha)
            X = s.diag(alpha, 0, mu, x+y)
            X[1, 3], X[3, 1], X[2, 0] = -x*y, 1, 1
            mixed_A = s.diag(short_S*X, 0)
            mixed_A[:4, 4] = short_S[:, 0]
            expected = 23 if alpha == a else (20 if alpha == mu else 19)
            mixed_cases.append((short_D, mixed_A, expected))

    lower_three_one = []
    for nu in (root_1, root_2):
        X = s.diag(a, a, nu, a)
        X[3, 0] = 1
        lower_A = s.diag(top_S*X, 0)
        lower_A[3, 4] = 1
        lower_A[4, 1] = nu-a
        lower_three_one.append((top_D, lower_A, 23))

    last_three_one = []
    for m in (root_1, root_2):
        X = s.diag(a, a, a, m)
        X[1, 3] = 1
        last_A = s.diag(top_S*X, 0)
        last_A[:4, 4] = top_S[:, 0]
        last_A[4, 3] = -a**2/((a-m)*(1-t**2))
        last_three_one.append((top_D, last_A, 22))

    three_two_D = s.zeros(5)
    three_two_D[1, 0] = three_two_D[2, 1] = three_two_D[4, 3] = 1
    three_two_cases = []
    for alpha, m in ((root_1, root_2), (root_2, root_1)):
        A = s.diag(alpha, alpha, alpha, a, m)
        A[1, 3] = a-alpha
        three_two_cases.append((three_two_D, A, 21))

    extreme_D = s.zeros(5)
    extreme_D[1, 0] = extreme_D[2, 1] = 1
    extreme_A = s.diag(root_1+root_2, a, 0, 0, root_1+root_2)
    extreme_A[0, 3] = extreme_A[4, 2] = 1
    extreme_A[3, 0] = extreme_A[2, 4] = -root_1*root_2

    extension = split_lift(W**2-V**2, U**2)
    first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    field = s.QQ.frac_field(t)

    def over_field(matrix):
        return DomainMatrix.from_Matrix(matrix).convert_to(field)

    variations = [
        over_field(contract(first, arrow*identity[:, i]*identity[j, :]))
        for arrow in (U, V, W) for i in range(5) for j in range(5)
    ]

    for D, A, expected in ((outgoing_D, outgoing_A, 20),
                           (incoming_D, incoming_A, 16),
                           (aligned_D, aligned_A, 21),
                           (top_D, top_A, 19), *upper_cases, *lower_cases, *mixed_cases, *lower_three_one, *last_three_one, *three_two_cases, (extreme_D, extreme_A, 23)):
        B = identity-t*A if D is three_two_D or D is extreme_D else identity-t*A-D
        incidence = over_field(contract(first, U*D + V*B + W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == expected
        print(f'Verified incidence rank 18 and second rigidity rank {expected} over QQ(t)')

    traces = []
    for terminal_value in (s.Integer(0), s.Rational(1, 4)):
        middle_A = s.diag(top_S*s.diag(s.Rational(1, 2), s.Rational(1, 2),
                                      terminal_value, s.Rational(1, 3)), 0)
        middle_A[4, 1] = 1
        middle_B = identity-top_D-2*middle_A
        incidence = contract(first, U*top_D+V*middle_B+W*middle_A)
        assert incidence.rank() == 18
        traces.append(s.trace(middle_A))
    assert traces == [s.Rational(4, 3), s.Rational(19, 12)]
    print(f'Verified incidence rank 18 at traces {traces} over QQ')

    half = s.Rational(1, 2)
    for reverse, starting_trace in ((True, s.Rational(3, 2)), (False, s.Integer(1))):
        for shift in (s.Integer(0), s.Rational(1, 4)):
            terminal_start = half if reverse else 0
            A = s.diag(top_S*s.diag(half, half, terminal_start, shift), 0)
            if reverse:
                A[4, 2] = 1
            else:
                A[2, 4] = 1
            B = identity-top_D-2*A
            assert contract(first, U*top_D+V*B+W*A).rank() == 18
            assert s.trace(A) == starting_trace+shift
    print('Verified terminal one-way deformations at two points per direction over QQ')

    first_root, second_root = s.Rational(1, 3), s.Integer(1)
    for vary_outer in (True, False):
        for shift in (s.Integer(0), s.Rational(1, 4)):
            if vary_outer:
                middle = s.Matrix([[0, -first_root*second_root], [1, first_root+second_root]])
                outer = shift
                starting_trace = s.Rational(11, 6)
            else:
                middle = s.Matrix([[0, 0], [1, shift]])
                outer = first_root
                starting_trace = s.Rational(5, 6)
            A = s.diag(short_S*s.diag(half, middle, outer), 0)
            A[:4, 4] = s.Matrix([0, -half, 1, 0])
            A[4, 3] = 1
            B = identity-short_D-2*A
            assert contract(first, U*short_D+V*B+W*A).rank() == 18
            assert s.trace(A) == starting_trace+shift
    print('Verified the two outer-weight deformations for (2,1,1) over QQ')

    for d, epsilon in ((0, 0), (1, 0), (1, 1)):
        traces = []
        for alpha in (s.Integer(0), s.Rational(1, 4)):
            middle = s.diag(alpha, half if d else second_root, first_root)
            middle[1, 0] = epsilon
            A = s.diag(short_S*s.diag(alpha, middle), 0)
            A[:4, 4] = short_S[:, 0]
            A[4, 1] = (alpha**2-(1-2*alpha)**2)/3
            B = identity-short_D-2*A
            assert contract(first, U*short_D+V*B+W*A).rank() == 18
            traces.append(s.trace(A))
        assert traces[1]-traces[0] == half
    print('Verified the three two-way deformations at weights (1,1) over QQ')

    root_block = s.Matrix([[0, -first_root*second_root], [1, first_root+second_root]])
    for reverse in (True, False):
        for shift in (s.Integer(0), s.Rational(1, 4)):
            A = s.diag(short_S*s.diag(half, root_block, shift), 0)
            if reverse:
                A[4, 3] = 1
            else:
                A[:4, 4] = s.Matrix([0, -half, 1, 1])
            B = identity-short_D-2*A
            assert contract(first, U*short_D+V*B+W*A).rank() == 18
            assert s.trace(A) == half+first_root+second_root+shift
    print('Verified the two one-way deformations at weights (1,1) over QQ')

    for alpha in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(alpha, alpha, first_root, second_root)
        X[2, 0] = X[3, 0] = 1
        A = s.diag(short_S*X, 0)
        A[:4, 4] = short_S[:, 0]
        A[4, 1] = (alpha**2-(1-2*alpha)**2)/3
        B = identity-short_D-2*A
        assert contract(first, U*short_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 2*alpha+first_root+second_root
    print('Verified the two-way deformation at weights (0,0) over QQ')

    for coupled in (True, False):
        for mu in (s.Integer(0), s.Rational(1, 4)):
            X = s.diag(half, 0, mu, 0)
            X[1, 1], X[1, 3], X[3, 1], X[3, 3] = tuple(root_block)
            A = s.diag(short_S*X, 0)
            A[2, 4] = 1
            if coupled:
                A[4, 1] = 1
            B = identity-short_D-2*A
            assert contract(first, U*short_D+V*B+W*A).rank() == 18
            assert s.trace(A) == half+first_root+second_root+mu
    print('Verified deformations with P in the short weight-zero chain over QQ')

    for d, epsilon in ((0, 0), (1, 0), (1, 1)):
        for alpha in (s.Integer(0), s.Rational(1, 4)):
            terminal_value = half if d else second_root
            X = s.diag(alpha, alpha, first_root, terminal_value)
            X[2, 0], X[3, 1] = 1, epsilon
            A = s.diag(short_S*X, 0)
            A[:4, 4] = short_S[:, 0]
            A[4, 1] = (alpha**2-(1-2*alpha)**2)/3
            B = identity-short_D-2*A
            assert contract(first, U*short_D+V*B+W*A).rank() == 18
            assert s.trace(A) == 2*alpha+first_root+terminal_value
    print('Verified the three two-way deformations at weights (0,1) over QQ')

    for nu in (s.Integer(0), s.Rational(1, 4)):
        A = s.diag(top_S*s.diag(half, half, nu, first_root), 0)
        A[4, 1] = A[4, 3] = 1
        B = identity-top_D-2*A
        assert contract(first, U*top_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 2*half+first_root+nu
    print('Verified the reverse-only deformation for (3,1) over QQ')

    for short_target, coupled, vary_terminal in (
        (True, False, False), (True, True, False),
        (False, False, True), (False, False, False),
    ):
        for shift in (s.Integer(0), s.Rational(1, 4)):
            nu = shift if vary_terminal else (0 if short_target and not coupled else half)
            mu = first_root if vary_terminal else shift
            X = s.diag(half, half, nu, mu)
            X[3, 0] = 1
            A = s.diag(top_S*X, 0)
            A[:4, 4] = top_S[:, 3 if short_target else 0]
            if coupled:
                A[4, 1] = 1
            B = identity-top_D-2*A
            assert contract(first, U*top_D+V*B+W*A).rank() == 18
            assert s.trace(A) == 1+nu+mu
    print('Verified the four deformations for (3,1) with a weight-zero short chain over QQ')

    lam = s.Symbol('lam')
    rank_one_D = s.zeros(5)
    rank_one_D[1, 0] = 1
    for shift in (s.Rational(1, 4), s.Rational(3, 4)):
        characteristic = s.Poly(lam*(lam-shift)*(lam-first_root)*(lam-second_root), lam)
        cyclic = s.zeros(4)
        for index in range(3):
            cyclic[index+1, index] = 1
        cyclic[:, 3] = s.Matrix([-characteristic.nth(index) for index in range(4)])
        A = s.diag(half, cyclic)
        B = identity-2*A
        assert contract(first, U*rank_one_D+V*B+W*A).rank() == 18
        assert s.trace(A) == half+first_root+second_root+shift
    print('Verified the multiplicity-zero rank-one deformation over QQ')

    four_chain_D = s.zeros(5)
    four_chain_D[1, 0] = four_chain_D[2, 1] = four_chain_D[3, 2] = 1
    for shift in (s.Integer(0), s.Rational(1, 4)):
        initial_A = s.diag(0, half, half, shift, first_root+second_root)
        initial_A[0, 4], initial_A[4, 0] = -first_root*second_root, 1
        B = identity-2*initial_A
        assert contract(first, U*four_chain_D+V*B+W*initial_A).rank() == 18
        assert s.trace(initial_A) == 1+first_root+second_root+shift
    print('Verified the weight-zero (4,1) deformation over QQ')

    p = s.Matrix([1, 0])
    for shift in (s.Integer(0), s.Rational(1, 4)):
        for initial_is_a in (False, True):
            M = root_block
            alpha = half if initial_is_a else shift
            h = p if initial_is_a else (M-alpha*s.eye(2))*p
            x = (M-half*s.eye(2)).inv()*h
            basis = p.row_join(x)
            if initial_is_a:
                S = M-p*s.Matrix([[shift, 1]])*basis.inv()
                expected_trace = half+2*(first_root+second_root)-shift
            else:
                S = basis*s.diag(alpha, half)*basis.inv()
                expected_trace = 2*alpha+half+first_root+second_root
            A = s.diag(alpha, 0, 0, 0, 0)
            A[1, 1], A[1, 3], A[3, 1], A[3, 3] = tuple(S)
            A[2, 2], A[2, 4], A[4, 2], A[4, 4] = tuple(M)
            B = identity-2*A
            assert contract(first, U*three_two_D+V*B+W*A).rank() == 18
            assert s.trace(A) == expected_trace
    print('Verified both terminal-aligned (3,2) deformations over QQ')

    for shift in (s.Integer(0), s.Rational(1, 4)):
        initial = s.diag(shift, half, 0, first_root, first_root+second_root)
        initial[3, 1] = initial[4, 2] = 1
        initial[2, 4] = -first_root*second_root
        terminal = s.diag(half, 0, shift, first_root+second_root, first_root)
        terminal[1, 3], terminal[3, 1] = -first_root*second_root, 1
        middle = s.diag(half, shift, half, 0, s.Rational(4, 3))
        middle[3, 1] = half-shift
        middle[4, 1] = 1
        middle[1, 3], middle[3, 3] = 1, -1
        middle[4, 3], middle[3, 4] = -s.Rational(5, 6), 1
        for A, base_trace in (
            (initial, half+2*first_root+second_root),
            (terminal, half+2*first_root+second_root),
            (middle, 2*half+s.Rational(1, 3)),
        ):
            B = identity-2*A
            assert contract(first, U*extreme_D+V*B+W*A).rank() == 18
            assert s.trace(A) == base_trace+shift
    print('Verified three mixed and middle (3,1,1) deformations over QQ')

    two_two_D = s.zeros(5)
    two_two_D[1, 0] = two_two_D[3, 2] = 1
    for shift in (s.Integer(0), s.Rational(1, 4)):
        short_at_end = s.diag(half, 0, shift, 0, 0)
        short_at_end[4, 1] = 1
        short_at_end[1, 4] = -first_root*second_root
        short_at_end[4, 4] = first_root+second_root
        short_at_start = s.diag(half, 0, first_root+second_root,
                                first_root+second_root, shift)
        short_at_start[1, 3] = short_at_start[0, 2] = -first_root*second_root
        short_at_start[3, 1] = 1
        for A, fixed_trace in (
            (short_at_end, half+first_root+second_root),
            (short_at_start, half+2*(first_root+second_root)),
        ):
            B = identity-2*A
            assert contract(first, U*two_two_D+V*B+W*A).rank() == 18
            assert s.trace(A) == fixed_trace+shift
    print('Verified both aligned (2,2,1) deformations over QQ')

    mixed_first = K.row_join(split_lift(W**2-V**2, U*W)).col_join(s.zeros(2, 3).row_join(SPLIT_Q))
    mixed_variations = [
        over_field(contract(mixed_first, arrow*identity[:, i]*identity[j, :]))
        for arrow in (U, V, W) for i in range(5) for j in range(5)
    ]
    for nu in (root_1, root_2):
        for m in (root_1, root_2):
            A = s.diag(a, nu, nu, m, m)
            A[0, 3] = 1
            B = identity-t*A
            incidence = over_field(contract(mixed_first, U*three_two_D+V*B+W*A))
            left = incidence.transpose().nullspace()
            right = incidence.nullspace().transpose()
            assert left.shape == (7, 25) and right.shape == (25, 7)
            columns = [
                over_field(s.Matrix(list((left*variation*right).to_Matrix())))
                for variation in mixed_variations
            ]
            assert DomainMatrix.hstack(*columns).rank() == 24
    print('Verified second rigidity rank 24 for the four split (1,3) forms over QQ(t)')

    four_one_cases = []
    for nu in (root_1, root_2):
        for m in (root_1, root_2):
            A = s.diag(a, a, nu, nu, m)
            A[1, 4] = 1
            four_one_cases.append((A, 23 if nu == m else 22))
    for beta, m in ((root_1, root_2), (root_2, root_1)):
        A = s.diag(a, beta, beta, a, m)
        A[2, 4] = 1
        four_one_cases.append((A, 22))
    for A, expected in four_one_cases:
        B = identity-t*A
        incidence = over_field(contract(mixed_first, U*four_chain_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in mixed_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == expected
    print('Verified the six (4,1) forms for split (1,3) over QQ(t)')

    three_one_one_start_D = extreme_D.copy()
    three_one_one_start_D[1, 3] = three_one_one_start_D[1, 4] = 1
    for g in (U*W, W**2):
        other_first = K.row_join(split_lift(W**2-V**2, g)).col_join(
            s.zeros(2, 3).row_join(SPLIT_Q)
        )
        other_variations = [
            over_field(contract(other_first, arrow*identity[:, i]*identity[j, :]))
            for arrow in (U, V, W) for i in range(5) for j in range(5)
        ]
        cases = [
            (three_one_one_start_D, s.diag(a, beta, beta, root_1, root_2), 22)
            for beta in (root_1, root_2)
        ]
        if g == W**2:
            cases.append((extreme_D, s.diag(a, a, cubic), 17))
            mixed_start_D = extreme_D.copy()
            mixed_start_D[1, 3] = 1
            for beta in (a, root_1, root_2):
                x, y = (root_1, root_2) if beta == a else (a, beta)
                for m in (root_1, root_2):
                    A = s.diag(a, beta, 0, m, x+y)
                    A[4, 2], A[2, 4] = 1, -x*y
                    rank = 23 if beta == a else (22 if beta == m else 21)
                    cases.append((mixed_start_D, A, rank))
                for m in ((a,) if beta == a else (a, root_1, root_2)):
                    A = s.diag(a, beta, 0, m, x+y)
                    A[3, 1], A[4, 2], A[2, 4] = 1, 1, -x*y
                    cases.append((extreme_D, A, 22 if beta == m and beta != a else 20))
        short_start_D = extreme_D.copy()
        short_start_D[1, 3] = 1
        for nu in (root_1, root_2):
            if g == W**2:
                for m in (root_1, root_2):
                    A = s.diag(a, nu, nu, m, a)
                    A[4, 1] = 1
                    cases.append((short_start_D, A, 22 if nu == m else 21))
            pairs = ((root_1, root_2),) if g == U*W else (
                (root_1, root_2), (a, root_1), (a, root_2)
            )
            for m, n in pairs:
                A = s.diag(a, nu, nu, m, n)
                A[3, 1] = A[4, 1] = 1
                rank = 23 if m != a else (22 if n == nu else 20)
                cases.append((extreme_D, A, rank))
        for D, A, expected in cases:
            incidence = over_field(contract(other_first, U*D+V*(identity-t*A)+W*A))
            left = incidence.transpose().nullspace()
            right = incidence.nullspace().transpose()
            assert left.shape == (7, 25) and right.shape == (25, 7)
            columns = [
                over_field(s.Matrix(list((left*variation*right).to_Matrix())))
                for variation in other_variations
            ]
            assert DomainMatrix.hstack(*columns).rank() == expected
    print('Verified the (3,1,1) forms for both split types over QQ(t)')

    initial_short_D = extreme_D.copy()
    initial_short_D[1, 3] = 1
    for mu in (s.Integer(0), s.Rational(1, 4)):
        A = s.diag(half, first_root, first_root, mu, half)
        A[4, 1] = 1
        B = identity-2*A
        assert contract(mixed_first, U*initial_short_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 2*half+2*first_root+mu
    print('Verified the last split (1,3) weight-(0,1) deformation over QQ')

    scalar_side_D = s.diag(0, 0, 0, 0, 1)
    for shift in (s.Rational(1, 4), s.Rational(3, 4)):
        characteristic = s.Poly(lam*(lam-shift)*(lam-first_root)*(lam-second_root), lam)
        cyclic = s.zeros(4)
        for index in range(3):
            cyclic[index+1, index] = 1
        cyclic[:, 3] = s.Matrix([-characteristic.nth(index) for index in range(4)])
        A = s.diag(cyclic, 0)
        A[0, 4] = 1
        B = identity-scalar_side_D-2*A
        assert contract(mixed_first, U*scalar_side_D+V*B+W*A).rank() == 18
        assert s.trace(A) == first_root+second_root+shift
    print('Verified the semisimple multiplicity-one deformation for split (1,3) over QQ')

    aligned_D = s.zeros(5)
    aligned_D[1, 0] = aligned_D[3, 2] = aligned_D[4, 4] = 1
    for shift in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(first_root+shift, first_root, second_root, second_root, 0)
        X[2, 0] = shift
        A = (s.eye(5)-aligned_D)*X
        A[1, 4] = A[3, 4] = 1
        B = identity-aligned_D-2*A
        assert contract(mixed_first, U*aligned_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 2*(first_root+second_root)+shift
    print('Verified the aligned multiplicity-one (2,2) deformation for split (1,3) over QQ')

    square_first = K.row_join(split_lift(W**2-V**2, W**2)).col_join(
        s.zeros(2, 3).row_join(SPLIT_Q)
    )
    square_variations = [
        over_field(contract(square_first, arrow*identity[:, i]*identity[j, :]))
        for arrow in (U, V, W) for i in range(5) for j in range(5)
    ]
    stagger_L = s.zeros(4)
    stagger_L[1, 0] = stagger_L[3, 2] = 1
    stagger_D = s.diag(stagger_L, 1)
    for alpha, nu in ((root_1, root_2), (root_2, root_1)):
        X = s.diag(alpha, alpha, nu, nu)
        X[1, 2] = 1
        A = s.diag((s.eye(4)-stagger_L)*X, 0)
        A[:4, 4] = (s.eye(4)-stagger_L)[:, 0]
        B = identity-stagger_D-t*A
        incidence = over_field(contract(square_first, U*stagger_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in square_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 23
    print('Verified second rigidity rank 23 for the two staggered split (2,3) forms over QQ(t)')

    top_reverse_L = s.zeros(4)
    top_reverse_L[1, 0] = top_reverse_L[2, 1] = 1
    top_reverse_J = (s.eye(4)+top_reverse_L).inv()
    top_reverse_D = s.diag(top_reverse_J*top_reverse_L, 1)
    top_reverse_terminal = s.Matrix([[0, -root_1*root_2], [1, root_1+root_2]])
    top_reverse_A = s.diag(top_reverse_J*s.diag(a, a, top_reverse_terminal), 0)
    top_reverse_A[4, 1] = 1
    top_reverse_B = identity-top_reverse_D-t*top_reverse_A
    for first_net, derivatives, expected_rank in (
        (mixed_first, mixed_variations, 21),
        (square_first, square_variations, 20),
    ):
        incidence = over_field(contract(
            first_net, U*top_reverse_D+V*top_reverse_B+W*top_reverse_A
        ))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in derivatives
        ]
        assert DomainMatrix.hstack(*columns).rank() == expected_rank
    print('Verified ranks 21 and 20 for the top reverse (3,1) forms over QQ(t)')

    for terminal_value in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(first_root, first_root, first_root, terminal_value)
        X[3, 2] = 1
        A = s.diag(top_reverse_J*X, 0)
        A[3, 4] = 1
        B = identity-top_reverse_D-2*A
        assert contract(square_first, U*top_reverse_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 3*first_root+terminal_value
    print('Verified the square top-forward (3,1) trace deformation over QQ')

    for terminal_root, other_root in ((root_1, root_2), (root_2, root_1)):
        for start_value, expected_rank in ((terminal_root, 22), (a, 23)):
            X = s.diag(start_value, terminal_root, terminal_root, other_root)
            A = s.diag(top_reverse_J*X, 0)
            A[2, 4] = A[3, 4] = 1
            B = identity-top_reverse_D-t*A
            incidence = over_field(contract(
                mixed_first, U*top_reverse_D+V*B+W*A
            ))
            left = incidence.transpose().nullspace()
            right = incidence.nullspace().transpose()
            assert left.shape == (7, 25) and right.shape == (25, 7)
            columns = [
                over_field(s.Matrix(list((left*variation*right).to_Matrix())))
                for variation in mixed_variations
            ]
            assert DomainMatrix.hstack(*columns).rank() == expected_rank
    print('Verified ranks 22 and 23 for the four mixed top-forward (3,1) forms over QQ(t)')

    for terminal_value in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(0, 0, terminal_value, first_root)
        A = s.diag(top_reverse_J*X, 0)
        A[2, 4] = 1
        B = identity-top_reverse_D-2*A
        for first_net in (mixed_first, square_first):
            assert contract(first_net, U*top_reverse_D+V*B+W*A).rank() == 18
        assert s.trace(A) == terminal_value+first_root
    print('Verified the low-weight terminal forward (3,1) deformation over QQ')

    lower_middle_L = top_reverse_L.copy()
    lower_middle_L[1, 3] = 1
    lower_middle_J = (s.eye(4)+lower_middle_L).inv()
    lower_middle_D = s.diag(lower_middle_J*lower_middle_L, 1)
    for terminal_root in (root_1, root_2):
        for first_value, short_value, expected_rank in (
            (root_1, root_2, 24),
            (a, root_1, 22 if terminal_root == root_1 else 21),
            (a, root_2, 22 if terminal_root == root_2 else 21),
        ):
            X = s.diag(first_value, terminal_root, terminal_root, short_value)
            A = s.diag(lower_middle_J*X, 0)
            A[:4, 4] = lower_middle_J[:, 1]
            B = identity-lower_middle_D-t*A
            incidence = over_field(contract(
                square_first, U*lower_middle_D+V*B+W*A
            ))
            left = incidence.transpose().nullspace()
            right = incidence.nullspace().transpose()
            assert left.shape == (7, 25) and right.shape == (25, 7)
            columns = [
                over_field(s.Matrix(list((left*variation*right).to_Matrix())))
                for variation in square_variations
            ]
            assert DomainMatrix.hstack(*columns).rank() == expected_rank
            if expected_rank == 24:
                second = U*lower_middle_D+V*B+W*A
                extension_columns = []
                for f, g in ((V**2, 0), (V*W, 0), (0, U**2), (0, U*W)):
                    derivative = s.zeros(3, 3).row_join(split_lift(f, g)).col_join(s.zeros(2, 5))
                    projected = left*over_field(contract(derivative, second))*right
                    extension_columns.append(over_field(s.Matrix(list(projected.to_Matrix()))))
                assert DomainMatrix.hstack(*extension_columns).rank() == 4
                first_columns = []
                for arrow in (U, V, W):
                    for row in range(5):
                        for column in range(5):
                            derivative = arrow*identity[:, row]*identity[column, :]
                            projected = left*over_field(contract(derivative, second))*right
                            first_columns.append(over_field(s.Matrix(list(projected.to_Matrix()))))
                assert DomainMatrix.hstack(*first_columns).rank() == 16
    print('Verified rigidity ranks for the six lower-middle square (3,1) forms over QQ(t)')

    for short_value in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(0, half, half, short_value)
        A = s.diag(top_reverse_J*X, 0)
        A[4, 0] = 1
        B = identity-top_reverse_D-2*A
        assert contract(mixed_first, U*top_reverse_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 2*half+short_value
    print('Verified the bottom-weight reverse (3,1) deformation over QQ')

    for common_root in (root_1, root_2):
        X = s.diag(a, common_root, common_root, a)
        X[3, 0] = 1
        A = s.diag(top_reverse_J*X, 0)
        A[3, 4] = 1
        B = identity-top_reverse_D-t*A
        incidence = over_field(contract(mixed_first, U*top_reverse_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in mixed_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 21
    print('Verified rigidity rank 21 for both bottom-weight common-root (3,1) forms')

    def quadratic(value):
        return value**2-(1-2*value)**2

    for shift in (s.Integer(0), s.Rational(1, 8)):
        first_value = first_root+shift
        short_value = second_root-shift+shift**2
        X = s.diag(first_value, half, half, short_value)
        A = s.diag(lower_middle_J*X, 0)
        if shift == 0:
            P = s.Matrix([2, 0, 0, -2])
        else:
            P = s.Matrix([quadratic(first_value), 0, 0, -quadratic(short_value)])/shift
        A[:4, 4] = lower_middle_J*P
        B = identity-lower_middle_D-2*A
        assert contract(mixed_first, U*lower_middle_D+V*B+W*A).rank() == 18
        assert s.trace(A) == first_root+second_root+2*half+shift**2
    print('Verified the second-order trace deformation for the bottom weight (3,1) over QQ')

    for terminal_root in (root_1, root_2):
        X = s.diag(a, a, terminal_root, a)
        X[3, 1] = 1
        A = s.diag(top_reverse_J*X, 0)
        A[4, 1] = 1
        B = identity-top_reverse_D-t*A
        incidence = over_field(contract(square_first, U*top_reverse_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in square_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 19
    print('Verified rigidity rank 19 for both middle-weight square reverse (3,1) forms')

    for middle_value in (s.Integer(0), s.Rational(1, 4)):
        for short_value, target, source in ((half, 3, 1), (second_root, 1, 3)):
            X = s.diag(half, middle_value, first_root, short_value)
            X[target, source] = 1
            A = s.diag(top_reverse_J*X, 0)
            A[4, 1] = first_root-middle_value
            A[4, 3] = -X[1, 3]
            B = identity-top_reverse_D-2*A
            assert contract(mixed_first, U*top_reverse_D+V*B+W*A).rank() == 18
            assert s.trace(A) == half+first_root+short_value+middle_value
    print('Verified both middle-weight mixed reverse (3,1) deformations over QQ')

    for start_value in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(start_value, half, half, 0)
        A = s.diag(top_reverse_J*X, 0)
        A[4, 0] = 1
        B = identity-top_reverse_D-2*A
        assert contract(mixed_first, U*top_reverse_D+V*B+W*A).rank() == 18
        assert s.trace(A) == 2*half+start_value
    print('Verified the middle short-chain start-supported reverse deformation over QQ')

    for terminal_root in (root_1, root_2):
        X = s.diag(terminal_root, terminal_root, terminal_root, a)
        X[3, 1] = 1
        A = s.diag(top_reverse_J*X, 0)
        A[:4, 4] = top_reverse_J[:, 0]
        B = identity-top_reverse_D-t*A
        incidence = over_field(contract(square_first, U*top_reverse_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in square_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 22
    print('Verified rigidity rank 22 for both middle short-chain start-forward forms')

    for start_root, short_root in ((root_1, root_2), (root_2, root_1)):
        X = s.diag(start_root, start_root, a, short_root)
        X[1, 3] = 1
        A = s.diag(top_reverse_J*X, 0)
        A[:4, 4] = top_reverse_J[:, 0]
        B = identity-top_reverse_D-t*A
        incidence = over_field(contract(square_first, U*top_reverse_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in square_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 21
    print('Verified rigidity rank 21 for both final start-forward (3,1) forms')

    for off_diagonal in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(first_root, first_root, half, second_root)
        X[1, 3] = 1
        X[3, 1] = off_diagonal
        A = s.diag(top_reverse_J*X, 0)
        A[3, 4] = 1
        B = identity-top_reverse_D-2*A
        assert contract(mixed_first, U*top_reverse_D+V*B+W*A).rank() == 18
        assert s.trace(A**2) == 2*first_root**2+half**2+second_root**2+2*off_diagonal
    print('Verified the squared-trace deformation for the short-chain target over QQ')

    for terminal_root in (root_1, root_2):
        for short_value, expected_rank in ((root_1, 23), (root_2, 23), (a, 19)):
            X = s.diag(short_value, terminal_root, terminal_root, short_value)
            X[3, 1] = terminal_root-short_value
            A = s.diag(top_reverse_J*X, 0)
            A[:4, 4] = top_reverse_J[:, 1]+top_reverse_J[:, 3]
            B = identity-top_reverse_D-t*A
            incidence = over_field(contract(square_first, U*top_reverse_D+V*B+W*A))
            left = incidence.transpose().nullspace()
            right = incidence.nullspace().transpose()
            assert left.shape == (7, 25) and right.shape == (25, 7)
            columns = [
                over_field(s.Matrix(list((left*variation*right).to_Matrix())))
                for variation in square_variations
            ]
            assert DomainMatrix.hstack(*columns).rank() == expected_rank
    print('Verified ranks 19 and 23 for the six middle-forward terminal-root forms')

    target_basis = s.Matrix([[1, 1], [0, 1]])
    for middle_value in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(0, 0, half, 0)
        M = s.Matrix([[0, 1], [middle_value-s.Rational(5, 3), middle_value]])
        M = target_basis*M*target_basis.inv()
        for row in range(2):
            for column in range(2):
                X[(1, 3)[row], (1, 3)[column]] = M[row, column]
        A = s.diag(top_reverse_J*X, 0)
        A[:4, 4] = top_reverse_J[:, 1]+top_reverse_J[:, 3]
        B = identity-top_reverse_D-2*A
        assert contract(mixed_first, U*top_reverse_D+V*B+W*A).rank() == 18
        assert s.trace(A) == half+middle_value
    print('Verified the final multiplicity-one forward deformation over QQ')

    reverse_L = s.zeros(4)
    reverse_L[2, 0] = reverse_L[3, 0] = 1
    reverse_D = s.diag(reverse_L, 1)
    for short_root in (root_1, root_2):
        X = s.diag(a, short_root, root_1, root_2)
        X[0, 1] = 1
        A = s.diag((s.eye(4)-reverse_L)*X, 0)
        A[4, 1] = 1
        B = identity-reverse_D-t*A
        incidence = over_field(contract(square_first, U*reverse_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in square_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 23
    print('Verified second rigidity rank 23 for both reverse (2,1,1) forms over QQ(t)')

    lowest_L = s.zeros(4)
    lowest_L[1, 0] = 1
    lowest_D = s.diag(lowest_L, 1)
    for alpha in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(alpha, first_root, root_block)
        A = s.diag((s.eye(4)-lowest_L)*X, 0)
        A[2, 4] = A[4, 0] = 1
        B = identity-lowest_D-2*A
        assert contract(mixed_first, U*lowest_D+V*B+W*A).rank() == 18
        assert s.trace(A) == alpha+2*first_root+second_root
    print('Verified the negative-weight multiplicity-one (2,1,1) deformation over QQ')

    for shift in (s.Integer(0), s.Rational(1, 4)):
        start_X = s.diag(shift, 0, first_root, second_root)
        start_A = s.diag((s.eye(4)-lowest_L)*start_X, 0)
        start_A[:4, 4] = (s.eye(4)-lowest_L)[:, 0]
        terminal_X = s.diag(half, root_block, shift)
        terminal_A = s.diag((s.eye(4)-lowest_L)*terminal_X, 0)
        terminal_A[3, 4] = shift-half
        for K_split, A, trace_offset in (
            (mixed_first, start_A, first_root+second_root),
            (square_first, terminal_A, half+first_root+second_root),
        ):
            B = identity-lowest_D-2*A
            assert contract(K_split, U*lowest_D+V*B+W*A).rank() == 18
            assert s.trace(A) == trace_offset+shift
    print('Verified start and terminal deformations for the upper (2,1,1) weights over QQ')

    for terminal_root in (root_1, root_2):
        X = s.diag(terminal_root, terminal_root, root_1, root_2)
        X[2, 0] = X[3, 0] = 1
        A = s.diag((s.eye(4)-lowest_L)*X, 0)
        A[:4, 4] = (s.eye(4)-lowest_L)[:, 0]
        B = identity-lowest_D-t*A
        incidence = over_field(contract(square_first, U*lowest_D+V*B+W*A))
        left = incidence.transpose().nullspace()
        right = incidence.nullspace().transpose()
        assert left.shape == (7, 25) and right.shape == (25, 7)
        columns = [
            over_field(s.Matrix(list((left*variation*right).to_Matrix())))
            for variation in square_variations
        ]
        assert DomainMatrix.hstack(*columns).rank() == 23
    print('Verified second rigidity rank 23 for both lower square (2,1,1) forms over QQ(t)')

    for short_value in (s.Integer(0), s.Rational(1, 4)):
        short_target_X = s.diag(half, 0, short_value, first_root+second_root)
        short_target_X[3, 1] = 1
        short_target_X[1, 3] = -first_root*second_root
        start_target_X = s.diag(first_root, first_root, short_value, half)
        start_target_X[2, 0] = start_target_X[3, 1] = 1
        for X, target, trace_offset in (
            (short_target_X, 2, half+first_root+second_root),
            (start_target_X, 0, half+2*first_root),
        ):
            A = s.diag((s.eye(4)-lowest_L)*X, 0)
            A[:4, 4] = (s.eye(4)-lowest_L)[:, target]
            B = identity-lowest_D-2*A
            assert contract(square_first, U*lowest_D+V*B+W*A).rank() == 18
            assert s.trace(A) == trace_offset+short_value
    print('Verified both forward deformations for mixed square (2,1,1) forms over QQ')

    for shift in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(half, first_root, shift, shift)
        A = s.diag((s.eye(4)-lowest_L)*X, 0)
        A[1, 4] = 1
        B = identity-lowest_D-2*A
        assert contract(mixed_first, U*lowest_D+V*B+W*A).rank() == 18
        assert s.trace(A) == half+first_root+2*shift
    print('Verified the lower mixed (2,1,1) terminal deformation over QQ')

    for shift in (s.Integer(0), s.Rational(1, 4)):
        for X, target, expected_trace in (
            (s.diag(first_root, shift, second_root, shift), 3,
             first_root+second_root+2*shift),
            (s.diag(half, 0, shift, 0), 3, half+shift),
            (s.diag(first_root, 0, shift, second_root), 1,
             first_root+second_root+shift),
        ):
            A = s.diag((s.eye(4)-lowest_L)*X, 0)
            A[target, 4] = 1
            B = identity-lowest_D-2*A
            assert contract(mixed_first, U*lowest_D+V*B+W*A).rank() == 18
            assert s.trace(A) == expected_trace
    print('Verified the three upper-forward mixed-weight (2,1,1) deformations over QQ')

    for shift in (s.Integer(0), s.Rational(1, 4)):
        X = s.diag(half, shift, first_root, shift)
        X[3, 1] = 1
        A = s.diag((s.eye(4)-lowest_L)*X, 0)
        A[2, 4] = 1
        B = identity-lowest_D-2*A
        assert contract(mixed_first, U*lowest_D+V*B+W*A).rank() == 18
        assert s.trace(A) == half+first_root+2*shift
    print('Verified the mixed-weight (2,1,1) terminal trace deformation over QQ')

    for shift in (s.Integer(0), s.Rational(1, 4)):
        for X, target, expected_trace in (
            (s.diag(first_root, first_root, shift, shift), 2, 2*first_root+2*shift),
            (s.diag(0, shift, first_root, second_root), 0,
             first_root+second_root+shift),
            (s.diag(shift, half, half, 0), 0, 2*half+shift),
            (s.diag(shift, half, first_root, 0), 0, half+first_root+shift),
        ):
            A = s.diag((s.eye(4)-lowest_L)*X, 0)
            A[:4, 4] = (s.eye(4)-lowest_L)[:, target]
            B = identity-lowest_D-2*A
            assert contract(mixed_first, U*lowest_D+V*B+W*A).rank() == 18
            assert s.trace(A) == expected_trace
    print('Verified the four lower-forward mixed (2,1,1) deformations over QQ')

    mixed_start_D = extreme_D.copy()
    mixed_start_D[1, 3] = 1
    for shift in (s.Integer(0), s.Rational(1, 4)):
        start_A = s.diag(half, first_root, 0, shift, half+first_root)
        start_A[4, 2], start_A[2, 4] = 1, -half*first_root
        end_A = s.diag(half, shift, 0, half, first_root+second_root)
        end_A[3, 1], end_A[4, 2], end_A[2, 4] = 1, 1, -first_root*second_root
        for D, A, base_trace in (
            (mixed_start_D, start_A, 2*half+2*first_root),
            (extreme_D, end_A, 2*half+first_root+second_root),
        ):
            B = identity-2*A
            assert contract(mixed_first, U*D+V*B+W*A).rank() == 18
            assert s.trace(A) == base_trace+shift
    print('Verified both split (1,3) mixed-weight (3,1,1) deformations over QQ')


if __name__ == '__main__':
    main()
