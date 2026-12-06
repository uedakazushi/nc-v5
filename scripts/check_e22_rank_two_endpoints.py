"""Exact support check at lower-block rank two with endpoint eigenvalues only."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix


def check_profile(profile):
    p = s.diag(*(s.Matrix(size, size, lambda i, j: value if i == j else int(j == i + 1))
                 for size, value in profile))
    identity = s.eye(5)
    a, linear = identity - 2*p, 3*identity - 4*p
    pivot_block = p*a
    rows, cols = pivot_block.T.rref()[1], pivot_block.rref()[1]
    assert len(rows) == len(cols) == 2
    inverse = pivot_block[rows, cols].inv()
    other_rows = [i for i in range(5) if i not in rows]
    other_cols = [i for i in range(5) if i not in cols]

    endomorphism = s.Matrix(5, 5, s.symbols("t:25"))
    multiplier = (identity - 3*p).inv()
    counts = Counter()
    for weights in product(range(3), repeat=3):
        if max(weights) == 0 or set(weights) != set(range(max(weights) + 1)):
            continue
        if any(profile[i] == profile[i+1] and weights[i] > weights[i+1] for i in range(2)):
            continue
        vertex_weights = [weight for (size, _), weight in zip(profile, weights)
                          for _ in range(size)]
        generators = []
        for i, j in product(range(5), repeat=2):
            if vertex_weights[i] == vertex_weights[j] + 1:
                lift = s.zeros(5)
                lift[i, j] = 1
                generators.append(s.Matrix(list(multiplier*(lift*p-p*lift))))
        basis = [s.Matrix(5, 5, list(column))
                 for column in s.Matrix.hstack(*generators).columnspace()]
        for flags in product((0, 1), repeat=len(basis)):
            active = [i for i, flag in enumerate(flags) if flag]
            variables = [s.Symbol(f"b{i}") for i in active]
            b = sum((var*basis[i] for i, var in zip(active, variables)), s.zeros(5))
            equations = list(endomorphism*p-p*endomorphism) + list(endomorphism*b-b*endomorphism)
            system, _ = s.linear_eq_to_matrix(equations, list(endomorphism))
            if DomainMatrix.from_Matrix(system).rank() < 24:
                counts["Schur"] += 1
                continue

            upper = p*b + 2*a*b*p
            lower = p*b*linear - b*(a+p)
            left = upper[:, cols]*inverse
            bottom = pivot_block[other_rows, cols]*inverse
            corner = -a*b**2*linear - left*lower[rows, :]
            right = upper[:, other_cols] - left*pivot_block[rows, other_cols]
            bottom_left = lower[other_rows, :] - bottom*lower[rows, :]
            residual = corner.row_join(right).col_join(bottom_left.row_join(s.zeros(3)))
            nonzero_rows = [i for i in range(8) if any(residual.row(i))]
            nonzero_cols = [i for i in range(8) if any(residual.col(i))]
            for r, c in product(combinations(nonzero_rows, 2), combinations(nonzero_cols, 2)):
                minor = s.Poly(residual.extract(r, c).det(), *variables)
                if not minor.is_zero and len(minor.terms()) == 1:
                    counts["rank"] += 1
                    break
            else:
                raise AssertionError((profile, weights, flags))
    return counts["Schur"], counts["rank"]


if __name__ == "__main__":
    half = s.Rational(1, 2)
    profiles = (
        ((3, 0), (1, 0), (1, half)),
        ((3, 0), (1, half), (1, half)),
        ((2, 0), (2, 0), (1, half)),
        ((2, 0), (2, half), (1, 0)),
    )
    for profile, expected in zip(profiles, ((200, 24), (168, 56), (104, 8), (360, 56))):
        actual = check_profile(profile)
        assert actual == expected
        print(f"{profile}: Schur excludes {actual[0]}, rank excludes {actual[1]}.")
