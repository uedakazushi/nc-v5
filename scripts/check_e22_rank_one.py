"""Exact support check for the last rank-one lower-block E22 stratum."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix


def check_multiplicity(multiplicity):
    p = s.diag(*([0] * (5 - multiplicity) + [s.Rational(1, 2)] * multiplicity))
    p[0, 1] = 1
    identity = s.eye(5)
    a, linear = identity - 2*p, 3*identity - 4*p
    assert p*a == s.eye(5)[:, 0]*s.eye(5)[1, :]
    endomorphism = s.Matrix(5, 5, s.symbols("t:25"))
    counts = Counter()
    cut = 4 - multiplicity

    for weights in product(range(4), repeat=4):
        if max(weights) == 0 or set(weights) != set(range(max(weights) + 1)):
            continue
        if list(weights[1:cut]) != sorted(weights[1:cut]):
            continue
        if list(weights[cut:]) != sorted(weights[cut:]):
            continue
        vertex_weights = (weights[0],) + weights
        positions = [
            (i, j) for i in range(5) for j in range(5)
            if vertex_weights[i] == vertex_weights[j] + 1
            and (p[i, i] != p[j, j] or (i == 0 and j >= 2) or (j == 1 and i >= 2))
        ]
        for flags in product((0, 1), repeat=len(positions)):
            b = s.zeros(5)
            variables = []
            for index, ((i, j), active) in enumerate(zip(positions, flags)):
                if active:
                    b[i, j] = s.Symbol(f"b{index}")
                    variables.append(b[i, j])
            equations = list(endomorphism*p - p*endomorphism)
            equations += list(endomorphism*b - b*endomorphism)
            system, _ = s.linear_eq_to_matrix(equations, list(endomorphism))
            if DomainMatrix.from_Matrix(system).rank() < 24:
                counts["Schur"] += 1
                continue

            upper = p*b + 2*a*b*p
            lower = p*b*linear - b*(a+p)
            corner = -a*b**2*linear - upper[:, 1:2]*lower[:1, :]
            residual = corner.row_join(upper[:, [0, 2, 3, 4]])
            residual = residual.col_join(lower[1:, :].row_join(s.zeros(4)))
            rows = [i for i in range(9) if any(residual.row(i))]
            cols = [i for i in range(9) if any(residual.col(i))]
            for r, c in product(combinations(rows, 3), combinations(cols, 3)):
                minor = s.Poly(residual.extract(r, c).det(), *variables)
                if not minor.is_zero and len(minor.terms()) == 1:
                    counts["rank"] += 1
                    break
            else:
                raise AssertionError((multiplicity, weights, tuple(positions), flags))

    return counts


if __name__ == "__main__":
    expected = [(504, 0), (880, 8), (400, 0)]
    for multiplicity, pair in enumerate(expected, start=1):
        counts = check_multiplicity(multiplicity)
        actual = counts["Schur"], counts["rank"]
        assert actual == pair
        print(f"Multiplicity {multiplicity}: Schur excludes {actual[0]}, rank excludes {actual[1]}.")
