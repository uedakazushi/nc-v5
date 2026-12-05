#!/usr/bin/env python3
"""Check the compressed incidence and first rigidity for coupled cross types."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations

import sympy as s

from check_coupled_cross_weight_supports import groebner, layouts
from rank_drop_models import centralizer_basis, common_end_dimension, generic_rank


def four_minors(matrix):
    """Generate the nonzero fourth minors from their sparse row supports."""
    rows = [i for i in range(matrix.rows) if any(matrix.row(i))]
    cols = [j for j in range(matrix.cols) if any(matrix.col(j))]
    supports = {i: {j for j in cols if matrix[i, j]} for i in rows}

    @lru_cache(None)
    def determinant(rs, cs):
        if len(rs) == 1:
            return matrix[rs[0], cs[0]]
        if any(not supports[row].intersection(cs) for row in rs):
            return s.S.Zero
        return s.expand(sum(
            (-1)**index * matrix[rs[0], col] * determinant(rs[1:], cs[:index] + cs[index + 1:])
            for index, col in enumerate(cs) if matrix[rs[0], col]
        ))

    for rs in combinations(rows, 4):
        candidate_cols = sorted(set().union(*(supports[row] for row in rs)))
        for cs in combinations(candidate_cols, 4):
            value = determinant(rs, cs)
            if value:
                yield value


def first_tangent_bound(matrix, directions, ideal):
    """Rank of differentiated fourth minors, capped at the required rank five."""
    @lru_cache(None)
    def determinant(rs, cs):
        if len(rs) == 1:
            return matrix[rs[0], cs[0]]
        value = sum(
            (-1)**index * matrix[rs[0], col] * determinant(rs[1:], cs[:index] + cs[index + 1:])
            for index, col in enumerate(cs) if matrix[rs[0], col]
        )
        return ideal.reduce(s.expand(value))[1]

    slots = {
        (i, j + 5): tuple(direction[i, j] for direction in directions)
        for i in range(5) for j in range(5)
    }
    slots = {position: values for position, values in slots.items() if any(values)}
    active_rows = {row for row, _ in slots}
    active_cols = {col for _, col in slots}
    rows = [i for i in range(10) if i in active_rows or any(matrix.row(i))]
    cols = [j for j in range(10) if j in active_cols or any(matrix.col(j))]
    basis = []
    seen = set()
    for rs in combinations(rows, 4):
        if rs[0] >= 5:
            continue
        for cs in combinations(cols, 4):
            if cs[-1] < 5:
                continue
            coefficients = [s.S.Zero] * 6
            for i, row in enumerate(rs):
                for j, col in enumerate(cs):
                    values = slots.get((row, col))
                    if values is None:
                        continue
                    cofactor = (-1)**(i+j)*determinant(rs[:i] + rs[i+1:], cs[:j] + cs[j+1:])
                    if cofactor:
                        coefficients = [x+cofactor*y for x,y in zip(coefficients, values)]
            normal = tuple(ideal.reduce(s.expand(x))[1] for x in coefficients)
            if not any(normal) or normal in seen:
                continue
            seen.add(normal)
            if generic_rank(s.Matrix(basis + [normal])) > len(basis):
                basis.append(normal)
                if len(basis) == 5:
                    return 5
    return len(basis)


def census(alpha, extreme=False):
    counts = Counter()
    for layout, P, B, S in layouts(alpha):
        if extreme and set(layout[:2]) != {1, 4}:
            continue
        counts["layouts"] += 1
        if B == s.zeros(5):
            continue
        centralizer = centralizer_basis(P)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["linear Schur remaining"] += 1
        variables = sorted(B.free_symbols | S.free_symbols, key=str)
        lift_equations = list(S*B-B*S-B**2)
        lift_equations.extend(s.trace(B**power) for power in range(1, 6))
        ideal = groebner(lift_equations, variables)

        def normal(matrix):
            return matrix.applyfunc(lambda x: ideal.reduce(x)[1])

        B = normal(B)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        Q = s.eye(5) - P
        G = P**2 * Q if alpha == 1 else P * Q**2
        small = normal((P*B-B*P).row_join(G-B**2*Q).col_join(s.zeros(5).row_join(B*P)))
        incidence_equations = {ideal.reduce(f)[1] for f in four_minors(small)}
        ideal = groebner(list(ideal) + list(incidence_equations), variables)
        B = normal(B)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["full incidence remaining"] += 1
        directions = [-B**2*Q, -B*Q**2, -Q**3, P**3, P**2*Q, P*Q**2]
        if first_tangent_bound(normal(small), [normal(E) for E in directions], ideal) == 5:
            counts["first rigidity remaining"] += 1
    return counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alpha", nargs="?", type=int, choices=(1, 2))
    parser.add_argument("--extreme", action="store_true", help="only chain lengths 1 and 4")
    args = parser.parse_args()
    for value in ((args.alpha,) if args.alpha else (2, 1)):
        counts = census(value, args.extreme)
        if args.extreme and value == 2:
            assert counts == {
                "layouts": 22, "linear Schur remaining": 4,
                "full incidence remaining": 2,
            }
        counts.setdefault("first rigidity remaining", 0)
        print(value, dict(counts), flush=True)


if __name__ == "__main__":
    main()
