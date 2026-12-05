#!/usr/bin/env python3
"""Finite graded cover for the crossing extension (vw, uw^2)."""

from collections import Counter
from itertools import product

import sympy as s

from check_cross_vw_u_square_w import (
    generic_decomposition, reflection_excludes_schur, support_pairs,
)
from check_cross_vw_u_square_w_graded import graded_rank_cases
from check_diagonal_large_weights import compositions, supports_matching
from check_linear_kernel_incidence import K, U, V, W


def first_coefficients():
    extension = s.Matrix([[0, 0], [W, 0], [0, W]])
    quotient = s.Matrix([[U, W], [0, V]])
    matrix = K.row_join(extension).col_join(s.zeros(2, 3).row_join(quotient))
    return [[(i, j, int(value)) for (i, j), value in s.SparseMatrix(matrix.diff(z)).todok().items()]
            for z in (U, V, W)]


def candidates():
    for source, target in support_pairs((0, 1)):
        if not target:
            continue
        edges = tuple(
            (i, len(source) + j)
            for i, a in enumerate(source)
            for j, b in enumerate(target)
            for _ in range({0: 1, 1: 2}.get(b - a, 0))
        )
        for dx, dy in product(compositions(5, len(source)), compositions(5, len(target))):
            dims = dx + dy
            euler = sum(d*d for d in dims) - sum(dims[i]*dims[j] for i, j in edges)
            degree = sum(b*d for b, d in zip(target, dy)) - sum(
                a*d for a, d in zip(source, dx)
            )
            if euler <= 1 and 1 <= degree <= 5 and supports_matching(edges, dims, len(source)):
                yield source, target, dims, edges, degree, euler


def main():
    matching = Counter()
    remaining = Counter()
    statuses = Counter()
    ranks = Counter()
    euler_one = 0
    first = first_coefficients()
    for source, target, dims, edges, degree, euler in candidates():
        euler_one += euler == 1
        matching[degree] += 1
        if reflection_excludes_schur(dims, edges):
            statuses["reflection"] += 1
        elif generic_decomposition(dims, edges):
            statuses["decomposition"] += 1
        else:
            assert euler != 1, (source, target, dims)
            split = len(source)
            x = tuple(a for a, n in zip(source, dims[:split]) for _ in range(n))
            y = tuple(b for b, n in zip(target, dims[split:]) for _ in range(n))
            status, _, distributions = graded_rank_cases(
                x, y, first, first_source=(1, 1, 0, 1, 2),
                first_target=(1, 1, 2, 2, 3), arrow_weights=(1, 1, 0),
                symbolic_bounds=False,
            )
            statuses[status] += 1
            if distributions:
                remaining[degree] += 1
                ranks[degree] += len(distributions)
    assert euler_one == 4, euler_one
    assert matching == {1: 24, 2: 32, 3: 37, 4: 28, 5: 16}, matching
    assert statuses == {
        "reflection": 3, "decomposition": 8, "graded Schur exclusion": 20,
        "graded rigidity exclusion": 41, "remaining": 65,
    }, statuses
    assert remaining == {2: 4, 3: 27, 4: 26, 5: 8}, remaining
    assert ranks == {2: 4, 3: 121, 4: 333, 5: 47}, ranks
    print("Matching:", sorted(matching.items()))
    print("Status:", dict(statuses))
    print("Remaining:", sorted(remaining.items()))
    print("Rank strata:", sorted(ranks.items()))


if __name__ == "__main__":
    main()
