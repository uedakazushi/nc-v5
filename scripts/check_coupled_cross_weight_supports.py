#!/usr/bin/env python3
"""Exact necessary-condition census for the two coupled cross types."""

from collections import Counter
from itertools import combinations, product

import sympy as s

from rank_drop_models import centralizer_basis, common_end_dimension


def weighted_matrix(weights, shifts, prefix):
    slots = [
        (row, col)
        for row in range(5)
        for col in range(5)
        if weights[row] - weights[col] == shifts[row]
    ]
    matrix = s.zeros(5)
    variables = s.symbols(f"{prefix}:{len(slots)}")
    for slot, variable in zip(slots, variables):
        matrix[slot] = variable
    return matrix, variables


def layouts(alpha):
    """Yield all normalized homogeneous Jordan bases, with repetitions allowed."""
    identity = s.eye(5)
    for length_zero, length_one in product(range(1, 5), repeat=2):
        extra = 5 - length_zero - length_one
        if extra not in (0, 1):
            continue
        for extra_primary in (range(2) if extra else (None,)):
            primary = (0,) * length_zero + (1,) * length_one
            if extra:
                primary += (extra_primary,)
            projection = s.diag(*primary)
            jordan = s.zeros(5)
            for index in range(length_zero - 1):
                jordan[index + 1, index] = 1
            for index in range(length_zero, length_zero + length_one - 1):
                jordan[index + 1, index] = 1
            conversion = (identity + jordan).inv()
            P = ((identity - projection) * jordan + projection) * conversion
            zero_weights = tuple(-alpha * index for index in range(length_zero))
            for offsets in product(range(-4 * alpha, 4 * alpha + 1), repeat=1 + extra):
                one_weights = tuple(
                    offsets[0] + alpha * index for index in range(length_one)
                )
                weights = zero_weights + one_weights + offsets[1:]
                occupied = sorted(set(weights))
                if occupied[-1] - occupied[0] > 4 * alpha:
                    continue
                if any(high - low > alpha for low, high in zip(occupied, occupied[1:])):
                    continue
                D, b_variables = weighted_matrix(
                    weights, tuple(alpha * value - 1 for value in primary), "b"
                )
                S, s_variables = weighted_matrix(weights, (-1,) * 5, "s")
                B = conversion * D
                variables = s_variables + b_variables
                if variables:
                    solution, = s.linsolve(list(S * P - P * S - B * P), variables)
                    substitution = dict(zip(variables, solution))
                    B = B.subs(substitution, simultaneous=True)
                    S = S.subs(substitution, simultaneous=True)
                yield (length_zero, length_one, extra_primary, weights), P, B, S


def nonzero_minors(matrix, order):
    if order == 0:
        return {s.S.One}
    minors = set()
    indices = list(combinations(range(5), order))
    for rows in indices:
        for cols in indices:
            block = matrix.extract(rows, cols)
            if any(not any(block.row(i)) or not any(block.col(i)) for i in range(order)):
                continue
            determinant = s.expand(block.det(method="domain-ge"))
            if determinant:
                minors.add(determinant)
    return minors


def groebner(equations, variables):
    return s.groebner(sorted(set(equations), key=str), *variables, order="grevlex", domain=s.QQ)


def census(alpha):
    counts = Counter()
    for _layout, P, B, S in layouts(alpha):
        counts["layouts"] += 1
        if B == s.zeros(5):
            continue
        centralizer = centralizer_basis(P)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["linear Schur remaining"] += 1

        variables = sorted(B.free_symbols | S.free_symbols, key=str)
        equations = list(S * B - B * S - B**2)
        equations.extend(s.trace(B**power) for power in range(1, 6))
        lift_ideal = groebner(equations, variables)
        B = B.applyfunc(lambda x: lift_ideal.reduce(x)[1])
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["quadratic remaining"] += 1

        commutator = (P * B - B * P).applyfunc(lambda x: lift_ideal.reduce(x)[1])
        product_matrix = (B * P).applyfunc(lambda x: lift_ideal.reduce(x)[1])
        rank_equations = list(lift_ideal)
        for order in range(5):
            for f, g in product(
                nonzero_minors(commutator, order),
                nonzero_minors(product_matrix, 4 - order),
            ):
                rank_equations.append(lift_ideal.reduce(s.expand(f * g))[1])
        rank_ideal = groebner(rank_equations, variables)
        B = B.applyfunc(lambda x: rank_ideal.reduce(x)[1])
        if common_end_dimension(P, B, centralizer) == 1:
            counts["rank bound remaining"] += 1
    return counts


def main():
    expected = {1: (196, 76, 76, 76), 2: (594, 66, 66, 66)}
    for alpha in (1, 2):
        counts = census(alpha)
        actual = tuple(counts[key] for key in (
            "layouts", "linear Schur remaining", "quadratic remaining",
            "rank bound remaining",
        ))
        assert actual == expected[alpha], (alpha, actual)
        print(alpha, dict(counts), flush=True)


if __name__ == "__main__":
    main()
