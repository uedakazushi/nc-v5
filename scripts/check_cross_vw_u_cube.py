#!/usr/bin/env python3
"""Enumerate homogeneous Jordan layouts for the cross type (vw, u^3)."""

import argparse
from collections import Counter
from itertools import product

import sympy as s

from check_coupled_cross_incidence import (
    first_tangent_bound, four_minors, incidence_ideal,
)
from check_coupled_cross_weight_supports import groebner, weighted_matrix
from rank_drop_models import centralizer_basis, common_end_dimension, partitions


def layouts():
    """Yield normalized Jordan blocks and all connected weight placements."""
    identity = s.eye(5)
    for dimension in range(1, 5):
        for zero, one in product(partitions(dimension), partitions(5 - dimension)):
            if zero[0] + one[0] < 3:
                continue
            lengths = zero + one
            primary = (0,) * dimension + (1,) * (5 - dimension)
            projection = s.diag(*primary)
            jordan = s.zeros(5)
            start = 0
            for length in lengths:
                for i in range(start, start + length - 1):
                    jordan[i + 1, i] = 1
                start += length
            conversion = (identity + jordan).inv()
            P = ((identity - projection)*jordan + projection)*conversion
            centralizer = centralizer_basis(P)
            signs = (-3,) * len(zero) + (3,) * len(one)
            for other_heads in product(range(-12, 13), repeat=len(lengths) - 1):
                heads = (0, *other_heads)
                weights = tuple(head + sign*i
                                for head, sign, length in zip(heads, signs, lengths)
                                for i in range(length))
                occupied = sorted(set(weights))
                if occupied[-1] - occupied[0] > 12:
                    continue
                if any(b - a > 3 for a, b in zip(occupied, occupied[1:])):
                    continue
                yield (zero, one, weights), P, conversion, primary, centralizer


def census(linear_only):
    counts = Counter()
    for layout, P, conversion, primary, centralizer in layouts():
        counts["layouts"] += 1
        weights = layout[2]
        D, b_variables = weighted_matrix(weights, tuple(3*x - 1 for x in primary), "b")
        if not b_variables:
            continue
        S, s_variables = weighted_matrix(weights, (-1,) * 5, "s")
        variables = s_variables + b_variables
        B = conversion*D
        solution, = s.linsolve(list(S*P-P*S-B*P), variables)
        substitution = dict(zip(variables, solution))
        B = B.subs(substitution, simultaneous=True)
        if B == s.zeros(5) or common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["linear Schur remaining"] += 1
        if linear_only:
            continue

        S = S.subs(substitution, simultaneous=True)
        variables = sorted(B.free_symbols | S.free_symbols, key=str)
        lift = list(S*B-B*S-B**2) + [s.trace(B**power) for power in range(1, 6)]
        ideal = groebner(lift, variables)

        def normal(A):
            return A.applyfunc(lambda x: ideal.reduce(s.expand(x))[1])

        Q = s.eye(5) - P
        directions = [P**2, P*Q, Q**2, -B**3, -B*Q*B, -Q**2*B]
        matrix = (P*B-B*P).row_join(directions[1]+directions[3]).col_join(
            s.zeros(5).row_join(P*B)
        )
        ideal = incidence_ideal(four_minors(normal(matrix), ideal), ideal)
        if common_end_dimension(P, normal(B), centralizer) != 1:
            continue
        counts["incidence remaining"] += 1
        if first_tangent_bound(normal(matrix), [normal(A) for A in directions], ideal) == 5:
            counts["first rigidity remaining"] += 1
            print("  remaining layout:", layout, flush=True)
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--linear-only", action="store_true")
    args = parser.parse_args()
    counts = census(args.linear_only)
    assert (counts["layouts"], counts["linear Schur remaining"]) == (12900, 170), counts
    if not args.linear_only:
        assert (counts["incidence remaining"], counts["first rigidity remaining"]) == (162, 0), counts
        counts.setdefault("first rigidity remaining", 0)
    print(dict(counts), flush=True)
