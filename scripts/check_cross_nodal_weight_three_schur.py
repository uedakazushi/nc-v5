#!/usr/bin/env python3
"""Test the graded endomorphism equations on normalized weight-three charts."""

from functools import lru_cache
from itertools import islice

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_cross_nodal_torus import first_models
from check_cross_nodal_weight_three import normalized_obstruction, zero_weight_charts
from check_cross_nodal_weight_three_localized import split_localized_cover
from check_cross_nodal_weight_two import compressed_ideal, prepare_case
from check_cross_vw_u_square_w_ideals import block_minors
from check_cross_vw_u_w_square_rank_strata import graded_endomorphism_equations


def schur_obstruction(layout, weights, substitutions, ideal, *, max_rank=6, weight=1):
    source, target = layout
    arrows = tuple(
        s.Matrix(5, 5, lambda i, j: (
            s.Symbol(f"n{arrow}_{5*i+j}").subs(substitutions)
            if target[i]-source[j] == weight else 0
        ))
        for arrow, weight in enumerate(weights)
    )
    zero = weights.index(0)
    remaining_arrows = arrows[:zero] + arrows[zero+1:]
    ring, reduce = normal_forms(ideal)
    reduce = lru_cache(maxsize=8192)(reduce)
    equations = graded_endomorphism_equations(
        *layout, arrows[zero], weight_only=weight, arrows=remaining_arrows,
    )
    for required, rows in equations:
        if required > max_rank:
            continue
        entries = {
            (i, j): value.as_expr()
            for i, row in enumerate(rows) for j, expr in enumerate(row)
            if (value := reduce(ring.from_expr(expr)))
        }
        if next(block_minors(entries, required, ring, reduce), None) is None:
            return required
    return None


def check_first_families():
    low = ((0, 1, 1, 1, 2), (1, 1, 2, 2, 2))
    high = ((0, 1, 2, 2, 3), (1, 2, 2, 3, 3))
    low_exclusions = {
        (1, 8, 8, 1): {(2, 1): 3},
        (1, 9, 7, 1): {(1, 1): 6, (2, 1): 3},
        (1, 10, 6, 1): {(2, 1): 3},
    }
    high_profiles = ((1, 6, 7, 3, 1), (1, 7, 5, 4, 1), (1, 7, 6, 3, 1))
    for name, extension, weights in islice(first_models(), 2):
        for layout, profiles in ((low, tuple(low_exclusions)), (high, high_profiles)):
            _, case = prepare_case(*layout, extension, weights)
            charts = dict(zero_weight_charts(*layout))
            for profile in profiles:
                remaining = {
                    ranks: substitutions for ranks, substitutions in charts.items()
                    if normalized_obstruction(case, profile, substitutions) is None
                }
                if layout == low:
                    exclusions = low_exclusions[profile]
                    assert remaining.keys() == exclusions.keys()
                else:
                    exclusions = {(0, 2, 1): 5}
                    expected = {(0, 2, 1)}
                    if name == "double root" and profile != (1, 7, 5, 4, 1):
                        expected.add((1, 2, 1))
                    assert remaining.keys() == expected
                for ranks, required in exclusions.items():
                    substitutions = remaining[ranks]
                    ideal, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=4)
                    assert schur_obstruction(layout, weights, substitutions, ideal) == required


def check_split():
    _, extension, weights = tuple(first_models())[2]
    cases = {}
    exclusions = {}
    for (layout, profile), rank_cover in split_localized_cover().items():
        if layout not in cases:
            _, cases[layout] = prepare_case(*layout, extension, weights)
        blocks = cases[layout][0]
        charts = dict(zero_weight_charts(*layout, arrow=0))
        for ranks in rank_cover:
            substitutions = charts[ranks]
            ideal, *_ = compressed_ideal(blocks, profile, substitutions, max_terms=4)
            condition = schur_obstruction(layout, weights, substitutions, ideal)
            if condition is not None:
                exclusions[layout, profile, ranks] = condition
    layout = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3))
    profile = (1, 4, 7, 5, 1)
    assert split_localized_cover()[layout, profile] == ((2, 1), (2, 2))
    assert exclusions == {(layout, profile, (2, 1)): 5, (layout, profile, (2, 2)): 4}


if __name__ == "__main__":
    check_first_families()
    check_split()
    print("Excluded 16 normalized charts and 11 rank profiles by graded endomorphisms")
