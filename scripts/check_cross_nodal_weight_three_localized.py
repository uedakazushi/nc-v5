#!/usr/bin/env python3
"""Exclude normalized charts on the open set of nonzero determinant."""

from itertools import islice

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_nodal_torus import first_models
from check_cross_nodal_weight_three import (
    LONG, LONG_PROFILES, SHORT, SHORT_PROFILE, exclude_short,
    normalized_obstruction, split_normalized_cover, zero_weight_charts,
)
from check_cross_nodal_weight_two import compressed_ideal, prepare_case
from check_cross_vw_u_square_w_ideals import block_minors


def localized_rank_possible(case, profile, substitutions, *, max_terms=None):
    blocks, determinant = case[:2]
    ideal, compressed, _, _ = compressed_ideal(
        blocks, profile, substitutions, max_terms=max_terms,
    )
    inverse = s.Symbol("det_inverse")
    for coefficient in determinant:
        reduced = ideal.reduce(coefficient.subs(substitutions))[1]
        if not reduced:
            continue
        localized = groebner([*ideal, 1-inverse*reduced], [inverse, *ideal.gens])
        if localized.contains(s.Integer(1)):
            continue
        ring, reduce = normal_forms(localized)
        if all(not rank or next(block_minors(block, rank, ring, reduce), None) is not None
               for block, rank in compressed.values()):
            return True
    return False


FIRST_PROFILE_EXCLUSIONS = {(SHORT, SHORT_PROFILE), *((LONG, profile) for profile in LONG_PROFILES)}


def check_first_families():
    for name, extension, weights in islice(first_models(), 2):
        _, short_case = prepare_case(*SHORT, extension, weights)
        exclude_short(short_case)
        _, long_case = prepare_case(*LONG, extension, weights)
        for profile in LONG_PROFILES:
            for ranks, substitutions in zero_weight_charts(*LONG):
                assert normalized_obstruction(long_case, profile, substitutions) is not None or (
                    not localized_rank_possible(long_case, profile, substitutions)
                ), (name, profile, ranks)


FIRST_LOCALIZED_EXCLUSIONS = {
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (1, 9, 6, 2)): ((1, 1), (2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 5, 9, 3)): ((2, 1),),
}


CUBIC_EVALUATION_CHART = (
    ((0, 1, 2, 2, 3), (1, 2, 2, 3, 3)), (1, 7, 6, 3, 1), (1, 2, 1),
)


def additional_localized_exclusions(name):
    """Rank charts excluded by the localized projected tests in v0.509."""
    if name == "split quadratic":
        middle = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3))
        low = ((0, 0, 1, 2, 2), (0, 1, 2, 2, 3))
        low_other = ((0, 0, 1, 1, 2), (0, 1, 1, 2, 3))
        high = ((0, 1, 1, 2, 3), (1, 1, 2, 3, 3))
        high_other = ((0, 1, 2, 2, 3), (1, 2, 2, 3, 3))
        return {
            (middle, (1, 3, 7, 5, 2)): ((1, 2), (2, 2)),
            (middle, (2, 4, 6, 5, 1)): ((1, 2),),
            (middle, (2, 4, 7, 4, 1)): ((2, 2),),
            (low, (1, 5, 5, 4, 3, 0)): ((1, 1, 2),),
            (low_other, (1, 3, 5, 5, 4, 0)): ((1, 2, 1),),
            (low_other, (1, 4, 5, 5, 3, 0)): ((1, 2, 1),),
            (high, (0, 2, 4, 6, 5, 1)): ((2, 1, 1),),
            (high, (0, 2, 5, 5, 4, 2)): ((1, 1, 1),),
            (high_other, (0, 3, 5, 6, 3, 1)): ((1, 2, 1),),
            (high_other, (0, 3, 6, 5, 3, 1)): ((1, 2, 1),),
        }
    middle = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3))
    high = ((0, 1, 2, 2, 3), (1, 2, 2, 3, 3))
    return {
        (((0, 1, 1, 1, 1), (1, 1, 1, 2, 2)), (0, 8, 8, 2)): ((3,),),
        (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (0, 7, 7, 4, 0)): ((1, 2),),
        (SHORT, (0, 4, 9, 5, 0)): ((1, 2),),
        (middle, (0, 3, 7, 6, 2)): ((1, 2), (2, 2)),
        (middle, (0, 4, 6, 6, 2)): ((2, 1),),
        (middle, (0, 4, 7, 5, 2)): ((1, 1), (1, 2)),
        (middle, (0, 4, 7, 6, 1)): ((1, 2), (2, 2)),
        (middle, (0, 4, 8, 5, 1)): ((1, 2), (2, 2)),
        (high, (1, 6, 7, 3, 1)): ((1, 2, 1),),
    }


def check_first_family_shorter_layouts():
    for _, extension, weights in islice(first_models(), 2):
        for (layout, profile), exclusions in FIRST_LOCALIZED_EXCLUSIONS.items():
            _, case = prepare_case(*layout, extension, weights)
            charts = {
                ranks: substitutions for ranks, substitutions in zero_weight_charts(*layout)
                if normalized_obstruction(case, profile, substitutions) is None
            }
            assert tuple(charts) == ((1, 1), (2, 1))
            for ranks in exclusions:
                assert not localized_rank_possible(case, profile, charts[ranks], max_terms=4)


def split_localized_cover():
    layout = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3))
    other = ((0, 0, 1, 1, 2), (0, 1, 1, 2, 3))
    return {
        (layout, (1, 4, 6, 5, 2)): ((1, 1), (1, 2)),
        (layout, (1, 4, 7, 4, 2)): ((2, 1), (2, 2)),
        (layout, (1, 4, 7, 5, 1)): ((2, 1), (2, 2)),
        (layout, (2, 4, 6, 5, 1)): ((1, 1), (2, 1)),
        (layout, (2, 4, 7, 4, 1)): ((2, 1),),
        (layout, (2, 5, 6, 4, 1)): ((1, 2),),
        (other, (1, 3, 6, 5, 3, 0)): ((1, 2, 0), (1, 2, 1)),
    }


def check_split_quadratic():
    _, extension, weights = tuple(first_models())[2]
    cases = {}
    remaining = {}
    for (current, profile), rank_cover in split_normalized_cover().items():
        if current not in cases:
            _, cases[current] = prepare_case(*current, extension, weights)
        charts = dict(zero_weight_charts(*current, arrow=0))
        ranks_left = tuple(
            ranks for ranks in rank_cover
            if localized_rank_possible(cases[current], profile, charts[ranks])
        )
        if ranks_left:
            remaining[current, profile] = ranks_left

    assert remaining == split_localized_cover()


if __name__ == "__main__":
    check_first_families()
    check_first_family_shorter_layouts()
    print("Revalidated the individual weight-three exclusions in both first families")
