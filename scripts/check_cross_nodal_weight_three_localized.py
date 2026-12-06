#!/usr/bin/env python3
"""Exclude normalized charts on the open set of nonzero determinant."""

from itertools import islice

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_nodal_torus import first_models
from check_cross_nodal_weight_three import (
    LONG, LONG_REMAINING, normalized_obstruction, split_normalized_cover, zero_weight_charts,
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


def check_first_families():
    remaining = {}
    for name, extension, weights in islice(first_models(), 2):
        _, case = prepare_case(*LONG, extension, weights)
        remaining[name] = tuple(
            ranks for ranks, substitutions in zero_weight_charts(*LONG)
            if normalized_obstruction(case, LONG_REMAINING, substitutions) is None
            and localized_rank_possible(case, LONG_REMAINING, substitutions)
        )
    return remaining


def check_first_family_shorter_layouts():
    excluded = ((0, 1, 1, 1, 2), (1, 1, 2, 2, 2))
    reduced = ((0, 0, 1, 1, 2), (1, 1, 1, 2, 2))
    profiles = {excluded: (1, 9, 6, 2), reduced: (1, 5, 9, 3)}
    for _, extension, weights in islice(first_models(), 2):
        for layout, profile in profiles.items():
            _, case = prepare_case(*layout, extension, weights)
            charts = {
                ranks: substitutions for ranks, substitutions in zero_weight_charts(*layout)
                if normalized_obstruction(case, profile, substitutions) is None
            }
            assert tuple(charts) == ((1, 1), (2, 1))
            remaining = tuple(
                ranks for ranks, substitutions in charts.items()
                if localized_rank_possible(case, profile, substitutions, max_terms=4)
            )
            assert remaining == (() if layout == excluded else ((1, 1),))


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
    assert check_first_families() == {"double root": (), "three roots": ()}
    check_first_family_shorter_layouts()
    check_split_quadratic()
    print("Excluded the long layout in both first families and five split quadratic charts")
