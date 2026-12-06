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


def localized_rank_possible(case, profile, substitutions):
    blocks, determinant = case[:2]
    ideal, compressed, _, _ = compressed_ideal(blocks, profile, substitutions)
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


def check_split_quadratic():
    _, extension, weights = tuple(first_models())[2]
    layout = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3))
    cover = split_normalized_cover()
    exclusions = {
        (1, 3, 7, 5, 2): ((2, 2),),
        (1, 4, 6, 5, 2): ((2, 1),),
        (2, 4, 6, 5, 1): ((1, 2), (2, 2)),
    }
    assert cover[layout, (1, 3, 7, 5, 2)] == ((2, 2),)
    _, case = prepare_case(*layout, extension, weights)
    charts = dict(zero_weight_charts(*layout, arrow=0))
    for profile, rank_charts in exclusions.items():
        for ranks in rank_charts:
            assert ranks in cover[layout, profile]
            assert not localized_rank_possible(case, profile, charts[ranks]), (profile, ranks)


if __name__ == "__main__":
    assert check_first_families() == {"double root": (), "three roots": ()}
    check_split_quadratic()
    print("Excluded the long layout in both first families and four split quadratic charts")
