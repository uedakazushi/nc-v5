#!/usr/bin/env python3
"""Exact normalized exclusions on nodal determinant-weight-three layouts."""

from itertools import islice, product

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_cross_nodal_torus import census, first_models
from check_cross_nodal_weight_two import compressed_ideal, normalized_test, prepare_case
from check_cross_vw_u_square_w_ideals import block_minors

SHORT = ((0, 0, 0, 1, 1), (0, 1, 1, 1, 2))
SHORT_PROFILE = (0, 4, 10, 4, 0)
LONG = ((0, 1, 1, 2, 3), (1, 1, 2, 3, 3))
LONG_PROFILES = ((1, 4, 6, 5, 2), (1, 4, 6, 6, 1), (1, 5, 5, 5, 2), (1, 5, 6, 5, 1))
LONG_REMAINING = (1, 5, 5, 5, 2)


def zero_weight_charts(source, target, arrow=1, *, minimum_rank=2):
    groups = [
        ([i for i, weight in enumerate(target) if weight == degree],
         [j for j, weight in enumerate(source) if weight == degree])
        for degree in sorted(set(source) & set(target))
    ]
    for ranks in product(*(range(min(len(rows), len(cols))+1) for rows, cols in groups)):
        if sum(ranks) < minimum_rank:
            continue
        substitutions = {
            s.Symbol(f"n{arrow}_{5*i+j}"): int(r == c and r < rank)
            for (rows, cols), rank in zip(groups, ranks)
            for r, i in enumerate(rows) for c, j in enumerate(cols)
        }
        yield ranks, substitutions


def normalized_obstruction(case, profile, substitutions):
    blocks, determinant = case[:2]
    ideal, compressed, _, _ = compressed_ideal(blocks, profile, substitutions, max_terms=4)
    if not any(ideal.reduce(value.subs(substitutions))[1] for value in determinant):
        return "determinant"
    ring, reduce = normal_forms(ideal)
    if any(rank and next(block_minors(block, rank, ring, reduce), None) is None
           for block, rank in compressed.values()):
        return "rank"
    return normalized_test(*case, profile, substitutions)


def exclude_short(case):
    blocks, determinant = case[:2]
    covered = 0
    u1, u2, w1, w2 = s.symbols("n0_23 n0_24 n2_23 n2_24")
    ratio = s.Symbol("ratio")
    for ranks, substitutions in zero_weight_charts(*SHORT):
        if ranks != (1, 2):
            assert normalized_obstruction(case, SHORT_PROFILE, substitutions) is not None
            covered += 1
            continue

        ideal, _, _, _ = compressed_ideal(blocks, SHORT_PROFILE, substitutions, max_terms=6)
        minor = u1*w2 - u2*w1
        assert all(ideal.contains(entry*minor) for entry in (u1, u2, w1, w2))
        zero_rows = {u1: 0, u2: 0, w1: 0, w2: 0}
        assert all(value.subs(substitutions).subs(zero_rows) == 0 for value in determinant)
        for chart in ({u1: 0, u2: 1, w1: 0, w2: ratio}, {u1: 0, u2: 0, w1: 0, w2: 1}):
            assert normalized_test(*case, SHORT_PROFILE, {**substitutions, **chart}) is not None
            covered += 1
    assert covered == 4


def split_normalized_cover():
    layout = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3))
    other = ((0, 0, 1, 1, 2), (0, 1, 1, 2, 3))
    return {
        (layout, (1, 3, 7, 5, 2)): ((2, 2),),
        (layout, (1, 4, 6, 5, 2)): ((1, 1), (1, 2), (2, 1)),
        (layout, (1, 4, 7, 4, 2)): ((2, 1), (2, 2)),
        (layout, (1, 4, 7, 5, 1)): ((2, 1), (2, 2)),
        (layout, (2, 4, 6, 5, 1)): ((1, 1), (1, 2), (2, 1), (2, 2)),
        (layout, (2, 4, 7, 4, 1)): ((2, 1), (2, 2)),
        (layout, (2, 5, 6, 4, 1)): ((1, 2),),
        (other, (1, 3, 6, 5, 3, 0)): ((1, 2, 0), (1, 2, 1)),
    }


def check():
    target_layouts = (SHORT, LONG)
    seen = set()
    split = {}
    split_cases = {}
    _, split_extension, split_weights = tuple(first_models())[2]
    assert split_weights == (0, 1, 1)

    def track(name, source, target, degree, profile):
        layout = source, target
        if name == "split quadratic":
            if layout not in split_cases:
                _, split_cases[layout] = prepare_case(*layout, split_extension, split_weights)
            charts = tuple(zero_weight_charts(*layout, arrow=0))
            split[layout, profile] = tuple(
                ranks for ranks, substitutions in charts
                if normalized_obstruction(split_cases[layout], profile, substitutions) is None
            )
        elif layout in target_layouts:
            seen.add((name, *layout, degree, profile))

    census(degrees={3}, survivor=track)
    assert len(split) == 29
    split_remaining = {key: ranks for key, ranks in split.items() if ranks}
    assert split_remaining == split_normalized_cover()
    print("split quadratic: 2 layouts, 8 profiles, 17 normalized charts remain")
    assert seen == {
        (name, *layout, 3, profile)
        for name in ("double root", "three roots")
        for layout, profiles in ((SHORT, (SHORT_PROFILE,)), (LONG, LONG_PROFILES))
        for profile in profiles
    }
    exclusions = 0
    for name, extension, weights in islice(first_models(), 2):
        assert weights == (1, 0, 1)
        _, short_case = prepare_case(*SHORT, extension, weights)
        exclude_short(short_case)
        _, long_case = prepare_case(*LONG, extension, weights)
        for profile in LONG_PROFILES:
            if profile == LONG_REMAINING:
                continue
            for ranks, substitutions in zero_weight_charts(*LONG):
                assert normalized_obstruction(long_case, profile, substitutions) is not None, (
                    name, profile, ranks,
                )
                exclusions += 1
    assert exclusions == 48
    print("8 short-layout and 48 long-layout exact normalized exclusions")


if __name__ == "__main__":
    check()
