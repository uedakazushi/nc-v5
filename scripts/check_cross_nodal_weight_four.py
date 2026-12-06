#!/usr/bin/env python3
"""Verify exclusions for the nodal split quadratic at determinant weight four."""

from collections import Counter
from functools import lru_cache

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_cross_nodal_torus import (
    census, derivative_support_possible, first_models, projected_coordinate_test, projected_dimension_bound,
)
from check_cross_nodal_weight_three import zero_weight_charts
from check_cross_nodal_weight_two import compressed_ideal, prepare_case, specialize_blocks
from check_cross_vw_u_square_w_graded import matching_bound
from check_cross_vw_u_square_w_ideals import block_minors

EXCLUDED = {
    ((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)): (
        (1, 4, 4, 5, 3, 1), (1, 5, 4, 4, 3, 1), (2, 4, 4, 5, 2, 1),
    ),
    ((0, 1, 2, 2, 3), (1, 2, 2, 3, 4)): ((1, 3, 6, 4, 3, 1),),
    ((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)): ((1, 2, 5, 5, 3, 2), (1, 3, 5, 5, 3, 1)),
}


FIRST_EXCLUDED = {
    ((0, 1, 1, 1, 2), (1, 2, 2, 2, 2)): ((1, 10, 6, 1),),
    ((0, 0, 1, 1, 2), (1, 1, 2, 2, 2)): ((1, 7, 8, 2),),
    ((0, 0, 1, 1, 2), (1, 1, 1, 2, 3)): ((0, 2, 6, 7, 3),),
    ((0, 1, 2, 2, 3), (1, 2, 3, 3, 3)): ((1, 7, 6, 3, 1), (1, 8, 5, 3, 1)),
    ((0, 1, 2, 2, 3), (1, 2, 2, 3, 4)): ((0, 2, 6, 5, 4, 1), (0, 3, 4, 6, 4, 1)),
    ((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)): ((0, 3, 4, 4, 6, 1),),
}


def projected_obstruction(case, profile, substitutions, ideal, *, compress_projection=False):
    blocks, determinant, patterns, columns, rows, requirements = case
    ring, reduce = normal_forms(ideal)
    reduce = lru_cache(maxsize=8192)(reduce)

    @lru_cache(maxsize=8192)
    def substitute(value):
        return reduce(ring.from_expr(s.sympify(value).subs(substitutions)))

    if not any(substitute(value) for value in determinant):
        return "determinant"

    reduced = {
        degree: {key: value.as_expr() for key, entry in block.items()
                 if (value := reduce(ring.from_expr(entry)))}
        for degree, block in specialize_blocks(blocks, substitutions).items()
    }
    ranks = dict(zip(blocks, profile))
    for degree, rank in ranks.items():
        entries = reduced[degree]
        if matching_bound(entries) < rank or (
            0 < rank <= 4 and next(block_minors(entries, rank, ring, reduce), None) is None
        ):
            return "rank"

    kernel = {degree: len(col)-ranks[degree] for degree, col in zip(blocks, columns)}
    cokernel = {degree: len(row)-ranks[degree] for degree, row in zip(blocks, rows)}
    projected = projected_coordinate_test(reduced, ranks, ring, reduce, compress=compress_projection)
    bound = projected_dimension_bound(reduced, ranks, ring, reduce) if compress_projection else None
    for pattern, required in zip(patterns, requirements):
        specialized = {
            degree: [
                [(src, dst, row, col, value) for src, dst, row, col, entry in direction
                 if (value := substitute(entry))]
                for direction in directions
            ]
            for degree, directions in pattern.items()
        }
        if not derivative_support_possible(specialized, required, kernel, cokernel, projected, bound):
            return "projected derivative"
    return None


def check_first_families():
    reasons = Counter()
    for name, extension, weights in tuple(first_models())[:2]:
        for layout, profiles in FIRST_EXCLUDED.items():
            _, case = prepare_case(*layout, extension, weights)
            for profile in profiles:
                for ranks, substitutions in zero_weight_charts(*layout, minimum_rank=1):
                    ideal, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=4)
                    reason = projected_obstruction(case, profile, substitutions, ideal)
                    assert reason is not None, (name, layout, profile, ranks)
                    reasons[reason] += 1
    assert sum(reasons.values()) == 120
    return reasons


def check_exclusions():
    _, extension, weights = tuple(first_models())[2]
    assert weights == (0, 1, 1)
    checked = 0
    for layout, profiles in EXCLUDED.items():
        _, case = prepare_case(*layout, extension, weights)
        blocks, determinant = case[:2]
        for profile in profiles:
            for ranks, substitutions in zero_weight_charts(*layout, arrow=0, minimum_rank=1):
                ideal, *_ = compressed_ideal(blocks, profile, substitutions, max_terms=4)
                assert not any(ideal.reduce(value.subs(substitutions))[1] for value in determinant), (
                    layout, profile, ranks,
                )
                checked += 1
    assert checked == 66
    return checked


def check_coverage():
    seen = {}

    def track(name, source, target, degree, profile):
        seen.setdefault(name, set()).add(((source, target), profile))

    result = census(degrees={4}, survivor=track)
    for name, _, _ in first_models():
        _, layouts, profiles = result[name]
        split = name == "split quadratic"
        assert layouts == {4: 12 if split else 13}
        assert profiles == {4: 57 if split else 33}
        exclusions = EXCLUDED if split else FIRST_EXCLUDED
        removed = {(layout, profile) for layout, entries in exclusions.items() for profile in entries}
        assert removed < seen[name]
        remaining = seen[name] - removed
        assert (len({layout for layout, _ in remaining}), len(remaining)) == (
            (12, 51) if split else (10, 25)
        )


if __name__ == "__main__":
    print("first families:", check_first_families(), flush=True)
    print("split quadratic:", check_exclusions(), flush=True)
    check_coverage()
