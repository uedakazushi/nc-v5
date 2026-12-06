#!/usr/bin/env python3
"""Normalize and exclude two nodal weight-two rank profiles in each first family."""

from itertools import islice, product

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_nodal_torus import (
    census, derivative_patterns, determinant_coefficients, first_models,
    graded_first, graded_rank_cases, polynomial_filter, required_ranks,
)
from check_cross_vw_u_square_w_ideals import block_minors
from check_cross_vw_u_w_square_rank_strata import remove_constant_pivots

SOURCE = (0, 0, 1, 2, 3)
TARGET = (1, 1, 1, 2, 3)
PROFILES = ((1, 4, 4, 6, 3), (1, 4, 4, 7, 2))
OTHER = ((0, 1, 1, 2, 3), (1, 1, 2, 2, 3), 2, (1, 4, 7, 5, 1))


def specialize_blocks(blocks, substitutions):
    return {
        degree: {key: value for key, entry in block.items()
                 if (value := entry.subs(substitutions))}
        for degree, block in blocks.items()
    }


def check():
    survivors = set()
    census(degrees={2}, survivor=lambda *case: survivors.add(case))
    expected = {
        (name, *case)
        for name in ("double root", "three roots")
        for case in (OTHER, *((SOURCE, TARGET, 2, profile) for profile in PROFILES))
    }
    assert survivors == expected

    normalization = {s.Symbol(f"n1_{i}"): value
                     for i, value in {2: 1, 7: 0, 12: 0, 18: 1, 24: 1}.items()}
    u34, w34, u45, w45 = s.symbols("n0_17 n2_17 n0_23 n2_23")
    cubic = u34 * (u45 * w34 - u34 * w45)
    splits = ({u34: 0}, {w34: u34*w45})
    checked = 0
    reasons = set()
    for name, extension, weights in islice(first_models(), 2):
        first, first_source, first_target = graded_first(extension, weights)
        _, blocks, profiles = graded_rank_cases(
            SOURCE, TARGET, first, first_source=first_source, first_target=first_target,
            arrow_weights=weights, symbolic_bounds=False,
        )
        determinant = determinant_coefficients(SOURCE, TARGET, weights)
        patterns = derivative_patterns(first, first_source, first_target, SOURCE, TARGET, weights)
        requirements = (
            required_ranks(first_source, first_target, weights),
            {-degree: rank for degree, rank in required_ranks(SOURCE, TARGET, weights).items()},
            {degree: len(directions) for degree, directions in patterns[2].items()},
        )
        columns = tuple([5*i+j for i, j in product(range(5), repeat=2)
                         if first_source[i]-SOURCE[j] == degree] for degree in blocks)
        rows = tuple([5*i+j for i, j in product(range(5), repeat=2)
                      if first_target[i]-TARGET[j] == degree] for degree in blocks)
        normalized = specialize_blocks(blocks, normalization)
        variables = sorted({symbol for block in normalized.values() for value in block.values()
                            for symbol in value.free_symbols}, key=str)
        ring, identity = normal_forms(groebner([], variables))
        for profile in PROFILES:
            assert profile in profiles
            compressed = {
                degree: remove_constant_pivots(block, rank, ring)
                for (degree, block), rank in zip(normalized.items(), profile)
            }
            block, rank = compressed[-3]
            assert rank == 1
            minors = {minor.monic() for minor in block_minors(block, rank, ring, identity)}
            assert minors == {ring.from_expr(u45)}
            generators = {
                minor.as_expr()
                for block, rank in compressed.values()
                for minor in block_minors(block, rank+1, ring, identity)
                if len(minor) <= 4
            }
            assert groebner(generators, variables).contains(cubic)
            kernel = {degree: len(col)-rank for degree, col, rank in zip(blocks, columns, profile)}
            cokernel = {degree: len(row)-rank for degree, row, rank in zip(blocks, rows, profile)}
            for split in splits:
                substitutions = {**normalization, u45: 1, **split}
                specialized_patterns = tuple({
                    degree: [
                        [(src, dst, row, col, value)
                         for src, dst, row, col, entry in direction
                         if (value := s.sympify(entry).subs(substitutions))]
                        for direction in directions
                    ]
                    for degree, directions in pattern.items()
                } for pattern in patterns)
                test = polynomial_filter(
                    specialize_blocks(blocks, substitutions),
                    [value.subs(substitutions) for value in determinant], columns, rows,
                    extended=True, expanded=True, compressed=True,
                )
                reason = test(profile, (), specialized_patterns, requirements, kernel, cokernel)
                assert reason is not None, (name, profile, split)
                reasons.add(reason)
                checked += 1
    assert checked == 8
    print(f"{checked} exact normalized exclusions: {sorted(reasons)}")


if __name__ == "__main__":
    check()
