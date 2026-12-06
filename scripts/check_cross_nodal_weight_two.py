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


def normalized_test(blocks, determinant, patterns, columns, rows, requirements,
                    profile, substitutions):
    kernel = {degree: len(col)-rank for degree, col, rank in zip(blocks, columns, profile)}
    cokernel = {degree: len(row)-rank for degree, row, rank in zip(blocks, rows, profile)}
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
    return test(profile, (), specialized_patterns, requirements, kernel, cokernel)


def compressed_ideal(blocks, profile, substitutions, *, max_terms=None, last_variable=None):
    normalized = specialize_blocks(blocks, substitutions)
    variables = sorted({symbol for block in normalized.values() for value in block.values()
                        for symbol in value.free_symbols}, key=lambda symbol: (symbol == last_variable, str(symbol)))
    ring, identity = normal_forms(groebner([], variables))
    compressed = {
        degree: remove_constant_pivots(block, rank, ring)
        for (degree, block), rank in zip(normalized.items(), profile)
    }
    generators = {
        minor.as_expr()
        for block, rank in compressed.values()
        for minor in block_minors(block, rank+1, ring, identity)
        if max_terms is None or len(minor) <= max_terms
    }
    return groebner(generators, variables), compressed, ring, identity


def prepare_case(source, target, extension, weights):
    first, first_source, first_target = graded_first(extension, weights)
    _, blocks, profiles = graded_rank_cases(
        source, target, first, first_source=first_source, first_target=first_target,
        arrow_weights=weights, symbolic_bounds=False,
    )
    determinant = determinant_coefficients(source, target, weights)
    patterns = derivative_patterns(first, first_source, first_target, source, target, weights)
    columns = tuple([5*i+j for i, j in product(range(5), repeat=2)
                     if first_source[i]-source[j] == degree] for degree in blocks)
    rows = tuple([5*i+j for i, j in product(range(5), repeat=2)
                  if first_target[i]-target[j] == degree] for degree in blocks)
    requirements = (
        required_ranks(first_source, first_target, weights),
        {-degree: rank for degree, rank in required_ranks(source, target, weights).items()},
        {degree: len(directions) for degree, directions in patterns[2].items()},
    )
    return profiles, (blocks, determinant, patterns, columns, rows, requirements)


def check():
    survivors = set()
    census(degrees={2}, survivor=lambda *case: survivors.add(case))
    expected = {
        (name, *case)
        for name in ("double root", "three roots")
        for case in (OTHER, *((SOURCE, TARGET, 2, profile) for profile in PROFILES))
    }
    assert expected <= survivors
    counts = {name: sum(case[0] == name for case in survivors) for name, _, _ in first_models()}
    assert counts == {"double root": 5, "three roots": 5, "split quadratic": 6}

    normalization = {s.Symbol(f"n1_{i}"): value
                     for i, value in {2: 1, 7: 0, 12: 0, 18: 1, 24: 1}.items()}
    u34, w34, u45, w45 = s.symbols("n0_17 n2_17 n0_23 n2_23")
    cubic = u34 * (u45 * w34 - u34 * w45)
    splits = ({u34: 0}, {w34: u34*w45})
    checked = 0
    reasons = set()
    for name, extension, weights in islice(first_models(), 2):
        profiles, case = prepare_case(SOURCE, TARGET, extension, weights)
        blocks = case[0]
        for profile in PROFILES:
            assert profile in profiles
            ideal, compressed, ring, identity = compressed_ideal(
                blocks, profile, normalization, max_terms=4,
            )
            block, rank = compressed[-3]
            assert rank == 1
            minors = {minor.monic() for minor in block_minors(block, rank, ring, identity)}
            assert minors == {ring.from_expr(u45)}
            assert ideal.contains(cubic)
            for split in splits:
                substitutions = {**normalization, u45: 1, **split}
                reason = normalized_test(*case, profile, substitutions)
                assert reason is not None, (name, profile, split)
                reasons.add(reason)
                checked += 1
    assert checked == 8
    print(f"{checked} exact normalized exclusions: {sorted(reasons)}")


def check_last():
    source, target, _, profile = OTHER
    u11, u21, w11, w21 = s.symbols("n0_0 n0_5 n2_0 n2_5")
    u33, u43, w33, w43, u54 = s.symbols("n0_12 n0_17 n2_12 n2_17 n0_23")
    ratio, parameter = s.symbols("ratio lambda")
    checked = 0
    for name, extension, weights in islice(first_models(), 2):
        profiles, case = prepare_case(source, target, extension, weights)
        assert profile in profiles
        blocks, determinant = case[:2]
        for middle_rank in (1, 2):
            normalization = {s.Symbol(f"n1_{index}"): value for index, value in {
                1: 1, 2: 0, 6: 0, 7: middle_rank-1, 13: 1, 18: 0, 24: 1,
            }.items()}
            ideal, compressed, ring, identity = compressed_ideal(
                blocks, profile, normalization, max_terms=4,
            )
            assert ideal.contains(u11*w21-u21*w11)
            block, rank = compressed[-3]
            assert rank == 1
            assert {minor.monic() for minor in block_minors(block, rank, ring, identity)} == {
                ring.from_expr(u54)
            }
            assert all(value.subs({u11: 0, u21: 0, w11: 0, w21: 0}) == 0
                       for value in determinant)
            normalization[u54] = 1
            directions = ((1, 0), (0, 1)) if middle_rank == 1 else ((1, 0),)
            for vector, pivot in product(directions, ("u", "w")):
                values = (*vector, *(ratio*i for i in vector)) if pivot == "u" else (0, 0, *vector)
                substitutions = {**normalization, **dict(zip((u11, u21, w11, w21), values))}
                if (middle_rank, vector, pivot) != (1, (0, 1), "u"):
                    assert normalized_test(*case, profile, substitutions) is not None
                    checked += 1
                    continue

                ideal, _, _, _ = compressed_ideal(blocks, profile, substitutions)
                factor = ratio**2*(ratio-1) if name == "double root" else ratio*(ratio-1)*(ratio-parameter)
                assert ideal.contains(u43*factor) and ideal.contains(w43*factor)
                assert ideal.contains(u33*w43-u43*w33)
                assert all(value.subs(substitutions).subs({u43: 0, w43: 0}) == 0
                           for value in determinant)
                ratios = (0, 1) if name == "double root" else (0, 1, parameter)
                for value, lower_pivot in product(ratios, ({u43: 1}, {u43: 0, w43: 1})):
                    chart = {**substitutions, w21: value, u33: 0, w33: 0, **lower_pivot}
                    assert normalized_test(*case, profile, chart) is not None, (name, chart)
                    checked += 1
    assert checked == 20
    print(f"{checked} exact normalized exclusions for the last weight-two layout")


if __name__ == "__main__":
    check()
    check_last()
