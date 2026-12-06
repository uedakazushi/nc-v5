#!/usr/bin/env python3
"""Restrict normalized covers to zero-weight blocks joining every adjacent group."""

import argparse
from collections import Counter

import sympy as s

from sympy import QQ
from sympy.polys.rings import ring

from check_coupled_cross_weight_supports import groebner
from check_cross_nodal_torus import census, first_models, projected_coordinate_test
from check_cross_nodal_weight_three import normalized_obstruction, zero_weight_charts
from check_cross_nodal_weight_three_schur import schur_obstruction
from check_cross_nodal_weight_four import projected_obstruction
from check_cross_nodal_weight_two import (
    OTHER, PROFILES, SOURCE, TARGET, compressed_ideal, prepare_case,
)
from check_cross_vw_u_square_w_ideals import block_minors


def connected_zero_weight_charts(source, target, arrow, *, minimum_rank):
    occupied = sorted(set(source) | {weight-1 for weight in target})
    if not occupied or occupied[-1]-occupied[0]+1 != len(occupied):
        return
    block_weights = sorted(set(source) & set(target))
    required = {}
    for weight in occupied[1:]:
        if weight not in block_weights:
            return
        deficit = sum(value >= weight for value in source) - sum(value > weight for value in target)
        if deficit < 0:
            return
        required[weight] = max(1, deficit)
    for ranks, substitutions in zero_weight_charts(
        source, target, arrow, minimum_rank=minimum_rank,
    ):
        if all(rank >= required.get(weight, 0) for weight, rank in zip(block_weights, ranks)):
            yield ranks, substitutions


def localized_projected_possible(case, layout, weights, profile, substitutions, ideal):
    inverse = s.Symbol("det_inverse")
    for coefficient in case[1]:
        value = ideal.reduce(coefficient.subs(substitutions))[1]
        if not value:
            continue
        localized = groebner([*ideal, 1-inverse*value], [inverse, *ideal.gens])
        if localized.contains(s.Integer(1)):
            continue
        if projected_obstruction(case, profile, substitutions, localized) is None and (
            schur_obstruction(layout, weights, substitutions, localized) is None
        ):
            return True
    return False


def check(*, degrees=None, model_names=None):
    models = {name: (extension, weights) for name, extension, weights in first_models()}
    cases = {}
    remaining = {}
    weight_two_exclusions = {OTHER, *((SOURCE, TARGET, 2, profile) for profile in PROFILES)}

    def track(name, source, target, degree, profile):
        layout = source, target
        if name != "split quadratic" and (source, target, degree, profile) in weight_two_exclusions:
            return
        key = name, layout
        extension, weights = models[name]
        if key not in cases:
            _, cases[key] = prepare_case(*layout, extension, weights)
        case = cases[key]
        ranks_left = []
        for ranks, substitutions in connected_zero_weight_charts(
            *layout, weights.index(0), minimum_rank=5-degree,
        ):
            ideal, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=4)
            if projected_obstruction(case, profile, substitutions, ideal) is not None:
                continue
            if schur_obstruction(layout, weights, substitutions, ideal) is not None:
                continue
            if degree == 2 and (
                normalized_obstruction(case, profile, substitutions) is not None
                or not localized_projected_possible(case, layout, weights, profile, substitutions, ideal)
            ):
                continue
            ranks_left.append(ranks)
        if ranks_left:
            remaining[name, degree, layout, profile] = tuple(ranks_left)

    census(degrees=degrees, model_names=model_names, survivor=track)
    return cover_counts(remaining)


def cover_counts(remaining):
    counts = Counter()
    layouts = set()
    for (name, degree, layout, _), ranks in remaining.items():
        counts[name, degree, "profiles"] += 1
        counts[name, degree, "charts"] += len(ranks)
        layouts.add((name, degree, layout))
    for name, degree, _ in layouts:
        counts[name, degree, "layouts"] += 1
    return counts


def check_empty_minor():
    polynomial_ring, _ = ring("x", QQ)

    def identity(value):
        return value

    assert list(block_minors({}, 0, polynomial_ring, identity)) == [polynomial_ring.one]
    projected = projected_coordinate_test({0: {}}, {0: 0}, polynomial_ring, identity)
    assert projected(0, 0, 0)
    assert projected(0, 0, 1)


if __name__ == "__main__":
    check_empty_minor()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weight", choices=(2, 3, 4, 5), type=int, action="append")
    parser.add_argument("--model", choices=tuple(name for name, _, _ in first_models()), action="append")
    args = parser.parse_args()
    counts = check(degrees=args.weight, model_names=args.model)
    if args.weight == [2]:
        expected = {"double root": (2, 2, 3), "three roots": (2, 2, 3), "split quadratic": (3, 4, 7)}
        for name in args.model or expected:
            actual = tuple(counts[name, 2, label] for label in ("layouts", "profiles", "charts"))
            assert actual == expected[name], (name, actual)
    for (name, degree, label), value in sorted(counts.items()):
        print(name, degree, label, value)
