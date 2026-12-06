#!/usr/bin/env python3
"""Restrict normalized covers to zero-weight blocks joining every adjacent group."""

from collections import Counter

from sympy import QQ
from sympy.polys.rings import ring

from check_cross_nodal_torus import census, first_models, projected_coordinate_test
from check_cross_nodal_weight_three import zero_weight_charts
from check_cross_nodal_weight_three_schur import schur_obstruction
from check_cross_nodal_weight_four import projected_obstruction
from check_cross_nodal_weight_two import compressed_ideal, prepare_case
from check_cross_vw_u_square_w_ideals import block_minors


def connected_zero_weight_charts(source, target, arrow, *, minimum_rank):
    occupied = sorted(set(source) | {weight-1 for weight in target})
    if not occupied or occupied[-1]-occupied[0]+1 != len(occupied):
        return
    block_weights = sorted(set(source) & set(target))
    required = set(occupied[1:])
    if not required.issubset(block_weights):
        return
    for ranks, substitutions in zero_weight_charts(
        source, target, arrow, minimum_rank=minimum_rank,
    ):
        if all(rank for weight, rank in zip(block_weights, ranks) if weight in required):
            yield ranks, substitutions


def check():
    models = {name: (extension, weights) for name, extension, weights in first_models()}
    cases = {}
    remaining = {}

    def track(name, source, target, degree, profile):
        layout = source, target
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
            ranks_left.append(ranks)
        if ranks_left:
            remaining[name, degree, layout, profile] = tuple(ranks_left)

    census(survivor=track)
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
    counts = check()
    for (name, degree, label), value in sorted(counts.items()):
        print(name, degree, label, value)
