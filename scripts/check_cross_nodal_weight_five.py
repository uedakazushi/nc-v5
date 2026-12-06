#!/usr/bin/env python3
"""Verify the determinant-weight-five cover after the Schur connectivity test."""

from check_cross_nodal_torus import census, first_models
from check_cross_nodal_weight_four import projected_obstruction
from check_cross_nodal_weight_three import zero_weight_charts
from check_cross_nodal_weight_three_schur import schur_obstruction
from check_cross_nodal_weight_two import compressed_ideal, prepare_case


def check():
    models = {name: (extension, weights) for name, extension, weights in first_models()}
    cases = {}
    remaining = set()

    def track(name, source, target, degree, profile):
        assert tuple(weight+1 for weight in source) == target
        assert max(source)-min(source)+1 == len(set(source))
        layout = source, target
        key = name, layout
        extension, weights = models[name]
        if key not in cases:
            _, cases[key] = prepare_case(*layout, extension, weights)
        case = cases[key]
        for ranks, substitutions in zero_weight_charts(*layout, arrow=weights.index(0), minimum_rank=1):
            if not all(ranks):
                continue
            ideal, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=4)
            if projected_obstruction(case, profile, substitutions, ideal) is None and (
                schur_obstruction(layout, weights, substitutions, ideal) is None
            ):
                remaining.add((name, source, target, profile, ranks))

    result = census(degrees={5}, survivor=track)
    for name in ("double root", "three roots"):
        assert result[name][1:] == ({5: 3}, {5: 5})
    assert result["split quadratic"][1:] == ({5: 5}, {5: 15})
    assert remaining == {
        ("split quadratic", source, target, profile, ranks)
        for source, target, profile, ranks in (
            ((0, 1, 2, 3, 3), (1, 2, 3, 4, 4), (2, 4, 5, 4, 2, 1), (1, 1, 1)),
            ((0, 1, 2, 2, 3), (1, 2, 3, 3, 4), (1, 3, 6, 5, 2, 1), (1, 1, 1)),
            ((0, 1, 1, 2, 3), (1, 2, 2, 3, 4), (1, 2, 5, 6, 3, 1), (1, 1, 1)),
            ((0, 0, 1, 2, 3), (1, 1, 2, 3, 4), (1, 2, 4, 5, 4, 2), (1, 1, 1)),
            ((0, 1, 2, 3, 4), (1, 2, 3, 4, 5), (1, 2, 4, 4, 3, 3, 1), (1, 1, 1, 1)),
            ((0, 1, 2, 3, 4), (1, 2, 3, 4, 5), (1, 2, 4, 4, 4, 2, 1), (1, 1, 1, 1)),
        )
    }
    print("No weight-five candidates in the first two families; six in the split family")


if __name__ == "__main__":
    check()
