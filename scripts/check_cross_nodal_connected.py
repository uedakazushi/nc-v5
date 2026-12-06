#!/usr/bin/env python3
"""Restrict normalized covers to zero-weight blocks joining every adjacent group."""

import argparse
from collections import Counter
from functools import lru_cache
from math import comb

import sympy as s

from sympy import QQ
from sympy.polys.polyerrors import ExactQuotientFailed
from sympy.polys.rings import ring

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_nodal_torus import (
    census, compressed_extension_rows, first_models, graded_first, projected_coordinate_test,
)
from check_cross_nodal_weight_three import normalized_obstruction, zero_weight_charts
from check_cross_nodal_weight_three_localized import (
    FIRST_LOCALIZED_EXCLUSIONS, FIRST_PROFILE_EXCLUSIONS, CUBIC_EVALUATION_CHART,
    additional_localized_exclusions,
)
from check_cross_nodal_weight_three_schur import schur_obstruction
from check_cross_nodal_weight_four import projected_obstruction
from check_cross_nodal_weight_two import (
    OTHER, PROFILES, SOURCE, TARGET, compressed_ideal, prepare_case,
)
from check_cross_vw_u_square_w_ideals import block_minors
from check_cross_vw_u_w_square_rank_strata import (
    graded_endomorphism_equations, remove_constant_pivots,
)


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


@lru_cache(None)
def even_interval_decompositions(dimensions, first_end=0):
    """Multisets of even-length intervals with the prescribed dimensions."""
    start = next((i for i, dimension in enumerate(dimensions) if dimension), None)
    if start is None:
        return ((),)
    results = []
    for end in range(start+1, len(dimensions), 2):
        if not all(dimensions[start:end+1]):
            break
        if end < first_end:
            continue
        rest = tuple(dimension - int(start <= i <= end) for i, dimension in enumerate(dimensions))
        results.extend(
            ((start, end), *other)
            for other in even_interval_decompositions(rest, end if rest[start] else 0)
        )
    return tuple(results)


def pencil_interval_charts(layout, ranks, point, *, zero=0):
    """Normalize the zero arrow and an invertible evaluation of the split pencil."""
    source, target = layout
    low, high = min(min(source), min(target)), max(max(source), max(target))
    nodes = [
        tuple(i for i, weight in enumerate(side) if weight == degree)
        for degree in range(low, high+1) for side in (target, source)
    ]
    ranks_by_weight = dict(zip(sorted(set(source) & set(target)), ranks))
    for parts in even_interval_decompositions(tuple(map(len, nodes))):
        counts = Counter(low+edge//2 for start, end in parts for edge in range(start, end) if edge%2 == 0)
        if any(counts[degree] != rank for degree, rank in ranks_by_weight.items()):
            continue
        offsets = [0]*len(nodes)
        zero_edges, linear = set(), set()
        for start, end in parts:
            path = [nodes[node][offsets[node]] for node in range(start, end+1)]
            for node in range(start, end+1):
                offsets[node] += 1
            for edge, (left, right) in enumerate(zip(path, path[1:]), start):
                if edge%2:
                    linear.add((right, left))
                else:
                    zero_edges.add((left, right))
        a, b = point
        first, second = (arrow for arrow in range(3) if arrow != zero)
        substitutions = {}
        for i, target_weight in enumerate(target):
            for j, source_weight in enumerate(source):
                slot = 5*i+j
                if target_weight == source_weight:
                    substitutions[s.Symbol(f"n{zero}_{slot}")] = s.Integer((i, j) in zero_edges)
                elif target_weight == source_weight+1:
                    x, y = s.symbols(f"n{first}_{slot} n{second}_{slot}")
                    value = s.Integer((i, j) in linear)
                    if a:
                        substitutions[x] = (value-b*y)/a
                    else:
                        substitutions[y] = value/b
        yield substitutions


PENCIL_EVALUATION_POINTS = ((1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2))


def interval_split_factors(ideal):
    choices = []
    for polynomial in ideal:
        if s.count_ops(polynomial) <= 80:
            factors = tuple(factor for factor, _ in s.factor_list(polynomial)[1])
            if len(factors) > 1:
                choices.append((sum(s.count_ops(factor) for factor in factors), len(factors), str(factors), factors))
    if not choices:
        return ()
    return min(choices, key=lambda choice: choice[:3])[-1]


def factored_interval_obstructed(case, profile, substitutions, ideal, depth, schur_data):
    if ideal.contains(s.Integer(1)) or projected_obstruction(
        case, profile, substitutions, ideal, compress_projection=True,
    ) is not None or compressed_derivative_obstruction(
        case, profile, substitutions, ideal, higher_ranks=True,
    ) is not None:
        return True
    if schur_data is not None:
        opened = schur_minor_open(*schur_data, substitutions, ideal)
        if opened is None:
            return True
        if opened != ideal:
            return factored_interval_obstructed(case, profile, substitutions, opened, depth, None)
    if not depth:
        return False
    factors = interval_split_factors(ideal)
    if not factors:
        return False
    return all(
        factored_interval_obstructed(
            case, profile, substitutions, groebner([*ideal, factor], ideal.gens), depth-1, None,
        )
        for factor in factors
    )


def interval_incidence_possible(
    case, profile, substitutions, *, higher_ranks, open_parameter=False, schur_data=None, equations=(),
    factor_depth=0, early_factor_depth=0,
):
    parameter = s.Symbol("lambda") if open_parameter else None
    base, compressed, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=6, last_variable=parameter)
    variables = list(base.gens)
    if parameter is not None:
        inverse = s.Symbol("lambda_open_inverse")
        if parameter not in variables:
            variables.append(parameter)
        variables.append(inverse)
        equations = (*equations, 1-inverse*parameter*(parameter-1))
    if equations:
        base = groebner([*base, *equations], variables)
    return reduced_interval_incidence_possible(
        case, profile, substitutions, base, compressed, higher_ranks=higher_ranks,
        schur_data=schur_data, factor_depth=factor_depth, early_factor_depth=early_factor_depth,
    )


def reduced_interval_incidence_possible(
    case, profile, substitutions, base, compressed, *, higher_ranks, schur_data, factor_depth, early_factor_depth,
):
    if base.contains(s.Integer(1)) or projected_obstruction(
        case, profile, substitutions, base, compress_projection=True,
    ) is not None:
        return False
    factors = interval_split_factors(base) if early_factor_depth else ()
    if factors:
        return any(
            reduced_interval_incidence_possible(
                case, profile, substitutions, groebner([*base, factor], base.gens), compressed,
                higher_ranks=higher_ranks, schur_data=schur_data, factor_depth=factor_depth,
                early_factor_depth=early_factor_depth-1,
            )
            for factor in factors
        )
    full = complete_compressed_ideal(compressed, base)
    if factor_depth:
        return not factored_interval_obstructed(case, profile, substitutions, full, factor_depth, schur_data)
    if full.contains(s.Integer(1)):
        return False
    if schur_data is not None:
        full = schur_minor_open(*schur_data, substitutions, full)
        if full is None:
            return False
    return (
        projected_obstruction(case, profile, substitutions, full, compress_projection=True) is None
        and compressed_derivative_obstruction(
            case, profile, substitutions, full, higher_ranks=higher_ranks,
        ) is None
    )


def pencil_interval_possible(
    case, layout, profile, ranks, *, degree, zero, higher_ranks=False, open_parameter=False, schur_weights=None,
    points=None, zero_points=(), factor_depth=0, early_factor_depth=0,
):
    schur_data = (layout, schur_weights) if schur_weights is not None else None
    if points is None:
        points = PENCIL_EVALUATION_POINTS[:degree+1]
    weights = tuple(int(arrow != zero) for arrow in range(3))
    for point in points:
        for substitutions in pencil_interval_charts(layout, ranks, point, zero=zero):
            equations = tuple(
                s.prod(factors) for root in zero_points
                if (factors := evaluated_pencil_factors(layout, weights, substitutions, root)) is not None
            )
            if interval_incidence_possible(
                case, profile, substitutions, higher_ranks=higher_ranks, open_parameter=open_parameter,
                schur_data=schur_data, equations=equations, factor_depth=factor_depth,
                early_factor_depth=early_factor_depth,
            ):
                return True
    return False


def first_cubic_axis_vanishing_possible(case, layout, profile, ranks, weights, *, open_parameter=False):
    args = case, layout, profile, ranks
    options = dict(degree=3, zero=weights.index(0), higher_ranks=True, schur_weights=weights)
    u_axis, w_axis = (1, 0), (0, 1)
    if pencil_interval_possible(*args, **options, points=(u_axis,)):
        return True
    options["open_parameter"] = open_parameter
    if pencil_interval_possible(
        *args, **options, points=(w_axis,), zero_points=(u_axis,) if open_parameter else (),
    ):
        return True
    zero_points = (u_axis,) if open_parameter else (u_axis, w_axis)
    return pencil_interval_possible(*args, **options, points=((1, 1), (1, -1)), zero_points=zero_points)


def first_cubic_factored_possible(case, layout, profile, ranks, weights, *, open_parameter=False):
    args = case, layout, profile, ranks
    options = dict(degree=3, zero=weights.index(0), higher_ranks=True, schur_weights=weights)
    points = PENCIL_EVALUATION_POINTS[:4]
    zero_points = ((0, 1),) if ranks == (1, 1) else ((1, 0), (0, 1))
    if pencil_interval_possible(*args, **options, points=zero_points):
        return True
    return pencil_interval_possible(
        *args, **options, open_parameter=open_parameter, zero_points=zero_points, factor_depth=4,
        points=tuple(point for point in points if point not in zero_points),
    )


def verify_three_root_parameter_symmetry():
    parameter = s.Symbol("lambda")
    _, extension, weights = next(model for model in first_models() if model[0] == "three roots")
    arrows, _, _ = graded_first(extension, weights)
    left = (parameter**-2, parameter**-1, parameter**-1, 1, 1)
    right = (parameter**-1, parameter**-2, parameter**-2, parameter**-1, 1)
    scales = (parameter**-1, 1, 1)
    assert all(
        s.cancel(left[i]*scale*value - s.sympify(value).subs(parameter, 1/parameter)*right[j]) == 0
        for scale, coefficients in zip(scales, arrows)
        for i, j, value in coefficients
    )


def last_three_root_cubic_forms(layout, ranks):
    source, target = layout
    a, off_a, off_b, b = s.symbols("n2_0 n2_1 n2_5 n2_6")
    representatives = tuple(pencil_interval_charts(layout, ranks, (1, -1), zero=1))
    assert len(representatives) == 2
    for substitutions, eta in zip(representatives, s.symbols("n2_18 n2_23")):
        arrows = tuple(s.Matrix(5, 5, lambda i, j: (
            s.Symbol(f"n{arrow}_{5*i+j}").subs(substitutions)
            if target[i]-source[j] == int(arrow != 1) else 0
        )) for arrow in range(3))
        u, v, w = arrows
        evaluated = u-w
        assert evaluated[:2, :2] == s.eye(2) and evaluated[2:, :2] == s.zeros(3, 2)
        assert evaluated[:2, 2:] == s.zeros(2, 3)
        assert v[:2, :] == s.zeros(2, 5) and v[:, :2] == s.zeros(5, 2)
        assert w[:2, :2] == s.Matrix([[a, off_a], [off_b, b]])
        for arrow, scalar in ((u, eta+1), (w, eta)):
            value = s.expand((v+arrow).det(method="domain-ge"))
            product = s.expand(arrow[:2, :2].det()*scalar)
            assert value in (product, -product)

        diagonal = {off_a: 0, off_b: 0}
        jordan = {off_a: 1, off_b: 0}
        for fixed in (
            {**diagonal, a: -1, b: 0},
            {**diagonal, a: -1, eta: 0},
            {**diagonal, a: 0, eta: -1},
            {**jordan, a: -1, b: -1, eta: 0},
            {**jordan, a: 0, b: 0, eta: -1},
        ):
            yield {
                symbol: s.sympify(value).subs(fixed, simultaneous=True)
                for symbol, value in substitutions.items()
            } | fixed


def last_three_root_cubic_possible(case, layout, profile, ranks, weights):
    verify_three_root_parameter_symmetry()
    args = case, layout, profile, ranks
    options = dict(degree=3, zero=1, higher_ranks=True, schur_weights=weights)
    if pencil_interval_possible(*args, **options, points=((0, 1),)):
        return True
    if pencil_interval_possible(
        *args, **options, points=((1, 0),), zero_points=((0, 1),), open_parameter=True, factor_depth=4,
    ):
        return True
    return any(
        interval_incidence_possible(
            case, profile, substitutions, higher_ranks=True, open_parameter=True,
            schur_data=(layout, weights), factor_depth=4, early_factor_depth=4,
        )
        for substitutions in last_three_root_cubic_forms(layout, ranks)
    )


def last_double_quartic_interval_possible(case, layout, profile, ranks):
    zero = 1
    point, *other_points = PENCIL_EVALUATION_POINTS[:5]
    substitutions, = pencil_interval_charts(layout, ranks, point, zero=zero)
    base, compressed, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=6)
    full = complete_compressed_ideal(compressed, base)
    entry = s.Symbol("n2_11")
    if full.reduce(entry**2*(entry-1))[1]:
        return True
    return any(
        interval_incidence_possible(case, profile, branch, higher_ranks=True)
        for branch in (
            *({**substitutions, entry: s.Integer(value)} for value in (0, 1)),
            *(sub for point in other_points for sub in pencil_interval_charts(layout, ranks, point, zero=zero)),
        )
    )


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


def pencil_diagonal_blocks(source, target):
    """Cut where source and shifted target have equal cumulative dimensions."""
    size = len(source)
    breaks = [0]
    for boundary in sorted(set(source) | {weight - 1 for weight in target})[1:]:
        columns = sum(weight < boundary for weight in source)
        rows = sum(weight <= boundary for weight in target)
        if rows == columns and breaks[-1] < rows < size:
            breaks.append(rows)
    breaks.append(size)
    return tuple(zip(breaks, breaks[1:]))


def evaluated_pencil_factors(layout, weights, substitutions, point):
    source, target = layout
    zero = weights.index(0)
    linear_arrows = tuple(arrow for arrow in range(3) if arrow != zero)
    values = {zero: 1, **dict(zip(linear_arrows, point))}
    factors = []
    for start, end in pencil_diagonal_blocks(source, target):
        block = s.Matrix(end-start, end-start, lambda row, col: sum(
            values[arrow]*s.Symbol(f"n{arrow}_{5*(start+row)+(start+col)}").subs(substitutions)
            for arrow, weight in enumerate(weights)
            if target[start+row]-source[start+col] == weight
        ))
        determinant = block.det(method="domain-ge")
        if not determinant:
            return None
        factors.extend(factor for factor, _ in s.factor_list(determinant)[1])
    return tuple(sorted(set(factors), key=str))


def split_quartic_column_rank_obstructed(compressed, ideal):
    """Bound three columns of the degree -1 block by the degree -2 rank."""
    entries, required = compressed[-1]
    upper_entries, upper_rank = compressed[-2]
    columns = {j for _, j in entries}
    selected = {2, 3, 4}
    if not selected <= columns or upper_rank + len(columns-selected) >= required:
        return False
    ring, reduce = normal_forms(ideal)
    block = {key: f for key, f in entries.items() if key[1] in selected}
    order = upper_rank+1
    minors = {minor.monic() for minor in block_minors(block, order, ring, reduce)}
    upper_minors = {minor.monic() for minor in block_minors(upper_entries, order, ring, reduce)}
    return minors <= upper_minors


def compressed_rank_obstructed(entries, required, ideal):
    ring, reduce = normal_forms(ideal)
    reduce = lru_cache(maxsize=8192)(reduce)
    return next(block_minors(entries, required, ring, reduce), None) is None


def compressed_derivative_obstruction(case, profile, substitutions, ideal, *, higher_ranks=False):
    blocks, _, patterns, columns, rows, requirements = case
    ring, reduce = normal_forms(ideal)
    reduce = lru_cache(maxsize=8192)(reduce)
    reduced = tuple({
        slot: value.as_expr() for slot, entry in block.items()
        if (value := reduce(ring.from_expr(entry.subs(substitutions))))
    } for block in blocks.values())
    evaluate = compressed_extension_rows(reduced, profile, columns, rows, ring, reduce)
    indices = {degree: i for i, degree in enumerate(blocks)}
    kernel = {d: len(c)-r for d, c, r in zip(blocks, columns, profile)}
    cokernel = {d: len(c)-r for d, c, r in zip(blocks, rows, profile)}
    for pattern, required in zip(patterns, requirements):
        for degree, rank in required.items():
            if rank <= 0 or (rank != 1 and not higher_ranks):
                continue
            directions = [
                [(indices[src], col, indices[dst], row, entry.subs(substitutions))
                 for src, dst, row, col, entry in direction if kernel[src] and cokernel[dst]]
                for direction in pattern[degree]
            ]
            try:
                # The generator emits only nonzero rows, or None if it cannot finish.
                if rank == 1:
                    if next(evaluate(directions), ()) == ():
                        return degree, rank
                    continue
                evaluations = list(evaluate(directions))
                if None in evaluations:
                    continue
                entries = {(i, j): value.as_expr() for i, row in enumerate(evaluations)
                           for j, value in enumerate(row) if value}
                row_count = len({i for i, _ in entries})
                col_count = len({j for _, j in entries})
                if comb(row_count, rank)*comb(col_count, rank) <= 10000:
                    if next(block_minors(entries, rank, ring, reduce), None) is None:
                        return degree, rank
            except ExactQuotientFailed:
                continue
    return None


def sharpen_local_incidence(blocks, profile, substitutions, base):
    """Adjoin small rank minors after taking constant pivots in the open chart."""
    ring, reduce = normal_forms(base)
    reduce = lru_cache(maxsize=8192)(reduce)
    equations = set()
    for block, rank in zip(blocks.values(), profile):
        entries = {
            cell: value.as_expr() for cell, entry in block.items()
            if (value := reduce(ring.from_expr(entry.subs(substitutions))))
        }
        entries, rank = remove_constant_pivots(entries, rank, ring)
        rows = len({i for i, _ in entries})
        cols = len({j for _, j in entries})
        if rank <= 3 and comb(rows, rank+1)*comb(cols, rank+1) <= 400:
            equations.update(minor.monic().as_expr()
                             for minor in block_minors(entries, rank+1, ring, reduce))
    return groebner([*base, *equations], base.gens) if equations else base


def pencil_open_possible(case, layout, weights, profile, substitutions, *, degree, max_terms=2, base=None,
                        compressed_derivatives=False, schur_max_rank=6, schur_weight=1,
                        local_incidence=False, compress_projection=False):
    if base is None:
        base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=max_terms)

    # A binary form of degree d vanishing at d+1 distinct points is zero.
    for point in PENCIL_EVALUATION_POINTS[:degree+1]:
        factors = evaluated_pencil_factors(layout, weights, substitutions, point)
        if factors is None or any(not base.reduce(factor)[1] for factor in factors):
            continue
        inverses = s.symbols(f"pencil_inverse:{len(factors)}")
        localized = groebner(
            [*base, *(1-z*factor for z, factor in zip(inverses, factors))],
            [*inverses, *base.gens],
        )
        if localized.contains(s.Integer(1)):
            continue
        if projected_obstruction(
            case, profile, substitutions, localized, compress_projection=compress_projection,
        ) is not None:
            continue
        if compressed_derivatives and compressed_derivative_obstruction(
            case, profile, substitutions, localized,
        ) is not None:
            continue
        if local_incidence:
            stronger = sharpen_local_incidence(case[0], profile, substitutions, localized)
            if stronger.contains(s.Integer(1)) or projected_obstruction(
                case, profile, substitutions, stronger,
            ) is not None or compressed_derivative_obstruction(
                case, profile, substitutions, stronger,
            ) is not None:
                continue
        if schur_obstruction(
            layout, weights, substitutions, localized, max_rank=schur_max_rank, weight=schur_weight,
        ) is None:
            return True
    return False


LAST_WEIGHT_FIVE_CHART = (
    ((0, 0, 1, 2, 3), (1, 1, 2, 3, 4)), (1, 2, 4, 5, 4, 2), (1, 1, 1),
)


def schur_equations(layout, weights, substitutions, *, weight_only=None):
    source, target = layout
    arrows = tuple(
        s.Matrix(5, 5, lambda i, j: (
            s.Symbol(f"n{arrow}_{5*i+j}").subs(substitutions)
            if target[i]-source[j] == weight else 0
        ))
        for arrow, weight in enumerate(weights)
    )
    zero = weights.index(0)
    return graded_endomorphism_equations(
        source, target, arrows[zero], weight_only=weight_only,
        arrows=arrows[:zero] + arrows[zero+1:],
    )


def square_schur_open(layout, weights, substitutions, base, *, weight_only=None):
    factors = set()
    for needed, rows in schur_equations(layout, weights, substitutions, weight_only=weight_only):
        if needed == 1 and not any(base.reduce(entry)[1] for row in rows for entry in row):
            return None
        if not rows or len(rows) != needed or len(rows[0]) != needed:
            continue
        determinant = s.Matrix(rows).det(method="domain-ge")
        if not base.reduce(determinant)[1]:
            return None
        factors.update(factor for factor, _ in s.factor_list(determinant)[1])
    if not factors:
        return base
    inverses = s.symbols(f"schur_inverse:{len(factors)}")
    result = groebner(
        [*base, *(1-z*factor for z, factor in zip(inverses, sorted(factors, key=str)))],
        [*inverses, *base.gens],
    )
    return None if result.contains(s.Integer(1)) else result


FIRST_CUBIC_INTERVAL_CHARTS = {
    (((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (0, 5, 8, 5, 0), (1, 2)),
    (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (0, 6, 8, 4, 0), (1, 1)),
    (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (0, 6, 8, 4, 0), (1, 2)),
    (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (0, 7, 8, 3, 0), (1, 2)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 1, 2)), (0, 5, 10, 3), (3,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 1, 2)), (0, 6, 9, 3), (3,)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 5, 9, 3), (1, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 6, 9, 2), (1, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 7, 7, 3), (2, 1)),
    (((0, 1, 1, 1, 1), (1, 1, 1, 2, 2)), (0, 9, 8, 1), (3,)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 3, 7, 6, 2), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 3, 7, 6, 2), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 4, 7, 6, 1), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 4, 7, 6, 1), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 4, 8, 5, 1), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 5, 7, 5, 1), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 5, 7, 5, 1), (2, 2)),
    (((0, 1, 2, 2, 3), (1, 2, 2, 3, 3)), (1, 6, 6, 4, 1), (1, 1, 1)),
    (((0, 1, 2, 2, 3), (1, 2, 2, 3, 3)), (1, 6, 6, 4, 1), (1, 2, 1)),
}

DOUBLE_ROOT_CUBIC_INTERVAL_CHARTS = FIRST_CUBIC_INTERVAL_CHARTS | {
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 4, 6, 6, 2), (1, 2)),
}


DOUBLE_ROOT_LAST_CUBIC_CHARTS = {
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 6, 8, 3), (1, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 6, 8, 3), (2, 1)),
}

THREE_ROOTS_CUBIC_FACTORED_CHART = (
    ((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 6, 8, 3), (2, 1),
)


LAST_THREE_ROOT_CUBIC_CHART = (
    ((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 6, 8, 3), (1, 1),
)


THREE_ROOTS_CUBIC_SYMMETRY_CHARTS = {
    (((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (0, 4, 9, 5, 0), (1, 1)): 0,
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (1, 8, 7, 2), (1, 1)): 4,
}


THREE_ROOTS_CUBIC_FACTORED_WITHOUT_AXES = {
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (1, 8, 7, 2), (2, 1)),
}


FIRST_CUBIC_AXIS_VANISHING_CHART = (
    ((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (0, 5, 9, 4, 0), (1, 2),
)


DOUBLE_ROOT_CUBIC_SCHUR_INTERVAL_CHARTS = {
    (((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (0, 4, 9, 5, 0), (1, 1)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (1, 8, 7, 2), (1, 1)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (1, 8, 7, 2), (2, 1)),
}


LAST_FIRST_QUARTIC_INTERVAL_CHART = (
    ((0, 1, 1, 1, 1), (1, 1, 2, 2, 2)), (0, 10, 7, 1), (2,),
)


DOUBLE_ROOT_QUARTIC_INTERVAL_CHARTS = {
    (((0, 0, 0, 1, 1), (1, 1, 1, 1, 2)), (0, 4, 11, 3), (2,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (0, 7, 9, 2), (1,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (0, 7, 9, 2), (2,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (0, 7, 9, 2), (3,)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 3)), (0, 3, 5, 8, 2), (2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 3)), (0, 3, 6, 7, 2), (2, 1)),
    (((0, 0, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 4, 6, 6, 2), (1, 2)),
    (((0, 0, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 5, 6, 5, 2), (1, 2)),
    (((0, 1, 1, 1, 1), (1, 1, 2, 2, 2)), (0, 9, 8, 1), (2,)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 3)), (0, 3, 7, 7, 1), (2, 1)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 3)), (0, 3, 8, 6, 1), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (0, 4, 8, 5, 1), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (0, 4, 8, 5, 1), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (0, 4, 9, 4, 1), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (0, 5, 8, 4, 1), (1, 2)),
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (0, 6, 7, 4, 1), (1, 2)),
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (0, 7, 7, 3, 1), (1, 2)),
}


THREE_ROOTS_QUARTIC_PARAMETER_CHARTS = {
    (((0, 0, 0, 1, 1), (1, 1, 1, 1, 2)), (0, 4, 11, 3), (2,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (0, 7, 9, 2), (2,)),
}

THREE_ROOTS_QUARTIC_INTERVAL_CHARTS = DOUBLE_ROOT_QUARTIC_INTERVAL_CHARTS - THREE_ROOTS_QUARTIC_PARAMETER_CHARTS


FIRST_QUARTIC_SCHUR_CHART = (
    ((0, 1, 2, 2, 3), (1, 2, 2, 3, 4)), (0, 3, 5, 6, 3, 1), (1, 2, 1),
)


FIRST_QUARTIC_FULL_CHARTS = {
    (((0, 1, 1, 2, 2), (1, 1, 2, 3, 3)), (0, 4, 6, 6, 2), (2, 1)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)), (0, 3, 4, 5, 5, 1), (2, 1, 1)),
}


def complete_compressed_ideal(compressed, base):
    """Adjoin the full rank upper bounds one block at a time."""
    for block, rank in compressed.values():
        ring, reduce = normal_forms(base)
        reduce = lru_cache(maxsize=8192)(reduce)
        entries = {
            key: value.as_expr() for key, entry in block.items()
            if (value := reduce(ring.from_expr(entry)))
        }
        minors = {value.monic().as_expr() for value in block_minors(entries, rank+1, ring, reduce)}
        if minors:
            base = groebner([*base, *minors], base.gens)
    return base


SPLIT_QUARTIC_RANK_CHART = (
    ((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (1, 6, 7, 3, 1), (1, 2),
)


SPLIT_QUARTIC_LOCAL_INCIDENCE_CHARTS = {
    (((0, 1, 2, 2, 3), (1, 2, 2, 3, 4)), (1, 3, 5, 5, 3, 1), (1, 2, 1)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)), (1, 3, 4, 5, 4, 1), (2, 1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 3, 3)), (2, 5, 6, 4, 1), (2, 1)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 3)), (1, 3, 7, 6, 1), (2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 3)), (1, 2, 6, 7, 2), (2, 1)),
}


SPLIT_QUARTIC_SIX_TERM_DERIVATIVE_CHARTS = {
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (2, 6, 7, 2, 1), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (1, 5, 8, 3, 1), (1, 2)),
}


SPLIT_CUBIC_COMPRESSED_PROJECTION_CHARTS = {
    (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (2, 7, 6, 3, 0), (1, 2)),
    (((0, 0, 1, 1, 2), (0, 1, 1, 2, 3)), (1, 3, 6, 5, 3, 0), (1, 2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (0, 2, 6, 7, 3), (1, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (0, 2, 6, 7, 3), (2, 1)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (0, 3, 8, 5, 2), (2, 1)),
    (((0, 1, 2, 2, 2), (1, 1, 2, 3, 3)), (2, 5, 6, 3, 2), (1, 1)),
}

SPLIT_CUBIC_JOINT_DERIVATIVE_CHARTS = {
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 5, 1), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (2, 4, 6, 5, 1), (1, 1)),
    (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (2, 6, 7, 3, 0), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 6, 5, 2), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 4, 2), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 4, 2), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 4, 2), (2, 2)),
}


SPLIT_CUBIC_INTERVAL_CHARTS = {
    (((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (2, 5, 7, 4, 0), (1, 1)),
    (((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (2, 5, 7, 4, 0), (1, 2)),
    (((0, 0, 0, 1, 1), (0, 1, 1, 1, 2)), (2, 6, 6, 4, 0), (1, 2)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (0, 3, 7, 6, 2), (1, 1)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 2)), (0, 3, 7, 6, 2), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (2, 5, 6, 4, 1), (1, 2)),
}


SPLIT_QUARTIC_INTERVAL_CHARTS = {
    (((0, 0, 0, 1, 1), (1, 1, 1, 1, 2)), (1, 6, 8, 3), (2,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (2, 6, 8, 2), (1,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (2, 6, 8, 2), (2,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (2, 6, 8, 2), (3,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (2, 7, 7, 2), (2,)),
    (((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (2, 7, 7, 2), (3,)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 3)), (1, 3, 6, 6, 2), (2, 1)),
    (((0, 1, 1, 1, 1), (1, 1, 2, 2, 2)), (3, 7, 7, 1), (2,)),
    (((0, 1, 1, 1, 1), (1, 1, 2, 2, 2)), (3, 8, 6, 1), (2,)),
    (((0, 1, 1, 1, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 5, 1), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (1, 4, 8, 4, 1), (1, 2)),
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (2, 5, 7, 3, 1), (1, 1)),
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (2, 5, 7, 3, 1), (1, 2)),
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (2, 6, 6, 3, 1), (1, 2)),
}


LAST_SPLIT_CUBIC_INTERVAL_CHART = (
    ((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (3, 6, 6, 3, 0), (1, 2),
)


SPLIT_CUBIC_FULL_DERIVATIVE_CHART = (
    ((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (3, 6, 6, 3, 0), (1, 1),
)


SPLIT_CUBIC_LOCAL_INCIDENCE_CHARTS = {
    (((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (2, 6, 7, 3, 0), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 3, 7, 5, 2), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 6, 5, 2), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 5, 6, 5, 1), (1, 1)),
}


SPLIT_QUARTIC_COLUMN_RANK_CHART = (
    ((0, 0, 1, 1, 1), (1, 1, 1, 2, 2)), (2, 8, 6, 2), (3,),
)


FIRST_QUARTIC_LOCAL_INCIDENCE_CHART = (
    ((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)), (0, 4, 6, 4, 3, 1), (1, 1, 2),
)


FIRST_QUARTIC_COMPRESSED_PROJECTION_CHART = (
    ((0, 1, 1, 2, 2), (1, 1, 2, 3, 3)), (0, 5, 6, 6, 1), (2, 1),
)


FIRST_QUARTIC_LOCAL_DERIVATIVE_CHART = (
    ((0, 1, 1, 2, 2), (1, 1, 2, 3, 3)), (0, 6, 6, 5, 1), (2, 1),
)


SPLIT_QUARTIC_SCHUR_CHART = (
    ((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)), (1, 3, 6, 4, 3, 1), (1, 1, 2),
)


SPLIT_QUARTIC_DERIVATIVE_CHARTS = {
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (1, 5, 7, 4, 1), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 2, 2, 2, 3)), (1, 5, 7, 4, 1), (1, 2)),
    (((0, 0, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 6, 5, 2), (1, 2)),
    (((0, 0, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 4, 2), (1, 2)),
    (((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)), (1, 3, 5, 5, 3, 1), (1, 1, 1)),
    (((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)), (1, 4, 5, 4, 3, 1), (1, 1, 2)),
    (((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)), (1, 4, 6, 3, 3, 1), (1, 1, 2)),
    (((0, 1, 2, 3, 3), (1, 2, 3, 3, 4)), (1, 4, 6, 4, 2, 1), (1, 1, 2)),
}


SPLIT_QUARTIC_SIX_TERM_CHART = (
    ((0, 0, 1, 2, 2), (0, 1, 2, 3, 3)), (2, 4, 6, 3, 3, 0), (1, 1, 1),
)


SPLIT_QUARTIC_CHARTS = {
    (((0, 1, 2, 2, 2), (1, 2, 2, 3, 3)), (2, 6, 6, 3, 1), (1, 1)),
    (((0, 1, 2, 2, 3), (1, 2, 2, 3, 4)), (1, 3, 5, 5, 3, 1), (1, 1, 1)),
    (((0, 1, 2, 2, 3), (1, 2, 2, 3, 4)), (1, 3, 5, 6, 2, 1), (1, 2, 1)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)), (1, 2, 4, 5, 4, 2), (2, 1, 1)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)), (1, 2, 5, 5, 4, 1), (2, 1, 1)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 4)), (1, 3, 4, 4, 5, 1), (2, 1, 1)),
}


FIRST_CUBIC_LOWEST_DERIVATIVE_PROFILE = (
    ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 4, 6, 6, 2),
)
FIRST_CUBIC_SCHUR_CHART = (
    ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (0, 3, 7, 7, 1), (1, 1),
)


FIRST_CUBIC_DERIVATIVE_PROFILE = (
    ((0, 0, 1, 1, 1), (0, 1, 1, 2, 2)), (0, 6, 9, 3, 0),
)


SPLIT_CUBIC_DERIVATIVE_CHARTS = {
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (0, 2, 7, 6, 3), (2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (0, 3, 6, 7, 2), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 3, 7, 5, 2), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 6, 6, 1), (1, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 4, 7, 4, 2), (1, 2)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 5, 6, 4, 2), (1, 1)),
    (((0, 0, 1, 1, 2), (0, 1, 1, 2, 3)), (1, 3, 5, 5, 4, 0), (1, 1, 1)),
    (((0, 1, 2, 2, 3), (1, 2, 2, 3, 3)), (0, 3, 5, 6, 3, 1), (1, 1, 1)),
}


SPLIT_CUBIC_RANK_CHART = (
    ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 3, 8, 4, 2), (2, 1),
)


SPLIT_CUBIC_RANK_FACTOR_CHARTS = {
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (2, 4, 6, 5, 1), (2, 1)),
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (2, 4, 7, 4, 1), (2, 1)),
}


SPLIT_CUBIC_COMBINED_CHARTS = {
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (1, 5, 6, 4, 2), (1, 2)),
    (((0, 0, 1, 1, 2), (0, 1, 1, 2, 3)), (1, 3, 5, 6, 3, 0), (1, 1, 1)),
    (((0, 0, 1, 1, 2), (0, 1, 1, 2, 3)), (1, 4, 5, 5, 3, 0), (1, 1, 1)),
}


FIRST_CUBIC_EIGHT_TERM_CHARTS = {
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 6, 9, 2), (2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (1, 7, 8, 2), (2, 1)),
}


def cubic_incidence_factor_open(entries, required, base, factor):
    ring, reduce = normal_forms(base)
    ring_factor = ring.from_expr(factor)
    minors = tuple(block_minors(entries, required, ring, reduce))
    assert minors and all(not minor.rem(ring_factor) for minor in minors)
    inverse = s.Symbol("incidence_inverse")
    opened = groebner([*base, 1-inverse*factor], [inverse, *base.gens])
    return None if opened.contains(s.Integer(1)) else opened


SPLIT_CUBIC_EIGHT_TERM_CHARTS = {
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (0, 3, 6, 7, 2), (2, 1)),
    (((0, 0, 1, 1, 2), (1, 1, 1, 2, 2)), (0, 3, 7, 6, 2), (2, 1)),
}


SPLIT_CUBIC_SCHUR_CHARTS = {
    (((0, 0, 1, 2, 2), (0, 1, 2, 2, 3)), (1, 4, 6, 4, 3, 0), (1, 1, 2)),
    (((0, 0, 1, 2, 2), (0, 1, 2, 2, 3)), (1, 5, 6, 3, 3, 0), (1, 1, 2)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 3)), (0, 2, 5, 6, 4, 1), (2, 1, 1)),
}


SPLIT_CUBIC_MINOR_CHARTS = {
    (((0, 1, 1, 2, 2), (1, 1, 2, 2, 3)), (2, 4, 6, 5, 1), (2, 2)),
    (((0, 0, 1, 2, 2), (0, 1, 2, 2, 3)), (1, 4, 6, 4, 3, 0), (1, 1, 1)),
    (((0, 0, 1, 1, 2), (0, 1, 1, 2, 3)), (1, 3, 5, 6, 3, 0), (1, 2, 1)),
    (((0, 1, 1, 2, 3), (1, 1, 2, 3, 3)), (0, 2, 5, 5, 4, 2), (2, 1, 1)),
    (((0, 1, 2, 2, 3), (1, 1, 2, 3, 4)), (1, 3, 4, 5, 3, 2), (1, 1, 1)),
}


def schur_minor_open(layout, weights, substitutions, base):
    ring, reduce = normal_forms(base)
    reduce = lru_cache(maxsize=8192)(reduce)
    factors = set()
    for needed, rows in schur_equations(layout, weights, substitutions):
        entries = {
            (i, j): value.as_expr()
            for i, row in enumerate(rows) for j, entry in enumerate(row)
            if (value := reduce(ring.from_expr(entry)))
        }
        row_count = len({i for i, _ in entries})
        col_count = len({j for _, j in entries})
        if needed > 6 or comb(row_count, needed)*comb(col_count, needed) > 1800:
            continue
        common = ring.zero
        for minor in block_minors(entries, needed, ring, reduce):
            common = common.gcd(minor) if common else minor
            if common.is_ground:
                break
        if not common:
            return None
        factors.update(factor for factor, _ in s.factor_list(common.as_expr())[1])
    if not factors:
        return base
    inverses = s.symbols(f"schur_minor_inverse:{len(factors)}")
    opened = groebner(
        [*base, *(1-z*factor for z, factor in zip(inverses, sorted(factors, key=str)))],
        [*inverses, *base.gens],
    )
    return None if opened.contains(s.Integer(1)) else opened


LAST_WEIGHT_TWO_CHART = (
    ((0, 1, 1, 2, 3), (1, 1, 2, 2, 3)), (0, 2, 4, 6, 4, 2), (1, 1, 1),
)


def split_cubic_combined_open(layout, weights, profile, substitutions, compressed, base):
    opened = square_schur_open(layout, weights, substitutions, base)
    if opened is None:
        return None
    if profile == (1, 5, 6, 4, 2):
        a, b, c, d = s.symbols("n1_0 n2_5 n1_5 n2_0")
        opened = cubic_incidence_factor_open(*compressed[1], opened, a*b-c*d)
    if profile == (1, 4, 5, 5, 3, 0):
        a, b, c, d, u, v = s.symbols("n1_18 n2_17 n1_17 n2_18 n1_24 n2_24")
        opened = cubic_incidence_factor_open(*compressed[-2], opened, v*(u-v)*(a*b-c*d))
    if opened is None:
        return None
    return schur_minor_open(layout, weights, substitutions, opened)


def last_weight_two_possible(case, layout, weights, profile, substitutions, base):
    a, b, c, d = s.symbols("n1_0 n2_5 n1_5 n2_0")
    factor = a*b - c*d
    ((needed, rows),) = schur_equations(layout, weights, substitutions, weight_only=2)
    assert needed == 2
    ring, reduce = normal_forms(base)
    entries = {
        (i, j): value.as_expr()
        for i, row in enumerate(rows) for j, entry in enumerate(row)
        if (value := reduce(ring.from_expr(entry)))
    }
    minors = tuple(block_minors(entries, needed, ring, reduce))
    assert minors and all(not minor.rem(ring.from_expr(factor)) for minor in minors)
    # The compressed upper-rank equations all hold on this chart.
    full, *_ = compressed_ideal(case[0], profile, substitutions)
    inverse = s.Symbol("schur_factor_inverse")
    gens = [inverse, *base.gens, *(gen for gen in full.gens if gen not in base.gens)]
    opened = groebner([*base, *full, 1-inverse*factor], gens)
    return not opened.contains(s.Integer(1)) and pencil_open_possible(
        case, layout, weights, profile, substitutions, degree=2, base=opened,
    )


def last_weight_five_schur_possible(case, layout, weights, profile, substitutions):
    base, *_ = compressed_ideal(case[0], profile, substitutions)
    schur_open = square_schur_open(layout, weights, substitutions, base, weight_only=-3)
    return schur_open is not None and pencil_open_possible(
        case, layout, weights, profile, substitutions, degree=5, base=schur_open,
    )


def check(*, degrees=None, model_names=None, localized=False):
    models = {name: (extension, weights) for name, extension, weights in first_models()}
    remaining = {}
    additional_exclusions = {name: additional_localized_exclusions(name) for name in models}
    eight_term_charts = {
        "double root": FIRST_CUBIC_EIGHT_TERM_CHARTS,
        "three roots": FIRST_CUBIC_EIGHT_TERM_CHARTS,
        "split quadratic": SPLIT_CUBIC_EIGHT_TERM_CHARTS,
    }
    first_derivative_charts = {(*FIRST_CUBIC_DERIVATIVE_PROFILE, ranks) for ranks in ((1, 1), (1, 2))}
    derivative_charts = {
        "double root": first_derivative_charts | {
            (*FIRST_CUBIC_LOWEST_DERIVATIVE_PROFILE, (1, 1)), FIRST_CUBIC_SCHUR_CHART,
        },
        "three roots": first_derivative_charts | {
            (*FIRST_CUBIC_LOWEST_DERIVATIVE_PROFILE, (1, 1)),
            (*FIRST_CUBIC_LOWEST_DERIVATIVE_PROFILE, (1, 2)),
            FIRST_CUBIC_SCHUR_CHART,
        },
        "split quadratic": SPLIT_CUBIC_DERIVATIVE_CHARTS,
    }
    first_interval_charts = {
        ("double root", 3): DOUBLE_ROOT_CUBIC_INTERVAL_CHARTS,
        ("three roots", 3): FIRST_CUBIC_INTERVAL_CHARTS,
        ("double root", 4): DOUBLE_ROOT_QUARTIC_INTERVAL_CHARTS,
        ("three roots", 4): THREE_ROOTS_QUARTIC_INTERVAL_CHARTS,
    }
    weight_two_exclusions = {OTHER, *((SOURCE, TARGET, 2, profile) for profile in PROFILES)}

    def track(name, source, target, degree, profile, case):
        layout = source, target
        if name != "split quadratic" and (source, target, degree, profile) in weight_two_exclusions:
            return
        excluded_ranks = ()
        if degree == 3:
            excluded_ranks = additional_exclusions[name].get((layout, profile), ())
            if name != "split quadratic":
                if (layout, profile) in FIRST_PROFILE_EXCLUSIONS:
                    return
                excluded_ranks += FIRST_LOCALIZED_EXCLUSIONS.get((layout, profile), ())
        _, weights = models[name]
        ranks_left = []
        for ranks, substitutions in connected_zero_weight_charts(
            *layout, weights.index(0), minimum_rank=5-degree,
        ):
            if ranks in excluded_ranks:
                continue
            if degree == 3 and name != "split quadratic" and (
                layout, profile, ranks
            ) == CUBIC_EVALUATION_CHART:
                continue
            chart = layout, profile, ranks
            if name == "split quadratic" and (
                degree == 3 and (chart in SPLIT_CUBIC_INTERVAL_CHARTS or chart == LAST_SPLIT_CUBIC_INTERVAL_CHART)
                or degree == 4 and chart in SPLIT_QUARTIC_INTERVAL_CHARTS
            ):
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0),
                    higher_ranks=degree == 4 or chart == LAST_SPLIT_CUBIC_INTERVAL_CHART,
                ):
                    continue
            if name == "double root" and degree == 3 and chart in DOUBLE_ROOT_CUBIC_SCHUR_INTERVAL_CHARTS:
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0),
                    higher_ranks=True, schur_weights=weights,
                ):
                    continue
            if name != "split quadratic" and degree == 3 and chart == FIRST_CUBIC_AXIS_VANISHING_CHART:
                if not first_cubic_axis_vanishing_possible(
                    case, layout, profile, ranks, weights, open_parameter=name == "three roots",
                ):
                    continue
            if degree == 3 and (
                name == "double root" and chart in DOUBLE_ROOT_LAST_CUBIC_CHARTS
                or name == "three roots" and chart == THREE_ROOTS_CUBIC_FACTORED_CHART
            ):
                if not first_cubic_factored_possible(
                    case, layout, profile, ranks, weights, open_parameter=name == "three roots",
                ):
                    continue
            if name == "three roots" and degree == 3 and chart in THREE_ROOTS_CUBIC_FACTORED_WITHOUT_AXES:
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0),
                    higher_ranks=True, open_parameter=True, schur_weights=weights, factor_depth=4,
                ):
                    continue
            if name == "three roots" and degree == 3 and chart in THREE_ROOTS_CUBIC_SYMMETRY_CHARTS:
                verify_three_root_parameter_symmetry()
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0),
                    higher_ranks=True, open_parameter=True, schur_weights=weights, factor_depth=4,
                    early_factor_depth=THREE_ROOTS_CUBIC_SYMMETRY_CHARTS[chart],
                    points=((1, 0), (0, 1), (1, -1)),
                ):
                    continue
            if name == "three roots" and degree == 3 and chart == LAST_THREE_ROOT_CUBIC_CHART:
                if not last_three_root_cubic_possible(case, layout, profile, ranks, weights):
                    continue
            if chart in first_interval_charts.get((name, degree), ()):
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0), higher_ranks=True,
                ):
                    continue
            if name == "three roots" and degree == 4 and chart in THREE_ROOTS_QUARTIC_PARAMETER_CHARTS:
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0),
                    higher_ranks=True, open_parameter=True,
                ):
                    continue
            if name == "double root" and degree == 4 and chart == LAST_FIRST_QUARTIC_INTERVAL_CHART:
                if not last_double_quartic_interval_possible(case, layout, profile, ranks):
                    continue
            if name == "three roots" and degree == 4 and chart == LAST_FIRST_QUARTIC_INTERVAL_CHART:
                if not pencil_interval_possible(
                    case, layout, profile, ranks, degree=degree, zero=weights.index(0),
                    higher_ranks=True, open_parameter=True, points=((1, 1), (1, -1), (1, 2), (1, -2), (1, 3)),
                ):
                    continue
            ideal, compressed, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=4)
            if projected_obstruction(case, profile, substitutions, ideal) is not None:
                continue
            if schur_obstruction(layout, weights, substitutions, ideal) is not None:
                continue
            if degree == 2 and normalized_obstruction(case, profile, substitutions) is not None:
                continue
            if degree == 3 and name == "split quadratic" and (
                layout, profile, ranks
            ) in SPLIT_CUBIC_SCHUR_CHARTS | SPLIT_CUBIC_MINOR_CHARTS:
                base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=2)
                opened = square_schur_open(layout, weights, substitutions, base)
                if opened is not None and (layout, profile, ranks) in SPLIT_CUBIC_MINOR_CHARTS:
                    opened = schur_minor_open(layout, weights, substitutions, opened)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                ):
                    continue
            if degree == 3 and name == "split quadratic" and (
                layout, profile, ranks
            ) == SPLIT_CUBIC_RANK_CHART:
                entries, required = compressed[-1]
                assert required == 4
                if compressed_rank_obstructed(entries, required, ideal):
                    continue
            if degree == 3 and name == "split quadratic" and (
                layout, profile, ranks
            ) in SPLIT_CUBIC_RANK_FACTOR_CHARTS:
                a, b, c, d = s.symbols("n1_24 n2_23 n1_23 n2_24")
                opened = cubic_incidence_factor_open(*compressed[-3], ideal, a*b-c*d)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                ):
                    continue
            if degree == 3 and name == "split quadratic" and (
                layout, profile, ranks
            ) in SPLIT_CUBIC_COMBINED_CHARTS:
                opened = split_cubic_combined_open(
                    layout, weights, profile, substitutions, compressed, ideal,
                )
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                    compressed_derivatives=True,
                ):
                    continue
            if degree == 3 and (layout, profile, ranks) in eight_term_charts[name]:
                base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=8)
                opened = square_schur_open(layout, weights, substitutions, base)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                ):
                    continue
            if degree == 3 and (layout, profile, ranks) in derivative_charts[name]:
                opened = square_schur_open(layout, weights, substitutions, ideal)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                    compressed_derivatives=True,
                    schur_max_rank=7 if (layout, profile, ranks) == FIRST_CUBIC_SCHUR_CHART else 6,
                ):
                    continue
            if degree in (4, 5) and not pencil_open_possible(
                case, layout, weights, profile, substitutions, degree=degree,
            ):
                continue
            if degree == 4 and name == "split quadratic" and (
                layout, profile, ranks
            ) == SPLIT_QUARTIC_COLUMN_RANK_CHART and split_quartic_column_rank_obstructed(
                compressed, ideal,
            ):
                continue
            if degree == 4 and name == "split quadratic" and (
                layout, profile, ranks
            ) in SPLIT_QUARTIC_DERIVATIVE_CHARTS | {SPLIT_QUARTIC_SCHUR_CHART}:
                opened = square_schur_open(layout, weights, substitutions, ideal)
                zero_weight_schur = (layout, profile, ranks) == SPLIT_QUARTIC_SCHUR_CHART
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=4, base=opened,
                    compressed_derivatives=True, schur_max_rank=7 if zero_weight_schur else 6,
                    schur_weight=0 if zero_weight_schur else 1,
                ):
                    continue
            if degree == 4 and name != "split quadratic" and (
                layout, profile, ranks
            ) == FIRST_QUARTIC_COMPRESSED_PROJECTION_CHART:
                base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=6)
                opened = square_schur_open(layout, weights, substitutions, base)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=4, base=opened,
                    compress_projection=True,
                ):
                    continue
            if degree == 3 and name == "split quadratic" and (
                chart in SPLIT_CUBIC_COMPRESSED_PROJECTION_CHARTS
                or chart in SPLIT_CUBIC_JOINT_DERIVATIVE_CHARTS
            ):
                base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=6)
                opened = square_schur_open(layout, weights, substitutions, base)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                    compress_projection=True, compressed_derivatives=chart in SPLIT_CUBIC_JOINT_DERIVATIVE_CHARTS,
                ):
                    continue
            if degree == 3 and name == "split quadratic" and chart == SPLIT_CUBIC_FULL_DERIVATIVE_CHART:
                full = complete_compressed_ideal(compressed, ideal)
                opened = square_schur_open(layout, weights, substitutions, full)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=3, base=opened,
                    compress_projection=True, compressed_derivatives=True,
                ):
                    continue
            local_incidence = (
                name == "split quadratic" and (
                    degree == 3 and chart in SPLIT_CUBIC_LOCAL_INCIDENCE_CHARTS
                    or degree == 4 and chart in SPLIT_QUARTIC_LOCAL_INCIDENCE_CHARTS
                )
                or name != "split quadratic" and degree == 4 and chart in {FIRST_QUARTIC_LOCAL_INCIDENCE_CHART, FIRST_QUARTIC_LOCAL_DERIVATIVE_CHART}
            )
            if local_incidence or (
                name == "split quadratic" and degree == 4 and chart in SPLIT_QUARTIC_SIX_TERM_DERIVATIVE_CHARTS
            ):
                base = ideal
                if chart != FIRST_QUARTIC_LOCAL_DERIVATIVE_CHART:
                    base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=6)
                opened = square_schur_open(layout, weights, substitutions, base)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=degree, base=opened,
                    compressed_derivatives=True, local_incidence=local_incidence,
                ):
                    continue
            if degree == 4 and name != "split quadratic" and (
                layout, profile, ranks
            ) == FIRST_QUARTIC_SCHUR_CHART:
                opened = square_schur_open(layout, weights, substitutions, ideal, weight_only=-3)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=4, base=opened,
                ):
                    continue
            if degree == 4 and name != "split quadratic" and (
                layout, profile, ranks
            ) in FIRST_QUARTIC_FULL_CHARTS:
                full = complete_compressed_ideal(compressed, ideal)
                opened = (
                    full if name == "three roots"
                    else square_schur_open(layout, weights, substitutions, full)
                )
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=4, base=opened,
                ):
                    continue
            if degree == 4 and name == "split quadratic" and (
                layout, profile, ranks
            ) == SPLIT_QUARTIC_RANK_CHART:
                entries, required = compressed[-2]
                assert required == 4
                if compressed_rank_obstructed(entries, required, ideal):
                    continue
            if degree == 4 and name == "split quadratic" and (
                layout, profile, ranks
            ) in SPLIT_QUARTIC_CHARTS:
                opened = square_schur_open(layout, weights, substitutions, ideal)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=4, base=opened,
                ):
                    continue
            if degree == 4 and name == "split quadratic" and (
                layout, profile, ranks
            ) == SPLIT_QUARTIC_SIX_TERM_CHART:
                base, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=6)
                opened = square_schur_open(layout, weights, substitutions, base)
                if opened is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=4, base=opened,
                ):
                    continue
            if degree == 5 and not pencil_open_possible(
                case, layout, weights, profile, substitutions, degree=degree, max_terms=4,
            ):
                continue
            if degree == 5 and not pencil_open_possible(
                case, layout, weights, profile, substitutions, degree=degree, max_terms=None,
            ):
                continue
            if degree == 5 and name == "split quadratic" and (
                layout, profile, ranks
            ) == LAST_WEIGHT_FIVE_CHART and not last_weight_five_schur_possible(
                case, layout, weights, profile, substitutions,
            ):
                continue
            if (degree == 2 or localized) and not localized_projected_possible(
                case, layout, weights, profile, substitutions, ideal,
            ):
                continue
            if degree == 2:
                schur_open = square_schur_open(layout, weights, substitutions, ideal)
                if schur_open is None or not pencil_open_possible(
                    case, layout, weights, profile, substitutions, degree=2, base=schur_open,
                ):
                    continue
                if name == "split quadratic" and (
                    layout, profile, ranks
                ) == LAST_WEIGHT_TWO_CHART and not last_weight_two_possible(
                    case, layout, weights, profile, substitutions, schur_open,
                ):
                    continue
            ranks_left.append(ranks)
        if ranks_left:
            remaining[name, degree, layout, profile] = tuple(ranks_left)

    census(degrees=degrees, model_names=model_names, prepared_survivor=track)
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


def verify_localized_weight_three(model_names=None):
    for name, extension, weights in first_models():
        if model_names is not None and name not in model_names:
            continue
        cases = {}
        verified = 0
        for (layout, profile), ranks_to_check in additional_localized_exclusions(name).items():
            if layout not in cases:
                _, cases[layout] = prepare_case(*layout, extension, weights)
            case = cases[layout]
            charts = dict(connected_zero_weight_charts(*layout, weights.index(0), minimum_rank=2))
            for ranks in ranks_to_check:
                substitutions = charts[ranks]
                ideal, *_ = compressed_ideal(case[0], profile, substitutions, max_terms=4)
                assert not localized_projected_possible(
                    case, layout, weights, profile, substitutions, ideal,
                ), (name, layout, profile, ranks)
                verified += 1
        if name != "split quadratic":
            layout, profile, ranks = CUBIC_EVALUATION_CHART
            _, case = prepare_case(*layout, extension, weights)
            charts = dict(connected_zero_weight_charts(*layout, weights.index(0), minimum_rank=2))
            assert not pencil_open_possible(case, layout, weights, profile, charts[ranks], degree=3)
            verified += 1
        print(name, verified, "weight-three charts excluded", flush=True)


def check_empty_minor():
    polynomial_ring, _ = ring("x", QQ)

    def identity(value):
        return value

    assert list(block_minors({}, 0, polynomial_ring, identity)) == [polynomial_ring.one]
    projected = projected_coordinate_test({0: {}}, {0: 0}, polynomial_ring, identity)
    assert projected(0, 0, 0)
    assert projected(0, 0, 1)


EXPECTED_COVER = {
    "double root": {2: (0, 0, 0), 3: (0, 0, 0), 4: (0, 0, 0), 5: (0, 0, 0)},
    "three roots": {2: (0, 0, 0), 3: (0, 0, 0), 4: (0, 0, 0), 5: (0, 0, 0)},
    "split quadratic": {2: (0, 0, 0), 3: (0, 0, 0), 4: (0, 0, 0), 5: (0, 0, 0)},
}


if __name__ == "__main__":
    check_empty_minor()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--weight", choices=(2, 3, 4, 5), type=int, action="append")
    parser.add_argument("--model", choices=tuple(EXPECTED_COVER), action="append")
    parser.add_argument("--localized", action="store_true",
                        help="add determinant localization to the selected weights")
    parser.add_argument("--verify-localized-three", action="store_true",
                        help="verify the recorded weight-three localization exclusions")
    args = parser.parse_args()
    if args.verify_localized_three:
        verify_localized_weight_three(args.model)
        raise SystemExit(0)
    counts = check(degrees=args.weight, model_names=args.model, localized=args.localized)
    labels = ("layouts", "profiles", "charts")
    for name in args.model or EXPECTED_COVER:
        for degree in args.weight or (2, 3, 4, 5):
            actual = tuple(counts[name, degree, label] for label in labels)
            expected = EXPECTED_COVER[name][degree]
            assert all(value <= bound for value, bound in zip(actual, expected)), (name, degree, actual)
            if not args.localized:
                assert actual == expected, (name, degree, actual)
            print(name, degree, actual)
