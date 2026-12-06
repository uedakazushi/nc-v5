#!/usr/bin/env python3
"""Weighted rank covers for nodal-value nonzero crossing extensions."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import islice, permutations, product
from math import comb

import sympy as s
from sympy.polys.polyerrors import ExactQuotientFailed

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_vw_u_square_w_ideals import block_minors
from check_cross_vw_u_square_w import generic_decomposition, reflection_excludes_schur
from check_cross_vw_u_square_w_graded import graded_rank_cases, matching_bound, required_ranks
from check_cross_vw_u_w_square import candidates
from check_cross_vw_u_w_square_rank_strata import (
    compressed_extension_rows, generic_rank_test, remove_constant_pivots, second_pairings_possible,
)
from check_linear_kernel_incidence import K, U, V, W


def first_models():
    parameter = s.Symbol("lambda")
    yield "double root", s.Matrix([[0, 0], [0, 0], [W, W]]), (1, 0, 1)
    yield "three roots", s.Matrix([[0, -parameter*W], [0, 0], [W, (1+parameter)*W]]), (1, 0, 1)
    yield "split quadratic", s.Matrix([[0, 0], [-W, 0], [W, 0]]), (0, 1, 1)


def graded_first(extension, weights):
    quotient = s.Matrix([[U, W], [0, V]])
    matrix = K.row_join(extension).col_join(s.zeros(2, 3).row_join(quotient))
    first = [
        [(row, col, value) for (row, col), value in s.SparseMatrix(matrix.diff(arrow)).todok().items()]
        for arrow in (U, V, W)
    ]
    source, target = s.symbols("x:5"), s.symbols("y:5")
    equations = [
        target[row] - source[col] - weight
        for group, weight in zip(first, weights)
        for row, col, _ in group
    ]
    solution = s.solve([source[0], *equations], (*source, *target))
    return first, tuple(solution[i] for i in source), tuple(solution[i] for i in target)


def derivative_patterns(first, first_source, first_target, source, target, weights):
    """Unprojected derivative supports, grouped by direction and block pair."""
    first_pattern, second_pattern, extensions = defaultdict(list), defaultdict(list), defaultdict(list)
    extension_slots = {(1, 3, 1), (1, 3, 2), (0, 4, 0), (0, 4, 2), (2, 4, 2)}
    for arrow, weight in enumerate(weights):
        variables = s.symbols(f"n{arrow}_:25")
        for i, j in product(range(5), repeat=2):
            degree = first_target[i] - first_source[j] - weight
            direction = [
                (first_source[j] - source[c], first_target[i] - target[r], 5*i+r, 5*j+c, variables[5*r+c])
                for r, c in product(range(5), repeat=2) if target[r] - source[c] == weight
            ]
            first_pattern[degree].append(direction)
            if (i, j, arrow) in extension_slots:
                extensions[degree].append(direction)
        for r, c in product(range(5), repeat=2):
            degree = weight - target[r] + source[c]
            second_pattern[degree].append([
                (first_source[j] - source[c], first_target[i] - target[r], 5*i+r, 5*j+c, value)
                for i, j, value in first[arrow] if value != 0
            ])
    return first_pattern, second_pattern, extensions


def derivative_support_possible(
    pattern, required, kernel, cokernel, projected=None, projection_bound=None,
):
    for degree, rank in required.items():
        if rank <= 0:
            continue
        pieces = defaultdict(dict)
        entries = {}
        for column, direction in enumerate(pattern[degree]):
            for source, target, row, col, _ in direction:
                if (kernel.get(source, 0) and cokernel.get(target, 0)
                        and (projected is None or (projected(source, col, 1) and projected(target, row, 0)))):
                    key = ((row, col), column)
                    entries[key] = pieces[source, target][key] = 1
        if matching_bound(entries) < rank:
            return False
        upper = 0
        for (source, target), local in pieces.items():
            dimension = kernel[source]*cokernel[target]
            if projection_bound is not None:
                columns = frozenset(col for (_, col), _ in local)
                rows = frozenset(row for (row, _), _ in local)
                dimension = min(
                    dimension,
                    projection_bound(source, columns, 1)*projection_bound(target, rows, 0),
                )
            upper += min(matching_bound(local), dimension)
        if upper < rank:
            return False
    return True


def determinant_support(source, target, weights):
    arrows = defaultdict(list)
    for arrow, weight in enumerate(weights):
        entries = s.symbols(f"n{arrow}_:25")
        for row, col in product(range(5), repeat=2):
            if target[row] - source[col] == weight:
                arrows[row, col].append(entries[5*row+col])
    return [
        frozenset(term)
        for permutation in permutations(range(5))
        for term in product(*(arrows[row, col] for row, col in enumerate(permutation)))
    ]


def determinant_coefficients(source, target, weights):
    slots = defaultdict(list)
    for arrow, weight in enumerate(weights):
        entries = s.symbols(f"n{arrow}_:25")
        for row, col in product(range(5), repeat=2):
            if target[row] - source[col] == weight:
                slots[row, col].append((arrow, entries[5*row+col]))
    coefficients = defaultdict(list)
    for permutation in permutations(range(5)):
        sign = (-1)**sum(permutation[i] > permutation[j] for i in range(5) for j in range(i+1, 5))
        for term in product(*(slots[row, col] for row, col in enumerate(permutation))):
            arrows, values = zip(*term)
            coefficients[tuple(sorted(arrows))].append(sign*s.prod(values))
    return [s.Add(*terms) for terms in coefficients.values()]



def projected_coordinate_test(blocks, ranks, ring, reduce, *, compress=False):
    """Return the possible nonzero coordinate projections at prescribed ranks."""
    @lru_cache(None)
    def projected(degree, coordinate, side):
        entries = {key: value for key, value in blocks[degree].items()
                   if key[side] != coordinate}
        rank = ranks[degree]
        if matching_bound(entries) < rank:
            return False
        if rank <= 4:
            return next(block_minors(entries, rank, ring, reduce), None) is not None
        if compress:
            entries, rank = remove_constant_pivots(entries, rank, ring)
            if matching_bound(entries) < rank:
                return False
            if rank == 0:
                return True
            rows = len({i for i, _ in entries})
            cols = len({j for _, j in entries})
            if comb(rows, rank)*comb(cols, rank) <= 1000:
                return next(block_minors(entries, rank, ring, reduce), None) is not None
        return True

    return projected


def projected_dimension_bound(blocks, ranks, ring, reduce):
    """Bound the dimension of the projection to a set of coordinates."""
    @lru_cache(None)
    def bound(degree, coordinates, side):
        rank = ranks[degree]
        rest = {key: value for key, value in blocks[degree].items()
                if key[side] not in coordinates}
        upper = min(rank, matching_bound(rest))
        if upper <= rank-len(coordinates):
            return 0
        compressed, residual = remove_constant_pivots(rest, upper, ring)
        rows = len({i for i, _ in compressed})
        cols = len({j for _, j in compressed})
        if residual and comb(rows, residual)*comb(cols, residual) <= 400:
            if next(block_minors(compressed, residual, ring, reduce), None) is None:
                upper -= 1
        return max(0, len(coordinates)-rank+upper)

    return bound


def polynomial_filter(blocks, coefficients, columns, rows, *, extended=False, expanded=False, compressed=False):
    variables = sorted({symbol for entries in blocks.values() for value in entries.values()
                        for symbol in value.free_symbols}
                       | {symbol for value in coefficients for symbol in value.free_symbols}, key=str)
    ring, identity = normal_forms(groebner([], variables))

    minor_budget, term_budget, generator_budget = {
        (False, False): (None, 2, 12),
        (True, False): (128, 6, 36),
        (True, True): (256, 8, 72),
    }[extended, expanded]

    @lru_cache(None)
    def equations(degree, rank):
        entries = blocks[degree]
        if rank > (4 if extended else 3) or rank == matching_bound(entries):
            return ()
        return tuple({
            minor.as_expr() for minor in islice(
                block_minors(entries, rank+1, ring, identity), minor_budget,
            )
            if len(minor) <= term_budget
        })

    def test(profile, masks, patterns, requirements, kernel, cokernel):
        # A bounded subset suffices for exclusions and keeps elimination small.
        generators = {s.prod(mask) for mask in masks}
        candidates = {f for degree, rank in zip(blocks, profile) for f in equations(degree, rank)}
        generators.update(sorted(candidates, key=lambda f: (s.count_ops(f), str(f)))[:generator_budget])
        basis = groebner(generators, variables)
        reduced_ring, reduce = normal_forms(basis)
        reduce = lru_cache(maxsize=8192)(reduce)
        if not any(reduce(reduced_ring.from_expr(value)) for value in coefficients):
            return "polynomial determinant exclusions"
        for entries, rank in zip(blocks.values(), profile):
            if 0 < rank <= (4 if expanded else 2) and next(block_minors(entries, rank, reduced_ring, reduce), None) is None:
                return "polynomial rank exclusions"
        ranks = dict(zip(blocks, profile))
        reduced_blocks = {
            d: {key: value.as_expr() for key, entry in entries.items()
                if (value := reduce(reduced_ring.from_expr(entry)))}
            for d, entries in blocks.items()
        }

        projected = projected_coordinate_test(reduced_blocks, ranks, reduced_ring, reduce)

        if not all(derivative_support_possible(pattern, required, kernel, cokernel, projected)
                   for pattern, required in zip(patterns, requirements)):
            return "polynomial projected derivative exclusions"
        indices = {degree: index for index, degree in enumerate(blocks)}
        variations = [
            (rank, [
                [(indices[src], col, indices[dst], row, reduced_ring.from_expr(value))
                 for src, dst, row, col, value in direction
                 if kernel[src] and cokernel[dst]
                 and projected(src, col, 1) and projected(dst, row, 0)]
                for direction in patterns[2][degree]
            ])
            for degree, rank in requirements[2].items() if rank > 0
        ]
        try:
            result = second_pairings_possible(
                tuple(reduced_blocks.values()), profile, variations, columns, rows, reduced_ring, reduce,
                compress=False, cofactor_budget=180, max_cofactor_rank=4,
            )
        except ExactQuotientFailed:
            return None
        if result is False:
            return "extension cofactor exclusions"
        if compressed:
            evaluate = compressed_extension_rows(
                tuple(reduced_blocks.values()), profile, columns, rows, reduced_ring, reduce,
            )
            for pattern, required in zip(patterns, requirements):
                for degree, rank in sorted(required.items(), key=lambda item: item[1]):
                    if not 0 < rank <= 12:
                        continue
                    directions = [
                        [(indices[src], col, indices[dst], row, value)
                         for src, dst, row, col, value in direction if kernel[src] and cokernel[dst]]
                        for direction in pattern[degree]
                    ]
                    try:
                        evaluations = list(islice(evaluate(directions), 65))
                        if len(evaluations) <= 64 and all(row is not None for row in evaluations):
                            if generic_rank_test(iter(evaluations), rank, reduced_ring, compress=True) is False:
                                return "normalized compressed derivative exclusions"
                    except ExactQuotientFailed:
                        continue
        return None

    return test


def forbidden_monomials(blocks, profiles, parameter):
    variables = sorted({symbol for entries in blocks.values() for value in entries.values()
                        for symbol in value.free_symbols}, key=str)
    ring, identity = normal_forms(groebner([], variables))
    parameter_index = variables.index(parameter) if parameter in variables else None
    forbidden = {}
    for index, (degree, entries) in enumerate(blocks.items()):
        bound = matching_bound(entries)
        for rank in {profile[index] for profile in profiles}:
            masks = set()
            if rank < bound and rank <= 3:
                for minor in block_minors(entries, rank+1, ring, identity):
                    terms = minor.to_dict()
                    if parameter_index is None:
                        if len(terms) == 1:
                            powers = next(iter(terms))
                            masks.add(frozenset(v for v, power in zip(variables, powers) if power))
                        continue
                    supports = {powers[:parameter_index]+powers[parameter_index+1:] for powers in terms}
                    if len(supports) != 1:
                        continue
                    coefficient = s.Poly(sum(value*parameter**powers[parameter_index]
                                             for powers, value in terms.items()), parameter)
                    if any(factor.as_expr() not in (parameter, parameter-1)
                           for factor, _ in coefficient.factor_list()[1]):
                        continue
                    powers = next(iter(supports))
                    symbols = variables[:parameter_index]+variables[parameter_index+1:]
                    masks.add(frozenset(v for v, power in zip(symbols, powers) if power))
            forbidden[degree, rank] = masks
    return forbidden


def census(*, degrees=None, model_names=None, survivor=None, prepared_survivor=None):
    layouts = []
    prefilter = Counter()
    for source, target, dims, edges, degree, _ in candidates():
        if reflection_excludes_schur(dims, edges):
            prefilter["reflection"] += 1
            continue
        if generic_decomposition(dims, edges):
            prefilter["decomposition"] += 1
            continue
        split = len(source)
        x = tuple(a for a, n in zip(source, dims[:split]) for _ in range(n))
        y = tuple(a for a, n in zip(target, dims[split:]) for _ in range(n))
        layouts.append((x, y, degree))
    assert len(layouts) == 126 and prefilter == {"reflection": 3, "decomposition": 8}

    result = {}
    for name, extension, weights in first_models():
        if model_names is not None and name not in model_names:
            continue
        first, first_source, first_target = graded_first(extension, weights)
        statuses, surviving, ranks = Counter(), Counter(), Counter()
        for x, y, degree in layouts:
            if degrees is not None and degree not in degrees:
                continue
            status, blocks, profiles = graded_rank_cases(
                x, y, first, first_source=first_source, first_target=first_target,
                arrow_weights=weights, symbolic_bounds=False,
            )
            statuses[status] += 1
            if not profiles:
                continue
            patterns = derivative_patterns(first, first_source, first_target, x, y, weights)
            req1 = required_ranks(first_source, first_target, weights)
            req_extension = {d: len(directions) for d, directions in patterns[2].items()}
            req2 = {-d: n for d, n in required_ranks(x, y, weights).items()}
            source_sizes = Counter(a - b for a, b in product(first_source, x))
            target_sizes = Counter(a - b for a, b in product(first_target, y))
            support = determinant_support(x, y, weights)
            forbidden = forbidden_monomials(blocks, profiles, s.Symbol("lambda"))
            @lru_cache(None)
            def deleted_bound(degree, coordinate, side):
                entries = blocks[degree]
                return matching_bound({key: value for key, value in entries.items()
                                       if key[side] != coordinate})

            columns = tuple([5*i+j for i, j in product(range(5), repeat=2) if first_source[i]-x[j] == d]
                            for d in blocks)
            rows = tuple([5*i+j for i, j in product(range(5), repeat=2) if first_target[i]-y[j] == d]
                         for d in blocks)
            coefficients = determinant_coefficients(x, y, weights)
            requirements = req1, req2, req_extension
            case = blocks, coefficients, patterns, columns, rows, requirements
            test_polynomial = polynomial_filter(blocks, coefficients, columns, rows)
            test_extended = polynomial_filter(blocks, coefficients, columns, rows, extended=True)
            test_expanded = polynomial_filter(blocks, coefficients, columns, rows, extended=True, expanded=True)
            accepted = 0
            for profile in profiles:
                masks = set().union(*(forbidden[d, k] for d, k in zip(blocks, profile)))
                if not any(not any(mask <= term for mask in masks) for term in support):
                    statuses["determinant support exclusions"] += 1
                    continue
                kernel = {d: source_sizes[d] - k for d, k in zip(blocks, profile)}
                cokernel = {d: target_sizes[d] - k for d, k in zip(blocks, profile)}
                if not all(derivative_support_possible(pattern, required, kernel, cokernel)
                           for pattern, required in zip(patterns, requirements)):
                    statuses["derivative support exclusions"] += 1
                    continue
                by_degree = dict(zip(blocks, profile))

                def projected(degree, coordinate, side):
                    return by_degree[degree] <= deleted_bound(degree, coordinate, side)

                if not all(derivative_support_possible(pattern, required, kernel, cokernel, projected)
                           for pattern, required in zip(patterns, requirements)):
                    statuses["projected derivative exclusions"] += 1
                    continue
                obstruction = test_polynomial(profile, masks, patterns, requirements, kernel, cokernel)
                if obstruction:
                    statuses[obstruction] += 1
                    continue
                obstruction = test_extended(profile, masks, patterns, requirements, kernel, cokernel)
                if obstruction:
                    statuses[f"extended {obstruction}"] += 1
                    continue
                obstruction = test_expanded(profile, masks, patterns, requirements, kernel, cokernel)
                if obstruction:
                    statuses[f"expanded {obstruction}"] += 1
                    continue
                if survivor is not None:
                    survivor(name, x, y, degree, profile)
                if prepared_survivor is not None:
                    prepared_survivor(name, x, y, degree, profile, case)
                accepted += 1
            if accepted:
                surviving[degree] += 1
                ranks[degree] += accepted
        result[name] = (statuses, surviving, ranks)
        print(name, "weights", first_source, first_target, flush=True)
        print("status", dict(statuses), "layouts", dict(surviving), "profiles", dict(ranks), flush=True)
    return result


if __name__ == "__main__":
    result = census()
    expected = {
        "double root": ({2: 4, 3: 11, 4: 16, 5: 3}, {2: 5, 3: 47, 4: 61, 5: 6}),
        "three roots": ({2: 4, 3: 11, 4: 16, 5: 3}, {2: 5, 3: 47, 4: 61, 5: 7}),
        "split quadratic": ({2: 4, 3: 11, 4: 16, 5: 5}, {2: 6, 3: 66, 4: 62, 5: 15}),
    }
    assert {name: counts[1:] for name, counts in result.items()} == expected
