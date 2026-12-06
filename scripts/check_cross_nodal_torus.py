#!/usr/bin/env python3
"""Weighted rank covers for nodal-value nonzero crossing extensions."""

from collections import Counter, defaultdict
from itertools import permutations, product

import sympy as s

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_vw_u_square_w_ideals import block_minors
from check_cross_vw_u_square_w import generic_decomposition, reflection_excludes_schur
from check_cross_vw_u_square_w_graded import graded_rank_cases, matching_bound, required_ranks
from check_cross_vw_u_w_square import candidates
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
    first_pattern, second_pattern = defaultdict(list), defaultdict(list)
    for arrow, weight in enumerate(weights):
        for i, j in product(range(5), repeat=2):
            degree = first_target[i] - first_source[j] - weight
            first_pattern[degree].append([
                (first_source[j] - source[c], first_target[i] - target[r], 5*i+r, 5*j+c)
                for r, c in product(range(5), repeat=2) if target[r] - source[c] == weight
            ])
        for r, c in product(range(5), repeat=2):
            degree = weight - target[r] + source[c]
            second_pattern[degree].append([
                (first_source[j] - source[c], first_target[i] - target[r], 5*i+r, 5*j+c)
                for i, j, value in first[arrow] if value != 0
            ])
    return first_pattern, second_pattern


def derivative_support_possible(pattern, required, kernel, cokernel):
    for degree, rank in required.items():
        if rank <= 0:
            continue
        pieces = defaultdict(dict)
        entries = {}
        for column, direction in enumerate(pattern[degree]):
            for source, target, row, col in direction:
                if kernel.get(source, 0) and cokernel.get(target, 0):
                    key = ((row, col), column)
                    entries[key] = pieces[source, target][key] = 1
        if matching_bound(entries) < rank:
            return False
        if sum(
            min(matching_bound(local), kernel[source]*cokernel[target])
            for (source, target), local in pieces.items()
        ) < rank:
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


def census():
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
        first, first_source, first_target = graded_first(extension, weights)
        statuses, surviving, ranks = Counter(), Counter(), Counter()
        for x, y, degree in layouts:
            status, blocks, profiles = graded_rank_cases(
                x, y, first, first_source=first_source, first_target=first_target,
                arrow_weights=weights, symbolic_bounds=False,
            )
            statuses[status] += 1
            if not profiles:
                continue
            patterns = derivative_patterns(first, first_source, first_target, x, y, weights)
            req1 = required_ranks(first_source, first_target, weights)
            req2 = {-d: n for d, n in required_ranks(x, y, weights).items()}
            source_sizes = Counter(a - b for a, b in product(first_source, x))
            target_sizes = Counter(a - b for a, b in product(first_target, y))
            support = determinant_support(x, y, weights)
            forbidden = forbidden_monomials(blocks, profiles, s.Symbol("lambda"))
            accepted = 0
            for profile in profiles:
                masks = set().union(*(forbidden[d, k] for d, k in zip(blocks, profile)))
                if not any(not any(mask <= term for mask in masks) for term in support):
                    statuses["determinant support exclusions"] += 1
                    continue
                kernel = {d: source_sizes[d] - k for d, k in zip(blocks, profile)}
                cokernel = {d: target_sizes[d] - k for d, k in zip(blocks, profile)}
                if not all(derivative_support_possible(pattern, required, kernel, cokernel)
                           for pattern, required in zip(patterns, (req1, req2))):
                    statuses["derivative support exclusions"] += 1
                    continue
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
    common = (
        {"graded rigidity exclusion": 63, "graded Schur exclusion": 20, "remaining": 43,
         "derivative support exclusions": 3, "determinant support exclusions": 59},
        {2: 4, 3: 16, 4: 16, 5: 3},
        {2: 6, 3: 59, 4: 70, 5: 9},
    )
    assert result["double root"] == result["three roots"] == common
    assert result["split quadratic"] == (
        {"graded rigidity exclusion": 48, "graded Schur exclusion": 20, "remaining": 58,
         "determinant support exclusions": 110},
        {2: 7, 3: 22, 4: 23, 5: 6},
        {2: 15, 3: 123, 4: 117, 5: 23},
    )
