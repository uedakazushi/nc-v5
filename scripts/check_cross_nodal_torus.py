#!/usr/bin/env python3
"""Weighted rank covers for nodal-value nonzero crossing extensions."""

from collections import Counter, defaultdict
from itertools import product

import sympy as s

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
            accepted = 0
            for profile in profiles:
                kernel = {d: source_sizes[d] - k for d, k in zip(blocks, profile)}
                cokernel = {d: target_sizes[d] - k for d, k in zip(blocks, profile)}
                if all(derivative_support_possible(pattern, required, kernel, cokernel)
                       for pattern, required in zip(patterns, (req1, req2))):
                    accepted += 1
            statuses["derivative support exclusions"] += len(profiles) - accepted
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
         "derivative support exclusions": 13},
        {2: 4, 3: 16, 4: 16, 5: 5},
        {2: 8, 3: 74, 4: 92, 5: 19},
    )
    assert result["double root"] == result["three roots"] == common
    assert result["split quadratic"] == (
        {"graded rigidity exclusion": 48, "graded Schur exclusion": 20, "remaining": 58,
         "derivative support exclusions": 0},
        {2: 7, 3: 22, 4: 23, 5: 6},
        {2: 19, 3: 145, 4: 179, 5: 45},
    )
