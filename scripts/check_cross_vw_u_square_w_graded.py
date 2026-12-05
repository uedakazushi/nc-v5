#!/usr/bin/env python3
"""Weightwise rank obstructions for the (vw, u^2 w) torus case."""

from collections import Counter
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_cross_vw_u_square_w import (
    candidates, first_coefficients, generic_decomposition, reflection_excludes_schur,
)

FIRST_SOURCE = (1, 2, 0, 1, 2)
FIRST_TARGET = (2, 1, 3, 2, 4)
ARROW_WEIGHTS = (1, 2, 0)


def required_ranks(source, target, arrow_weights=ARROW_WEIGHTS):
    """Ranks forced by rigidity modulo infinitesimal changes of bases."""
    variation = Counter(b - a - h for a, b, h in product(source, target, arrow_weights))
    gauge = Counter(b - a for side in (source, target) for a, b in product(side, repeat=2))
    return {degree: variation[degree] - gauge[degree] + (degree == 0)
            for degree in variation.keys() | gauge.keys()}


def rank_distributions(bounds, total):
    """Enumerate all block ranks below the bounds having a prescribed sum."""
    if not bounds:
        if total == 0:
            yield ()
        return
    for rank in range(max(0, total - sum(bounds[1:])), min(bounds[0], total) + 1):
        for tail in rank_distributions(bounds[1:], total - rank):
            yield (rank, *tail)


def matching_bound(entries):
    """Bound rank by a maximum matching of the nonzero entry pattern."""
    neighbors = {}
    for row, col in entries:
        neighbors.setdefault(row, []).append(col)
    assigned = {}

    def augment(row, seen):
        for col in neighbors[row]:
            if col in seen:
                continue
            seen.add(col)
            if col not in assigned or augment(assigned[col], seen):
                assigned[col] = row
                return True
        return False

    return sum(augment(row, set()) for row in neighbors)


def generic_block_rank(entries):
    rows = {row: i for i, row in enumerate(sorted({row for row, _ in entries}))}
    cols = {col: i for i, col in enumerate(sorted({col for _, col in entries}))}
    matrix = s.SparseMatrix(len(rows), len(cols), {
        (rows[row], cols[col]): value for (row, col), value in entries.items()
    })
    return len(DomainMatrix.from_Matrix(matrix).to_sparse().rref(method="FF")[1])


def graded_rank_cases(source, target, first, *, first_source=FIRST_SOURCE,
                      first_target=FIRST_TARGET, arrow_weights=ARROW_WEIGHTS,
                      symbolic_bounds=True):
    first_ranks = required_ranks(first_source, first_target, arrow_weights)
    second_ranks = required_ranks(source, target, arrow_weights)
    if min(second_ranks.values()) < 0:
        return "graded Schur exclusion", {}, []
    second_ranks = {-degree: rank for degree, rank in second_ranks.items()}
    required = {degree: max(first_ranks.get(degree, 0), second_ranks.get(degree, 0))
                for degree in first_ranks.keys() | second_ranks.keys()}

    source_sizes = Counter(a - b for a, b in product(first_source, source))
    target_sizes = Counter(a - b for a, b in product(first_target, target))
    degrees = sorted(source_sizes.keys() | target_sizes.keys())
    blocks = {degree: {} for degree in degrees}
    separate_arrows = len(set(arrow_weights)) < len(arrow_weights)
    for arrow, (weight, coefficients) in enumerate(zip(arrow_weights, first)):
        prefix = f"n{arrow}_" if separate_arrows else "n"
        variables = s.Matrix(5, 5, s.symbols(f"{prefix}:25"))
        for i, j, value in coefficients:
            assert first_target[i] - first_source[j] == weight
            for r, c in product(range(5), repeat=2):
                if target[r] - source[c] == weight:
                    entries = blocks[first_target[i] - target[r]]
                    index = (5*i+r, 5*j+c)
                    entries[index] = entries.get(index, 0) + value*variables[r, c]
    def possible_ranks(bounds):
        for ranks in rank_distributions(bounds, 18):
            kernel = {d: source_sizes[d] - rank for d, rank in zip(degrees, ranks)}
            cokernel = {d: target_sizes[d] - rank for d, rank in zip(degrees, ranks)}
            if all(sum(n*cokernel.get(a + degree, 0) for a, n in kernel.items()) >= rank
                   for degree, rank in required.items()):
                yield ranks

    bounds = tuple(matching_bound(blocks[degree]) for degree in degrees)
    if sum(bounds) < 18:
        return "incidence exclusion", {}, []
    if next(possible_ranks(bounds), None) is None:
        return "graded rigidity exclusion", {}, []
    if symbolic_bounds:
        bounds = tuple(generic_block_rank(blocks[degree]) for degree in degrees)
    ranks = list(possible_ranks(bounds))
    if not ranks:
        return "symbolic graded exclusion", {}, []
    return "remaining", blocks, ranks


def obstruction(source, target, first):
    return graded_rank_cases(source, target, first)[0]


def main():
    first = first_coefficients()
    counts = Counter()
    for x, y, dims, edges, _, euler in candidates():
        if euler == 1 or reflection_excludes_schur(dims, edges) or generic_decomposition(dims, edges):
            continue
        source = tuple(a for a, n in zip(x, dims[:len(x)]) for _ in range(n))
        target = tuple(a for a, n in zip(y, dims[len(x):]) for _ in range(n))
        counts[euler, obstruction(source, target, first)] += 1
    assert counts == {
        (-3, "remaining"): 11,
        (-2, "graded Schur exclusion"): 6,
        (-2, "graded rigidity exclusion"): 23,
        (-2, "remaining"): 25,
        (-1, "graded Schur exclusion"): 36,
        (-1, "graded rigidity exclusion"): 67,
        (-1, "remaining"): 63,
        (0, "graded Schur exclusion"): 124,
        (0, "graded rigidity exclusion"): 157,
        (0, "incidence exclusion"): 2,
        (0, "symbolic graded exclusion"): 3,
        (0, "remaining"): 80,
    }, counts
    for (euler, status), count in sorted(counts.items()):
        print(euler, status, count, flush=True)


if __name__ == "__main__":
    main()
