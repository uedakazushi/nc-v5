"""Exact E22 rank-chart tests for five occupied weights."""

from collections import Counter
from itertools import combinations, islice, product

import sympy as s

from check_e21_rank_chart_codimension import leading_support, monomial_height
from check_e22_singular_pencil_ranks import admissible_ranks
from check_e22_singular_profiles import (
    FIRST_SOURCE, FIRST_TARGET, surviving_profiles, transpose_profile,
)


def coefficient_chart(source, target, uv_ranks, w_ranks):
    coefficients = [s.zeros(5) for _ in range(3)]
    pivots = []
    for arrow, degree, ranks in (
        (0, 0, [p[0] for p in uv_ranks]),
        (1, 0, [p[1] for p in uv_ranks]),
        (2, 1, w_ranks),
    ):
        for i, rank in enumerate(ranks):
            if not rank:
                continue
            k = i+degree
            left = s.eye(rank).col_join(s.Matrix(
                target[k]-rank, rank, lambda j, r: s.Symbol(f"l_{arrow}_{i}_{j}_{r}"),
            ))
            right = s.Matrix(rank, source[i], lambda r, c: s.Symbol(f"r_{arrow}_{i}_{r}_{c}"))
            row, col = sum(target[:k]), sum(source[:i])
            coefficients[arrow][row:row+target[k], col:col+source[i]] = left*right
            pivots.append(right[:, :rank].det())
    return coefficients, pivots


def minors(matrix, rank):
    for rows, cols in product(combinations(range(matrix.rows), rank+1),
                              combinations(range(matrix.cols), rank+1)):
        yield matrix.extract(rows, cols).det(method="domain-ge")


def incidence_minors(coefficients, source_weights, target_weights, incidence):
    u, v, w = s.symbols("u v w")
    first = s.Matrix([[-v, u, 0, 0, 0], [-w, 0, 0, u, 0], [0, 0, -w, 0, u],
                      [0, 0, 0, -w, v], [-w, -w, v, v, 0]])
    tensor = sum((s.kronecker_product(first.diff(z), c)
                  for z, c in zip((u, v, w), coefficients)), s.zeros(25))
    for grade, rank in zip(range(-2, len(incidence)-2), incidence):
        cols = [5*c+i for c, i in product(range(5), repeat=2)
                if source_weights[i]-FIRST_SOURCE[c] == grade]
        rows = [5*r+k for r, k in product(range(5), repeat=2)
                if target_weights[k]-FIRST_TARGET[r] == grade]
        yield from minors(tensor.extract(rows, cols), rank)


def determinant_coefficients(coefficients, source, target):
    if source == target:
        t = s.Symbol("t")
        determinant = (coefficients[0]+t*coefficients[1]).det(method="domain-ge")
        yield from s.Poly(determinant, t).all_coeffs()


def lift_minors(coefficients, source_weights, target_weights):
    source_moves = [(i, j) for i, j in product(range(5), repeat=2)
                    if source_weights[i]-source_weights[j] == 1]
    target_moves = [(i, j) for i, j in product(range(5), repeat=2)
                    if target_weights[i]-target_weights[j] == 1]
    rows = []
    for degree, coeff in zip((0, 0, 1), coefficients):
        for k, l in product(range(5), repeat=2):
            if target_weights[k]-source_weights[l] != degree+1:
                continue
            rows.append(
                [-coeff[k, i] if j == l else 0 for i, j in source_moves]
                + [coeff[j, l] if i == k else 0 for i, j in target_moves]
                + [coefficients[2][k, l] if degree == 0 else 0]
            )
    if rows:
        yield from islice(minors(s.Matrix(rows), len(source_moves)+len(target_moves)), 96)


def codimension_result(source, target, incidence, uv_ranks, w_ranks):
    coefficients, pivots = coefficient_chart(source, target, uv_ranks, w_ranks)
    parameters = sorted(set().union(*(c.free_symbols for c in coefficients)), key=str)
    units = [s.Poly(pivot, *parameters) for pivot in pivots]
    spare = len(parameters)-sum(n*n for n in (*source, *target))+1
    weights = tuple([i for i, n in enumerate(dims) for _ in range(n)]
                    for dims in (source, target))
    equations, supports = set(), set()
    tests = (
        ("incidence", incidence_minors(coefficients, *weights, incidence)),
        ("determinant", determinant_coefficients(coefficients, source, target)),
        ("lift", lift_minors(coefficients, *weights)),
    )
    for name, expressions in tests:
        for expression in expressions:
            poly = s.Poly(expression, *parameters)
            if poly.is_zero:
                continue
            for unit in units:
                while poly.total_degree() >= unit.total_degree() and poly.rem(unit).is_zero:
                    poly = poly.exquo(unit)
            if poly.total_degree() == 0:
                return name
            poly = poly.monic()
            equations.add(poly.as_expr())
            supports.add(leading_support(poly))
            if monomial_height(frozenset(supports)) > spare:
                return name
    if equations:
        basis = s.groebner(sorted(equations, key=str), *parameters, order="grevlex", method="f5b")
        supports = frozenset(leading_support(poly) for poly in basis.polys)
        if frozenset() in supports or monomial_height(supports) > spare:
            return "basis"
    return "remaining"


def ranked_profiles(widths):
    for profile in sorted(surviving_profiles()):
        if len(profile[0]) not in widths or profile > transpose_profile(profile):
            continue
        assignments = {(tuple(p[:2] for p in pencils), w)
                       for pencils, w in admissible_ranks(*profile)}
        if assignments:
            yield profile, assignments


def connected_counts():
    counts = Counter()
    for (source, _, _), assignments in ranked_profiles((2, 3, 4, 5)):
        if any(all(w) for _, w in assignments):
            counts[len(source)] += 1
    return counts


def chart_counts(widths):
    counts, survivors = Counter(), set()
    for profile, assignments in ranked_profiles(widths):
        width = len(profile[0])
        for uv_ranks, w_ranks in sorted(assignments):
            result = codimension_result(*profile, uv_ranks, w_ranks)
            if result == "remaining" and 0 in w_ranks:
                result = "disconnected"
            counts[width, result] += 1
            if result == "remaining":
                survivors.add(profile)
    return counts, survivors


if __name__ == "__main__":
    connected = connected_counts()
    assert connected == {2: 6, 3: 69, 4: 69, 5: 1}, connected
    print(dict(sorted(connected.items())))
    counts, survivors = chart_counts((5,))
    assert counts == {(5, "incidence"): 109, (5, "basis"): 4, (5, "disconnected"): 3}, counts
    assert not survivors, survivors
    print(dict(sorted(counts.items())))
