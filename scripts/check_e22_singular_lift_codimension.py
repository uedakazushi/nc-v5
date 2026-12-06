"""Codimension bounds on the linear interval slices of the E22 lift."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, islice, product

import sympy as s

from check_e21_rank_chart_codimension import leading_support
from check_e22_singular_lift_chains import lift_space, projected_profiles
from check_e22_singular_profiles import FIRST_SOURCE, FIRST_TARGET
from check_e22_singular_rank_charts import determinant_coefficients


@lru_cache(maxsize=8192)
def has_hitting_set(supports, budget):
    if not supports:
        return True
    if budget == 0:
        return False
    shortest = min(supports, key=len)
    return any(has_hitting_set(frozenset(edge for edge in supports if i not in edge), budget-1)
               for i in shortest)


def blocks(weights, coefficients):
    a, b = weights
    u, v, w = coefficients
    z = s.zeros(5)
    phi = s.BlockMatrix([[-v, u, z, z, z], [-w, z, z, u, z], [z, z, -w, z, u],
                         [z, z, z, -w, v], [-w, -w, v, v, z]]).as_explicit()
    for grade in range(-2, 1+max((*a, *b))):
        cols = [5*c+i for c, i in product(range(5), repeat=2) if a[i]-FIRST_SOURCE[c] == grade]
        rows = [5*r+k for r, k in product(range(5), repeat=2) if b[k]-FIRST_TARGET[r] == grade]
        yield phi.extract(rows, cols)


@lru_cache(maxsize=2048)
def minor_supports(matrix, size, variables):
    """Bounded exact minors, ordered by the sparsity of their submatrices."""
    if size > min(matrix.shape):
        return frozenset()
    selections = []
    for rows, cols in product(combinations(range(matrix.rows), size),
                              combinations(range(matrix.cols), size)):
        submatrix = matrix.extract(rows, cols)
        weight = sum(bool(value) for value in submatrix)
        if weight >= size and all(any(submatrix.row(i)) and any(submatrix.col(i)) for i in range(size)):
            selections.append((weight, rows, cols))
    supports = set()
    for _, rows, cols in islice(sorted(selections), 64):
        poly = s.Poly(matrix.extract(rows, cols).det(method="domain-ge"), *variables)
        if not poly.is_zero:
            supports.add(leading_support(poly))
    return frozenset(supports)


def obstruction(profile, w, y, x, spare):
    source, target, incidence = profile
    a, b, coefficients, variables = lift_space(y, x)
    supports = set()
    for i, required in enumerate(w):
        rows = [j for j, k in enumerate(b) if k == i+1]
        cols = [j for j, k in enumerate(a) if k == i]
        bridge = coefficients[2].extract(rows, cols)
        if bridge.rank() < required:
            return "bridge rank"
        supports.update(minor_supports(bridge.as_immutable(), required+1, variables))
    if not has_hitting_set(frozenset(supports), spare):
        return "bridge minors"
    for expr in determinant_coefficients(coefficients, source, target):
        poly = s.Poly(expr, *variables)
        if not poly.is_zero:
            supports.add(leading_support(poly))
    if not has_hitting_set(frozenset(supports), spare):
        return "determinant"
    for block, required in sorted(zip(blocks((a, b), coefficients), incidence), key=lambda pair: pair[1]):
        supports.update(minor_supports(block.as_immutable(), required+1, variables))
        if not has_hitting_set(frozenset(supports), spare):
            return "incidence minors"
    return "remaining"


def codimension_profiles():
    counts, remaining = Counter(), {}
    for profile, ranks in projected_profiles()[1].items():
        width = len(profile[0])
        for w, types in ranks.items():
            for y, x, spare in sorted(types):
                reason = obstruction(profile, w, y, x, spare)
                counts[width, reason] += 1
                if reason == "remaining":
                    remaining.setdefault(profile, []).append((w, y, x, spare))
    return counts, remaining


if __name__ == "__main__":
    counts, remaining = codimension_profiles()
    assert counts == {
        (3, "bridge minors"): 4, (3, "bridge rank"): 137, (3, "incidence minors"): 69,
        (3, "remaining"): 75,
        (4, "bridge rank"): 197, (4, "incidence minors"): 12, (4, "remaining"): 37,
    }, counts
    representatives = Counter(len(a) for a, _, _ in remaining)
    assert representatives == {3: 26, 4: 13}, representatives
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
