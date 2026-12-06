"""Universal Schur obstructions on the lower-weight coincident-basepoint lift slices."""

from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_coincident_basepoint_five_weights import commuting_lift
from check_coincident_basepoint_lower_weights import lower_profiles
from check_e22_singular_lift_chains import chain_matrix, lift_space
from check_e22_singular_lift_endomorphisms import endomorphisms


@lru_cache(maxsize=None)
def obstruction(y, x):
    a, b, (u, _, bridge), _ = lift_space(y, x)
    _, first_x = chain_matrix(x)
    _, first_y = chain_matrix(y)
    for degree in range(1, max(a+b)+1):
        if not (first_x**degree).is_zero_matrix or not (first_y**degree).is_zero_matrix:
            if (bridge*first_y**(degree-1)).is_zero_matrix:
                return "power"

    xc, _ = commuting_lift(x, "x")
    yc, _ = commuting_lift(y, "y")
    coefficients = (u, bridge, xc*u-u*yc)
    variables = sorted(set().union(*(m.free_symbols for m in coefficients)), key=str)
    values = {v: (11*i+7)**3 % 107 + 1 for i, v in enumerate(variables)}
    low, high = min(a+b), max(a+b)
    for shift in sorted(range(low-high, high-low+1), key=abs, reverse=True):
        source = endomorphisms(y, shift)
        target = endomorphisms(x, shift)
        columns = [tuple(-n*f for n in coefficients) for f in source]
        columns.extend(tuple(g*n for n in coefficients) for g in target)
        required = len(columns)-int(shift == 0)
        if required <= 0:
            continue
        matrix = s.Matrix(75, len(columns), lambda i, j: columns[j][i//25][i % 25])
        if DomainMatrix.from_Matrix(matrix.xreplace(values)).rank() == required:
            continue
        # The coefficient rows detect constant endomorphisms of the entire family.
        coefficient_rows = {}
        for (i, j), entry in matrix.todok().items():
            for monomial, coefficient in s.Poly(entry, *variables).terms():
                coefficient_rows.setdefault((i, monomial), [0]*matrix.cols)[j] = coefficient
        stack = s.Matrix(list(coefficient_rows.values())) if coefficient_rows else s.zeros(0, matrix.cols)
        if DomainMatrix.from_Matrix(stack).rank() < required:
            return "constant"
        if DomainMatrix.from_Matrix(matrix).rank() < required:
            return "generic"
    return "remaining"


def schur_profiles():
    counts, remaining = Counter(), {}
    for (kind, profile), chains in lower_profiles()[1].items():
        width = len(profile[0])
        for y, x, spare, ranks in chains:
            outcome = obstruction(y, x)
            counts[kind, width, outcome] += 1
            if outcome == "remaining":
                remaining.setdefault((kind, profile), []).append((y, x, spare, ranks))
    return counts, remaining


if __name__ == "__main__":
    counts, remaining = schur_profiles()
    assert counts == {
        (0, 3, "generic"): 4, (0, 3, "remaining"): 16,
        (0, 4, "constant"): 12, (0, 4, "generic"): 24, (0, 4, "remaining"): 34,
        (1, 3, "generic"): 8, (1, 3, "remaining"): 17,
        (1, 4, "constant"): 14, (1, 4, "generic"): 29, (1, 4, "remaining"): 42,
        (2, 3, "generic"): 4, (2, 3, "remaining"): 16,
        (2, 4, "constant"): 8, (2, 4, "generic"): 18, (2, 4, "remaining"): 34,
    }, counts
    profiles = Counter((kind, len(a)) for kind, (a, _, _) in remaining)
    assert profiles == {(0, 3): 11, (0, 4): 11, (1, 3): 11, (1, 4): 14,
                        (2, 3): 11, (2, 4): 11}, profiles
    print(dict(sorted(counts.items())))
    print(dict(sorted(profiles.items())))
