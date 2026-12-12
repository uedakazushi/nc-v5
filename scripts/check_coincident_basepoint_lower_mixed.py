"""Schur obstructions after the mixed second-action equation on interval slices."""

from collections import Counter
from functools import lru_cache

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_coincident_basepoint_five_weights import commuting_lift
from check_coincident_basepoint_lower_schur import schur_profiles
from check_e22_singular_lift_chains import chain_matrix, lift_space
from check_e22_singular_lift_endomorphisms import endomorphisms


@lru_cache(maxsize=None)
def mixed_coefficients(y, x):
    a, b, (u, _, bridge), u_vars = lift_space(y, x)
    _, first_x = chain_matrix(x)
    _, first_y = chain_matrix(y)
    xc, x_vars = commuting_lift(x, "x")
    yc, y_vars = commuting_lift(y, "y")
    c = xc*u-u*yc
    variables = (*(z for z in u_vars if z in u.free_symbols), *x_vars, *y_vars)
    # In homogeneous degree two, only the mixed second-action equations
    # contribute. Their span is enough to reduce all degree-two entries of C.
    equations = [s.Poly(f, *variables) for f in first_x*c-c*first_y if f]
    monomials = sorted({monomial for poly in equations for monomial in poly.monoms()},
                       key=s.polys.orderings.monomial_key("grevlex"), reverse=True)
    relation = s.Matrix([[poly.coeff_monomial(monomial) for monomial in monomials]
                         for poly in equations])
    reduced, pivots = relation.rref()
    monomial_expr = [s.prod(z**exponent for z, exponent in zip(variables, monomial))
                     for monomial in monomials]
    rules = {monomials[pivot]: -sum(reduced[i, j]*monomial_expr[j]
                                   for j in range(pivot+1, len(monomials)))
             for i, pivot in enumerate(pivots)}

    def reduce(value):
        return s.expand(sum(coefficient*(rules[monomial] if monomial in rules else
                            s.prod(z**exponent for z, exponent in zip(variables, monomial)))
                            for monomial, coefficient in s.Poly(value, *variables).terms()))

    return a, b, (u, bridge, c.applyfunc(reduce)), variables


@lru_cache(maxsize=None)
def mixed_schur_obstruction(y, x):
    a, b, coefficients, variables = mixed_coefficients(y, x)
    values = {v: (11*i+7)**3 % 107 + 1 for i, v in enumerate(variables)}
    low, high = min(a+b), max(a+b)
    for shift in sorted(range(low-high, high-low+1), key=abs, reverse=True):
        source, target = endomorphisms(y, shift), endomorphisms(x, shift)
        columns = [tuple(-n*f for n in coefficients) for f in source]
        columns.extend(tuple(g*n for n in coefficients) for g in target)
        required = len(columns)-int(shift == 0)
        if required <= 0:
            continue
        matrix = s.Matrix(75, len(columns), lambda i, j: columns[j][i//25][i % 25])
        if DomainMatrix.from_Matrix(matrix.xreplace(values)).rank() == required:
            continue
        if DomainMatrix.from_Matrix(matrix).rank() < required:
            return True
    return False


def mixed_schur_profiles():
    counts, remaining = Counter(), {}
    for (kind, profile), chains in schur_profiles()[1].items():
        width = len(profile[0])
        for y, x, spare, ranks in chains:
            outcome = "Schur" if mixed_schur_obstruction(y, x) else "remaining"
            counts[kind, width, outcome] += 1
            if outcome == "remaining":
                remaining.setdefault((kind, profile), []).append((y, x, spare, ranks))
    return counts, remaining


if __name__ == "__main__":
    counts, remaining = mixed_schur_profiles()
    assert counts == {
        (0, 3, "Schur"): 10, (0, 3, "remaining"): 6,
        (0, 4, "Schur"): 22, (0, 4, "remaining"): 12,
        (1, 3, "Schur"): 10, (1, 3, "remaining"): 7,
        (1, 4, "Schur"): 26, (1, 4, "remaining"): 16,
        (2, 3, "Schur"): 10, (2, 3, "remaining"): 6,
        (2, 4, "Schur"): 22, (2, 4, "remaining"): 12,
    }, counts
    representatives = Counter((kind, len(a)) for kind, (a, _, _) in remaining)
    assert representatives == {(0, 3): 5, (0, 4): 3, (1, 3): 5, (1, 4): 4,
                               (2, 3): 5, (2, 4): 3}, representatives
    # These are the only data used by the endpoint argument, before duality.
    for _, (source, target, ranks) in remaining:
        if len(source) == 3:
            assert (source, target) == ((2, 3, 0), (0, 3, 2))
        else:
            assert (source, target) == ((1, 2, 2, 0), (0, 2, 2, 1))
            assert ranks[1] <= 2 and ranks[-2] <= 2
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
