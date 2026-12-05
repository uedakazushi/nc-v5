"""Finite-dimensional ideal consequences with fixed row and column degrees."""

from functools import lru_cache
from itertools import combinations_with_replacement, islice


def multidegree_normal_forms(equations, ring, base_normal, positions):
    """Reduce by homogeneous combinations of rank equations in each queried degree."""
    width = len(positions)

    @lru_cache(maxsize=4096)
    def degree(powers):
        margins = [0] * 10
        for (row, col), power in zip(positions, powers):
            margins[row] += power
            margins[5+col] += power
        return tuple(margins)

    generators = {}
    for equation in equations:
        polynomial = base_normal(ring.from_expr(equation))
        if polynomial:
            grade = degree(polynomial.LM)
            assert all(degree(m) == grade for m in polynomial)
            generators.setdefault(grade, set()).add(polynomial)

    row_slots = tuple(tuple((col, i) for i, (row, col) in enumerate(positions) if row == r)
                      for r in range(5))

    def exponent_vectors(row, left, right, powers):
        if row == 5:
            if not any(right):
                yield tuple(powers)
            return
        slots = tuple((col, i) for col, i in row_slots[row] if right[col])
        if sum(right[col] for col, _ in slots) < left[row]:
            return
        for selection in combinations_with_replacement(slots, left[row]):
            remaining = list(right)
            for col, _ in selection:
                remaining[col] -= 1
            if min(remaining) < 0:
                continue
            for _, index in selection:
                powers[index] += 1
            yield from exponent_vectors(row+1, left, remaining, powers)
            for _, index in selection:
                powers[index] -= 1

    def eliminate(polynomial, basis):
        for monomial, row in basis:
            coefficient = polynomial.get(monomial)
            if coefficient:
                polynomial = polynomial - coefficient*row
        return polynomial

    @lru_cache(maxsize=64)
    def degree_basis(grade):
        pivots = {}
        tried = 0
        for base_degree, family in sorted(generators.items()):
            difference = tuple(a-b for a, b in zip(grade, base_degree))
            if min(difference) < 0:
                continue
            ordered = sorted(family, key=lambda p: (len(p), str(p)))
            exponents = exponent_vectors(0, difference[:5], difference[5:], [0]*width)
            for powers in islice(exponents, 64):
                multiplier = ring.from_dict({powers: ring.domain.one})
                for generator in ordered:
                    value = base_normal(multiplier*generator)
                    if value:
                        value = eliminate(value, sorted(pivots.items(), key=lambda p: ring.order(p[0]),
                                                        reverse=True))
                        if value:
                            pivots[value.LM] = value.quo_ground(value.LC)
                    tried += 1
                    if tried == 256:
                        return tuple(sorted(pivots.items(), key=lambda p: ring.order(p[0]), reverse=True))
        return tuple(sorted(pivots.items(), key=lambda p: ring.order(p[0]), reverse=True))

    def normal(polynomial):
        reduced = base_normal(polynomial)
        components = {}
        for powers, coefficient in reduced.items():
            components.setdefault(degree(powers), {})[powers] = coefficient
        return sum((eliminate(ring.from_dict(terms), degree_basis(grade))
                    for grade, terms in components.items()), ring.zero)

    return normal
