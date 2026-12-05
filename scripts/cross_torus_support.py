"""Laurent binomial obstructions on a fixed scalar support."""

from collections import defaultdict
from fractions import Fraction

import sympy as s
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp

from cross_support import support_mask


def tree_mask(positions, zeros):
    """Choose coordinates that a diagonal change of bases can set to one."""
    groups = list(range(10))
    chosen = 0
    for i, (row, col) in enumerate(positions):
        if zeros >> i & 1 or groups[row] == groups[5+col]:
            continue
        source, target = groups[row], groups[5+col]
        groups = [target if group == source else group for group in groups]
        chosen |= 1 << i
    return chosen


def specialize(polynomial, zeros, units):
    terms = defaultdict(Fraction)
    for powers, value in polynomial:
        if support_mask(powers) & zeros:
            continue
        exponent = tuple(0 if units >> i & 1 else power for i, power in enumerate(powers))
        terms[exponent] += value
    return tuple(sorted((exponent, value) for exponent, value in terms.items() if value))


def laurent_reducer(binomial, width, active=()):
    """Return a reducer and a consistency flag, or defer large integer certificates."""
    if not binomial:
        return (lambda polynomial: polynomial), True, (() if not active else None)
    vectors = [tuple(a-b for a, b in zip(f[0][0], f[1][0])) for f in binomial]
    ratios = [-f[1][1]/f[0][1] for f in binomial]
    matrix = DomainMatrix([[s.ZZ(v) for v in row] for row in vectors],
                          (len(vectors), width), s.ZZ)
    diagonal, left, right = smith_normal_decomp(matrix)
    pivots = [int(diagonal[i, i].element) for i in range(min(diagonal.shape))]
    pivots = [p for p in pivots if p]
    characters = []
    for row in left.to_list():
        if sum(abs(int(power)) for power in row) > 256:
            return None, None, None
        value = Fraction(1)
        for ratio, power in zip(ratios, row):
            if power:
                value *= ratio**int(power)
        characters.append(value)
    if any(value != 1 for value in characters[len(pivots):]):
        return None, False, None
    change = right.to_list()

    def normal(polynomial):
        terms = defaultdict(Fraction)
        for exponent, value in polynomial:
            transformed = [sum(power*int(change[i][j]) for i, power in enumerate(exponent))
                           for j in range(width)]
            for i, pivot in enumerate(pivots):
                quotient, transformed[i] = divmod(transformed[i], pivot)
                if abs(quotient) > 256:
                    return None
                value *= characters[i]**quotient
            terms[tuple(transformed)] += value
        return tuple((exponent, value) for exponent, value in terms.items() if value)

    point = None
    if active and len(pivots) == len(active) and all(abs(pivot) == 1 for pivot in pivots):
        coordinates = []
        for index in active:
            reduced = normal([(tuple(int(i == index) for i in range(width)), Fraction(1))])
            if reduced is None or len(reduced) != 1 or any(reduced[0][0]):
                break
            coordinates.append(reduced[0][1])
        else:
            point = tuple(coordinates)
    return normal, True, point


def reduce_row(polynomial, pivots):
    coefficients = dict(polynomial)
    for exponent in sorted(pivots, reverse=True):
        scale = coefficients.get(exponent, 0)
        if scale:
            for term, value in pivots[exponent].items():
                new = coefficients.get(term, 0) - scale*value
                if new:
                    coefficients[term] = new
                else:
                    coefficients.pop(term, None)
    return coefficients


def torus_test(positions, equations, nonzero_groups, exact_point=None):
    """Construct the necessary torus test for an already connected support."""
    width = len(positions)

    def check(zeros):
        units = tree_mask(positions, zeros)
        specialized = sorted({specialize(f, zeros, units) for f in equations})
        if any(len(f) == 1 for f in specialized):
            return False
        binary = [f for f in specialized if len(f) == 2]
        if len(binary) > 80:
            return None
        active = tuple(i for i in range(width) if not (zeros | units) >> i & 1)
        normal, consistent, point = laurent_reducer(binary, width, active)
        if consistent is not True:
            return consistent
        deferred = False
        pivots = {}
        for polynomial in specialized:
            if len(polynomial) <= 2:
                continue
            reduced = normal(polynomial)
            if reduced is None:
                deferred = True
                continue
            row = reduce_row(reduced, pivots)
            if len(row) == 1:
                return False
            if row:
                pivot = max(row)
                scale = row[pivot]
                pivots[pivot] = {term: value/scale for term, value in row.items()}

        def vanishes(polynomial):
            reduced = normal(specialize(polynomial, zeros, units))
            return reduced is not None and not reduce_row(reduced, pivots)

        for group in nonzero_groups:
            if all(vanishes(f) for f in group):
                return False
        if exact_point is not None and point is not None:
            coordinates = dict(zip(active, point))
            values = tuple(coordinates.get(i, Fraction(int(bool(units >> i & 1))))
                           for i in range(width))
            return exact_point(values)
        return None if deferred else True

    return check
