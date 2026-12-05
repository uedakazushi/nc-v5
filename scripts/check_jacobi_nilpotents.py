#!/usr/bin/env python3
"""Exact rational certificate for all vertex nilpotents of the V_5 Jacobi ideal.

2026-12-05 / v0.4.  Run: python scripts/check_jacobi_nilpotents.py
Dependencies: SymPy and python-flint 0.9.0.  Typical runtime: 3--4 minutes.

No external data, finite-field rank, numerical approximation, or presumed full
Groebner basis is used.  Weighted Macaulay matrices give exact ranks through
degree five.  Their RREF rows supply 666 explicit elements of I.  Eight fixed
S-pairs supply eight further elements of degree six.  The initial monomials
of these elements leave exactly dim(S/radical(I))_6 standard monomials.  Thus
I_6 = radical(I)_6.  Generation of the radical in degrees two and three, proved
in the manuscript and checked by check_jacobi_scheme.py, proves termination
in every higher degree.  The nonzero-square certificate is rerun below.

The small S-pair input list is the certificate; all its polynomial data and
all matrix entries are regenerated from the SL2-equivariant Jacobi map.
"""

from collections import Counter, defaultdict
import heapq
from itertools import combinations, combinations_with_replacement
import json
from math import comb, factorial, gcd, lcm
import sys

from flint import fmpq, fmpq_mat
import sympy as sp

from check_jacobi_scheme import (
    check_nilradical_not_square_zero,
    exterior_projection,
)


# The variables p_ij are numbered by combinations(range(7), 2), starting at 0.
# A sorted tuple is the multiset of variable indices of a monomial.
SIX_PAIRS = (
    ((1, 4, 4, 15), (1, 4, 15, 15, 15)),
    ((2, 4, 4, 15), (2, 4, 15, 15, 15)),
    ((1, 4, 5, 15), (1, 4, 15, 15, 15)),
    ((2, 4, 5, 15), (2, 4, 15, 15, 15)),
    ((2, 4, 9, 15), (2, 9, 15, 15, 15)),
    ((5, 9), (2, 9, 15, 15, 15)),
    ((5, 6), (6, 9, 15, 15, 15)),
    ((5, 6), (6, 13, 15, 15, 15)),
)
SIX_LEADERS = (
    (8, 11, 11, 11, 11, 16),
    (8, 11, 11, 11, 11, 17),
    (8, 11, 11, 11, 11, 18),
    (8, 11, 11, 11, 12, 18),
    (8, 11, 11, 11, 11, 19),
    (8, 11, 11, 11, 12, 19),
    (8, 11, 11, 11, 11, 20),
    (8, 11, 11, 11, 12, 20),
)


def jacobi_quadrics(projection):
    wedge2 = tuple(combinations(range(7), 2))
    wedge4 = tuple(combinations(range(7), 4))
    positions4 = {m: i for i, m in enumerate(wedge4)}
    monomials2 = tuple(combinations_with_replacement(range(21), 2))
    square = sp.zeros(35, len(monomials2))
    for column, (i, j) in enumerate(monomials2):
        indices = wedge2[i] + wedge2[j]
        if len(set(indices)) != 4:
            continue
        sign = (-1)**sum(indices[a] > indices[b]
                         for a in range(4) for b in range(a + 1, 4))
        square[positions4[tuple(sorted(indices))], column] = 2*sign
    coefficients = projection*square
    equations = []
    for row in list(range(22)) + [34]:
        values = list(coefficients.row(row))
        denominator = lcm(*(int(c.q) for c in values))
        integers = [int(c*denominator) for c in values]
        common = gcd(*integers)
        equations.append({m: c//common
                          for m, c in zip(monomials2, integers) if c})
    weights = tuple(12 - 2*sum(indices) for indices in wedge2)
    equation_weights = []
    for f in equations:
        support_weights = {sum(weights[i] for i in m) for m in f}
        assert len(support_weights) == 1
        equation_weights.append(support_weights.pop())
    assert len(equations) == 23
    return equations, weights, equation_weights


def grouped_monomials(degree, weights):
    result = defaultdict(list)
    for m in combinations_with_replacement(range(21), degree):
        result[sum(weights[i] for i in m)].append(m)
    return result


def first_divisor(m, polynomials):
    """Use a fixed divisor choice, so reduction is independent of hash order."""
    for degree in range(2, len(m) + 1):
        for n in sorted(set(combinations(m, degree))):
            if n in polynomials:
                return n
    return None


def macaulay_rows(equations, weights, equation_weights):
    polynomials = {}
    ranks = {}
    generator_counts = {}
    rank_by_weight = {}
    for degree in range(2, 6):
        monomials = grouped_monomials(degree, weights)
        multipliers = grouped_monomials(degree - 2, weights)
        total_rank = new_generators = 0
        rank_by_weight[degree] = {}
        for weight in sorted(monomials, reverse=True):
            # This is descending graded reverse lexicographic order with
            # p_01 > p_02 > ... > p_56, restricted to one degree and weight.
            columns = sorted(monomials[weight], key=lambda m: m[::-1])
            positions = {m: i for i, m in enumerate(columns)}
            number_of_rows = sum(len(multipliers[weight - w])
                                 for w in equation_weights)
            matrix = fmpq_mat(number_of_rows, len(columns))
            row = 0
            for f, fw in zip(equations, equation_weights):
                for m in multipliers[weight - fw]:
                    for n, coefficient in f.items():
                        matrix[row, positions[tuple(sorted(m + n))]] = coefficient
                    row += 1
            assert row == number_of_rows
            matrix, rank = matrix.rref(inplace=True)
            total_rank += rank
            rank_by_weight[degree][weight] = rank
            pivot = 0
            for row in range(rank):
                while not matrix[row, pivot]:
                    pivot += 1
                leader = columns[pivot]
                if first_divisor(leader, polynomials) is None:
                    f = {columns[j]: matrix[row, j]
                         for j in range(pivot, len(columns)) if matrix[row, j]}
                    assert f[leader] == 1
                    polynomials[leader] = f
                    new_generators += 1
                pivot += 1
        ranks[degree] = total_rank
        generator_counts[degree] = new_generators
        print(f"degree {degree}: exact rank {total_rank}, "
              f"new initial generators {new_generators}",
              file=sys.stderr, flush=True)
    assert ranks == {2: 23, 3: 483, 4: 5060, 5: 33707}
    assert generator_counts == {2: 23, 3: 61, 4: 305, 5: 277}
    assert len(polynomials) == 666
    return polynomials, ranks, generator_counts, rank_by_weight


def monomial_lcm(a, b):
    counts = Counter(a) | Counter(b)
    return tuple(i for i in sorted(counts) for _ in range(counts[i]))


def quotient(a, b):
    counts = Counter(a)
    for i in b:
        counts[i] -= 1
        assert counts[i] >= 0
    return tuple(i for i in sorted(counts) for _ in range(counts[i]))


def remainder(f, polynomials):
    pending = {m: c for m, c in f.items() if c}
    heap = [(m[::-1], m) for m in pending]
    heapq.heapify(heap)
    result = {}
    while heap:
        _, m = heapq.heappop(heap)
        coefficient = pending.get(m)
        if not coefficient:
            continue
        divisor = first_divisor(m, polynomials)
        del pending[m]
        if divisor is None:
            result[m] = coefficient
            continue
        factor = quotient(m, divisor)
        for n, value in polynomials[divisor].items():
            if n == divisor:
                continue
            destination = tuple(sorted(factor + n))
            before = pending.get(destination, fmpq(0))
            after = before - coefficient*value
            if after:
                pending[destination] = after
                if not before:
                    heapq.heappush(heap, (destination[::-1], destination))
            elif before:
                del pending[destination]
    return result


def add_degree_six_certificate(polynomials):
    for (a, b), expected_leader in zip(SIX_PAIRS, SIX_LEADERS):
        assert a in polynomials and b in polynomials
        common = monomial_lcm(a, b)
        assert len(common) == 6
        pair = defaultdict(lambda: fmpq(0))
        for leader, sign in ((a, 1), (b, -1)):
            factor = quotient(common, leader)
            for m, coefficient in polynomials[leader].items():
                pair[tuple(sorted(factor + m))] += sign*coefficient
        residual = remainder(pair, polynomials)
        assert residual
        leader = min(residual, key=lambda m: m[::-1])
        assert leader == expected_leader
        assert first_divisor(leader, polynomials) is None
        coefficient = residual[leader]
        polynomials[leader] = {m: c/coefficient for m, c in residual.items()}


def reduced_dimension(degree):
    """Schur_(d,d)(Q^7), plus the conic, minus the length-four intersection."""
    grassmann = factorial(degree + 6)*factorial(degree + 5) // (
        factorial(6)*factorial(5)*factorial(degree + 1)*factorial(degree))
    return grassmann + 2*degree + 1 - {0: 1, 1: 3}.get(degree, 0)


def main():
    projection = exterior_projection()
    equations, weights, equation_weights = jacobi_quadrics(projection)
    polynomials, ranks, counts, _ = macaulay_rows(
        equations, weights, equation_weights)

    # Standard monomials for a subideal of in(I) give an upper bound for S/I.
    standard_before = {
        m for m in combinations_with_replacement(range(21), 6)
        if first_divisor(m, polynomials) is None
    }
    assert len(standard_before) == 61005
    assert set(SIX_LEADERS).issubset(standard_before)
    add_degree_six_certificate(polynomials)
    standard_after = sum(first_divisor(m, polynomials) is None
                         for m in standard_before)
    assert standard_after == 60997 == reduced_dimension(6)

    dimensions = {d: comb(d + 20, 20) - ranks[d] - reduced_dimension(d)
                  for d in range(2, 6)}
    assert dimensions == {2: 7, 3: 105, 4: 265, 5: 8}
    square = check_nilradical_not_square_zero(projection)
    assert square['nilradical_square_is_nonzero']
    primary_length = sum(comb(d + 20, 20) - ranks.get(d, 0)
                         for d in range(6))
    assert primary_length == 26507
    result = {
        'field': 'Q (exact arithmetic throughout)',
        'jacobi_ranks': ranks,
        'initial_generator_counts_through_degree_five': counts,
        'degree_six_extra_relations': len(SIX_PAIRS),
        'degree_six_standard_monomials_before': len(standard_before),
        'degree_six_standard_monomials_after': standard_after,
        'reduced_ring_degree_six_dimension': reduced_dimension(6),
        'nilradical_hilbert_function': [0, 0, 7, 105, 265, 8],
        'all_nilradical_degrees_at_least_six_vanish': True,
        'nilradical_length': sum(dimensions.values()),
        'nilradical_square_is_nonzero': True,
        'nilradical_cube_is_zero': True,
        'exact_nilpotence_index': 3,
        'embedded_primary_component': 'I + m^6',
        'embedded_primary_quotient_length': primary_length,
        'global_input': 'radical generated in degrees 2 and 3; see '
                        'thm:jacobi-full-radical and check_jacobi_scheme.py',
    }
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
