#!/usr/bin/env python3
"""Exact invariant nilradical of the classical V5 Jacobi quotient.

2026-12-06 / structural study 1.
Run: python scripts/check_jacobi_quotient.py
Dependencies: SymPy and python-flint (also used by the existing certificates).

For each degree 2--5, rational Macaulay ranks in weights 0 and 2
determine the multiplicity of the trivial SL2 representation.  The
Grassmann character is computed independently by the Jacobi--Trudi
identity s_(d,d) = h_d^2 - h_(d-1) h_(d+1).  The conic contributes F_(2d).
The intersection contributes only in degrees 0 and 1, so is absent here.

This check uses the manuscript's proved vanishing of the entire
nilradical in degrees >= 6.  Its independent finite certificate is
scripts/check_jacobi_nilpotents.py; this script does not replace it.
No numerical approximation or finite-field rank is used.
"""

from collections import Counter
from itertools import combinations_with_replacement
import json

from check_jacobi_nilpotents import (
    exterior_projection, fmpq_mat, grouped_monomials, jacobi_quadrics,
)


def multiply_characters(a, b):
    result = Counter()
    for i, x in a.items():
        for j, y in b.items():
            result[i + j] += x * y
    return result


def grassmann_character(degree):
    """Character of Schur_(degree,degree)(F_6)."""
    weights = (6, 4, 2, 0, -2, -4, -6)

    def complete_symmetric(n):
        return Counter(sum(m) for m in
                       combinations_with_replacement(weights, n))

    first = multiply_characters(complete_symmetric(degree),
                                complete_symmetric(degree))
    second = multiply_characters(complete_symmetric(degree - 1),
                                 complete_symmetric(degree + 1))
    return {w: first[w] - second[w] for w in first.keys() | second.keys()}


def main():
    equations, weights, equation_weights = jacobi_quadrics(exterior_projection())
    expected = {
        2: ((25, 3, 21, 1), (22, 2, 19, 1)),
        3: ((147, 43, 91, 13), (147, 43, 91, 13)),
        4: ((768, 394, 343, 31), (744, 382, 333, 29)),
        5: ((3346, 2279, 1065, 2), (3325, 2260, 1063, 2)),
    }
    invariant_nilradical = {}
    invariant_grassmann = {}
    for degree in range(2, 6):
        monomials = grouped_monomials(degree, weights)
        multipliers = grouped_monomials(degree - 2, weights)
        grassmann = grassmann_character(degree)
        by_weight = {}
        for weight in (0, 2):
            columns = monomials[weight]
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
            _, rank = matrix.rref(inplace=True)
            reduced = grassmann.get(weight, 0) + 1
            nilradical = len(columns) - rank - reduced
            observed = (len(columns), rank, reduced, nilradical)
            assert observed == expected[degree][weight // 2], (degree, weight, observed)
            by_weight[weight] = observed
        invariant_nilradical[degree] = by_weight[0][3] - by_weight[2][3]
        invariant_grassmann[degree] = grassmann[0] - grassmann[2]
        print(json.dumps({'degree': degree, 'weights_0_and_2': by_weight,
                          'nilradical_invariants': invariant_nilradical[degree],
                          'grassmann_invariants': invariant_grassmann[degree]}),
              flush=True)
    assert invariant_nilradical == {2: 0, 3: 0, 4: 2, 5: 0}
    assert invariant_grassmann == {2: 2, 3: 0, 4: 10, 5: 2}
    print(json.dumps({'status': 'verified over Q',
                      'invariant_nilradical_hilbert': '2*t^4',
                      'higher_degree_input': 'thm:jacobi-nilradical-complete'}))


if __name__ == '__main__':
    main()
