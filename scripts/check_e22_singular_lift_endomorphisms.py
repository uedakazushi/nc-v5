"""Use graded endomorphisms of the lift chains to test E22 Schur loci."""

from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e22_singular_lift_chains import chain_matrix, lift_space
from check_e22_singular_lift_codimension import codimension_profiles


@lru_cache(maxsize=None)
def endomorphisms(intervals, shift):
    weights, operator = chain_matrix(intervals)
    basis = []
    for i, j in product(range(5), repeat=2):
        if weights[i]-weights[j] == shift:
            matrix = s.zeros(5)
            matrix[i, j] = 1
            basis.append(matrix)
    if not basis:
        return ()
    images = [operator*matrix-matrix*operator for matrix in basis]
    kernel = s.Matrix(25, len(basis), lambda i, j: images[j][i]).nullspace()
    return tuple(sum((c*m for c, m in zip(vector, basis)), s.zeros(5)) for vector in kernel)


@lru_cache(maxsize=512)
def obstruction(y, x):
    a, b, coefficients, variables = lift_space(y, x)
    width = max(a+b)-min(a+b)+1
    for shift in range(1-width, width):
        source = endomorphisms(y, shift)
        target = endomorphisms(x, shift)
        columns = [tuple(-n*f for n in coefficients) for f in source]
        columns += [tuple(g*n for n in coefficients) for g in target]
        required = len(columns)-int(shift == 0)
        if required <= 0:
            continue
        matrix = s.Matrix(75, len(columns), lambda i, j: columns[j][i//25][i % 25])
        stack = s.Matrix.vstack(*(matrix.diff(var) for var in variables))
        if DomainMatrix.from_Matrix(stack).rank() < required:
            return "universal"
        if shift == 0:
            # Remove a column with nonzero coefficient in the scalar identity relation.
            identity = s.eye(5)
            system = s.Matrix(25, len(source), lambda i, j: source[j][i])
            coordinates = system.gauss_jordan_solve(s.Matrix(25, 1, list(identity)))[0]
            matrix.col_del(next(i for i, c in enumerate(coordinates) if c))
        witness = {var: (17*i+3)**3 % 103 + 1 for i, var in enumerate(variables)}
        if DomainMatrix.from_Matrix(matrix.xreplace(witness)).rank() == required:
            continue
        if DomainMatrix.from_Matrix(matrix).rank() < required:
            return "generic"
    return "remaining"


def schur_profiles():
    counts, profiles = Counter(), {}
    for profile, slices in codimension_profiles()[1].items():
        width = len(profile[0])
        for w, y, x, spare in slices:
            outcome = obstruction(y, x)
            counts[width, outcome] += 1
            if outcome == "remaining":
                profiles.setdefault(profile, []).append((w, y, x, spare))
    return counts, profiles


if __name__ == "__main__":
    counts, profiles = schur_profiles()
    assert counts == {(3, "generic"): 61, (3, "universal"): 8, (3, "remaining"): 6,
                      (4, "generic"): 28, (4, "universal"): 3, (4, "remaining"): 6}, counts
    assert Counter(len(a) for a, _, _ in profiles) == {3: 2, 4: 3}, profiles
    print(dict(sorted(counts.items())))
    print(dict(sorted(Counter(len(a) for a, _, _ in profiles).items())))
