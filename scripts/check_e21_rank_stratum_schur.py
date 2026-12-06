"""Generic Schur bounds on the fixed-rank coefficient strata for E21."""

from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_coefficient_ranks import check_profile
from check_e21_rank_stratum_bounds import endomorphism_capacity, surviving_representatives


def coefficient_blocks(source, target, assignments):
    offset_source = [sum(source[:i]) for i in range(len(source))]
    offset_target = [sum(target[:i]) for i in range(len(target))]
    coefficients = [s.zeros(5) for _ in range(3)]
    for (i, k), rank in assignments:
        if not rank:
            continue
        left = s.eye(rank).col_join(s.Matrix(
            target[k]-rank, rank, lambda j, r: s.Symbol(f"l_{i}_{k}_{j}_{r}"),
        ))
        right = s.Matrix(rank, source[i], lambda r, l: s.Symbol(f"r_{i}_{k}_{r}_{l}"))
        start_row, start_col = offset_target[k], offset_source[i]
        coefficients[k-i+1][start_row:start_row+target[k], start_col:start_col+source[i]] = left*right
    return coefficients


@lru_cache(maxsize=4096)
def schur_possible(source, target, assignments):
    """Return false only if a graded endomorphism is forced on the whole stratum."""
    coefficients = coefficient_blocks(source, target, assignments)
    parameters = sorted(set().union(*(c.free_symbols for c in coefficients)), key=str)
    witness = {v: (13*i+9)**3 % 101 + 1 for i, v in enumerate(parameters)}
    a = [i for i, n in enumerate(source) for _ in range(n)]
    b = [k for k, n in enumerate(target) for _ in range(n)]
    for t in (0, 1, -1, 2, -2, 3, -3, 4, -4):
        left = [(i, j) for i, j in product(range(5), repeat=2) if a[i]-a[j] == t]
        right = [(i, j) for i, j in product(range(5), repeat=2) if b[i]-b[j] == t]
        required = len(left)+len(right)-int(t == 0)
        if required <= 0:
            continue
        entries = [
            [-c[k, i] if j == l else 0 for i, j in left]
            + [c[j, l] if i == k else 0 for i, j in right]
            for d, c in zip((-1, 0, 1), coefficients)
            for k, l in product(range(5), repeat=2) if b[k]-a[l] == t+d
        ]
        if len(entries) < required:
            return False
        matrix = s.Matrix(entries)
        if DomainMatrix.from_Matrix(matrix.xreplace(witness)).rank() == required:
            continue
        if len(DomainMatrix.from_Matrix(matrix).rref(method="FF")[1]) < required:
            return False
    return True



def checked_assignments():
    """Yield the exact generic Schur test on each remaining rank assignment."""
    for a, b, incidence_ranks in sorted(surviving_representatives()):
        if len(a) == 3:
            continue
        assignments = []

        def collect(source, target, ranks):
            if endomorphism_capacity(source, target, ranks):
                assignments.append(ranks)
            return False

        check_profile(a, b, incidence_ranks, accept_assignment=collect)
        for ranks in assignments:
            yield a, b, incidence_ranks, ranks, schur_possible(a, b, ranks)


if __name__ == "__main__":
    remaining = set()
    outcomes = Counter()
    for a, b, incidence_ranks, _, schur in checked_assignments():
        outcomes[schur] += 1
        if schur:
            remaining.add((a, b, incidence_ranks))
    counts = Counter(len(a) for a, _, _ in remaining)
    dimensions = {(a, b) for a, b, _ in remaining}
    assert outcomes == {True: 117, False: 10}, outcomes
    assert len(dimensions) == 14 and counts == {4: 42, 5: 29}, counts
    print("Rank assignments passing the generic Schur test:", outcomes[True])
    print("Remaining dimensions and rank representatives:", len(dimensions), dict(sorted(counts.items())))
