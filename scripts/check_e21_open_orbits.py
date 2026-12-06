"""Exclude E21 profiles whose weight-preserving Schur orbit would be open."""

from collections import Counter
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_seven_weights import FIRST
from check_e21_weighted_profiles import (
    FIRST_SOURCE, FIRST_TARGET, enumerate_profiles, required_tangent_rank,
)


def witness_ranks(source, target):
    a = [i for i, n in enumerate(source) for _ in range(n)]
    b = [i for i, n in enumerate(target) for _ in range(n)]
    net = s.Matrix(5, 5, lambda k, i: (17*k+31*i+7)**3 % 101 + 1 if abs(b[k]-a[i]) <= 1 else 0)
    ranks = []
    for grade in range(-3, len(source)):
        rows = [(j, k) for j, k in product(range(5), repeat=2) if b[k]-FIRST_TARGET[j] == grade]
        cols = [(j, i) for j, i in product(range(5), repeat=2) if a[i]-FIRST_SOURCE[j] == grade]
        block = s.Matrix(len(rows), len(cols), lambda r, c: FIRST[rows[r][0], cols[c][0]]
                         * net[rows[r][1], cols[c][1]])
        ranks.append(DomainMatrix.from_Matrix(block).rank())
    return ranks


def check_open_orbits():
    witnesses = {}
    counts = Counter()

    def check(source, target, ranks):
        if len(source) > 5 or required_tangent_rank(source, target, 0) != 0:
            return
        if source != target:
            profile = source, target
            if profile not in witnesses:
                witnesses[profile] = witness_ranks(source, target)
            assert any(found > allowed for found, allowed in zip(witnesses[profile], ranks))
        else:
            witnesses[source, target] = None
        counts[len(source)] += 1

    enumerate_profiles(check)
    assert counts == {2: 18, 3: 22, 4: 58, 5: 116}, counts
    assert len(witnesses) == 58 and sum(rank is None for rank in witnesses.values()) == 2
    print("Excluded open-orbit profiles:", len(witnesses))
    print("Rank candidates excluded by occupied weights:", dict(sorted(counts.items())))


if __name__ == "__main__":
    check_open_orbits()
