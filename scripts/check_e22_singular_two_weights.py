"""Exclude the two-weight singular E22 branch by endpoint eigenspaces."""

from collections import Counter
from itertools import product

from check_e22_singular_joint_dimensions import (
    bounded_profiles, joint_dimension, lift_dimension, simultaneous_rank_dimension,
)


def endpoint_bound(source, target, pencils, w):
    n0, n1 = target[0], source[1]
    u0, v0, h0, j0 = pencils[0]
    u1, v1, h1, j1 = pencils[1]
    assert h0 == j0 == n0 and h1 == j1 == n1
    assert source[0] == n0+1 and target[1] == n1+1
    assert max(u0, v0) == n0 and max(u1, v1) == n1
    rank = w[0]
    previous_lift = lift_dimension(source[0], target[1], *pencils, rank)
    pencil_dimension = joint_dimension(source, target, pencils, w)-previous_lift
    coranks = [range(1, u+v-n+1) for u, v, n in ((u0, v0, n0), (u1, v1, n1))]
    upper_bounds = []
    for k0, k1 in product(*coranks):
        lift_bound = simultaneous_rank_dimension(
            source[0], target[1], rank, (1, source[0]-k0), (k1, n1), 1, k1,
        )
        if lift_bound >= 0:
            upper_bounds.append(pencil_dimension-k0*k0-k1*k1+min(lift_bound, previous_lift))
    return max(upper_bounds, default=-1)


def exclusion_counts():
    counts = Counter()
    for (source, target, _), assignments in bounded_profiles()[1].items():
        if len(source) != 2:
            continue
        orbit = sum(n*n for n in (*source, *target))-1
        for pencils, w in assignments:
            bound = endpoint_bound(source, target, pencils, w)
            counts["excluded" if bound < orbit else "remaining"] += 1
    return counts


if __name__ == "__main__":
    counts = exclusion_counts()
    assert counts == {"excluded": 27}, counts
    print(dict(counts))
