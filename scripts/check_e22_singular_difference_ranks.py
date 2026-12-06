"""Propagate difference-pencil rank constraints through the E22 lift."""

from collections import Counter
from itertools import product

from check_e22_singular_joint_dimensions import (
    bounded_profiles, lift_dimension, simultaneous_rank_dimension,
)


def matrix_dimension(h, j, rank):
    return rank*(h+j-rank)


def pencil_bound(a, b, pencil, difference):
    u, v, h, j = pencil
    ranks = sorted((u, v, difference))
    base = h*(b-h)+j*(a-j)
    if h == j and (max(ranks) == h or sum(ranks[:2]) == h):
        # Normalize an invertible combination and use the three distinct eigenspaces.
        if sum(h-rank for rank in ranks) > h:
            return -1
        return base+2*h*h-sum((h-rank)**2 for rank in ranks)
    # Each pair among U, V, and U-V determines the remaining member.
    return base+sum(matrix_dimension(h, j, rank) for rank in ranks[:2])


def difference_options(source, target, pencils):
    for i, (u, v, h, j) in enumerate(pencils):
        lower = max(h, j)-min(u, v)
        upper = min(h, j, u+v)
        if i:
            upper = min(upper, j-source[i-1]+pencils[i-1][3])
        if i+1 < len(pencils):
            upper = min(upper, h-target[i+1]+pencils[i+1][2])
        yield range(lower, upper+1)


def lift_bound(a, b, pencil, successor, difference, next_difference, rank):
    _, _, h, j = pencil
    _, _, next_h, next_j = successor
    # The small allowed image has dimension next_j-next_difference.
    # The larger source subspace is the annihilator of the induced row space.
    image_dimension = next_j-next_difference
    annihilator_dimension = a-h+difference
    estimate = simultaneous_rank_dimension(
        a, b, rank, (a-j, annihilator_dimension), (image_dimension, next_h),
        a-j, image_dimension,
    )
    return min(estimate, lift_dimension(a, b, pencil, successor, rank))


def difference_bound(source, target, pencils, w):
    upper = -1
    for differences in product(*difference_options(source, target, pencils)):
        level_bounds = [pencil_bound(a, b, pencil, difference)
                        for a, b, pencil, difference in zip(source, target, pencils, differences)]
        if min(level_bounds) < 0:
            continue
        edge_bounds = [
            lift_bound(a, b, pencil, successor, difference, next_difference, rank)
            for a, b, pencil, successor, difference, next_difference, rank in
            zip(source, target[1:], pencils, pencils[1:], differences, differences[1:], w)
        ]
        if min(edge_bounds) >= 0:
            upper = max(upper, sum(level_bounds)+sum(edge_bounds))
    return upper


def remaining_profiles():
    counts, remaining = Counter(), {}
    for profile, assignments in bounded_profiles()[1].items():
        source, target, _ = profile
        width = len(source)
        if width not in (3, 4):
            continue
        orbit = sum(n*n for n in (*source, *target))-1
        for pencils, w in assignments:
            possible = difference_bound(source, target, pencils, w) >= orbit
            counts[width, possible] += 1
            if possible:
                remaining.setdefault(profile, set()).add((pencils, w))
    return counts, remaining


if __name__ == "__main__":
    counts, remaining = remaining_profiles()
    assert counts == {(3, False): 414, (3, True): 267,
                      (4, False): 287, (4, True): 151}, counts
    representatives = Counter(len(a) for a, _, _ in remaining)
    assert representatives == {3: 47, 4: 32}, representatives
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
