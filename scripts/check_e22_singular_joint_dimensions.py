"""Joint-rank and lift dimension bounds on singular E22 completions."""

from collections import Counter
from functools import lru_cache

from check_e21_coefficient_ranks import flow_bound

from check_e22_singular_pencil_ranks import admissible_ranks
from check_e22_singular_profiles import surviving_profiles, transpose_profile


def restricted_rank_dimension(a, b, rank, kernel, image):
    """Dimension bound for rank-rank maps taking a fixed kernel into a fixed image."""
    return max(
        (t*(image-t)+(rank-t)*(b-rank)+rank*a-kernel*(rank-t)
         for t in range(max(0, rank+image-b, rank-a+kernel), min(rank, image)+1)),
        default=-1,
    )


@lru_cache(maxsize=None)
def simultaneous_rank_dimension(a, b, rank, kernels, images, kernel_intersection, image_intersection):
    """Dimension of fixed-rank maps satisfying both kernel-to-image inclusions."""
    k1, k2 = kernels
    e1, e2 = images
    c, k = image_intersection, kernel_intersection
    maximum = -1
    for t in range(min(c, rank)+1):
        for t1 in range(max(t, rank+e1-b), min(rank, e1-c+t)+1):
            for t2 in range(max(t, rank+e2-b), min(rank, e2-c+t)+1):
                span = t1+t2-t
                if span > rank:
                    continue
                # A basis adapted to the two kernels gives four groups of columns.
                sizes = (k, k1-k, k2-k, a-k1-k2+k)
                targets = (t, t1-t, t2-t, rank-span)
                allowed = ((0,), (0, 1), (0, 2), (0, 1, 2, 3))
                edges = {(i, j): (i, j) for i, choices in enumerate(allowed) for j in choices}
                caps = {edge: rank for edge in edges}
                if flow_bound(sizes, targets, edges, caps) < rank:
                    continue
                image_dimension = (t*(c-t)+(t1-t)*(e1-t1)+(t2-t)*(e2-t2)
                                   +(rank-span)*(b-rank))
                map_dimension = sum(n*d for n, d in zip(sizes, (t, t1, t2, rank)))
                maximum = max(maximum, image_dimension+map_dimension)
    return maximum


def lift_dimension(a, b, pencil, successor, rank):
    u, v, _, vertical = pencil
    next_u, next_v, next_horizontal, _ = successor
    linear = (a*b-(a-u)*(b-next_u)-(a-v)*(b-next_v)
              +(a-vertical)*(b-next_horizontal))
    return min(
        linear,
        restricted_rank_dimension(a, b, rank, a-u, next_u),
        restricted_rank_dimension(a, b, rank, a-v, next_v),
        simultaneous_rank_dimension(a, b, rank, (a-u, a-v), (next_u, next_v),
                                    a-vertical, next_u+next_v-next_horizontal),
    )


def joint_dimension(source, target, pencils, w_ranks):
    pencil_dimension = sum(
        h*(b-h)+j*(a-j)+u*(h+j-u)+v*(h+j-v)
        for a, b, (u, v, h, j) in zip(source, target, pencils)
    )
    lift_dimensions = [
        lift_dimension(a, b, pencil, successor, rank)
        for a, b, pencil, successor, rank in
        zip(source, target[1:], pencils, pencils[1:], w_ranks)
    ]
    if min(lift_dimensions, default=0) < 0:
        return -1
    return pencil_dimension+sum(lift_dimensions)


def bounded_profiles():
    counts, remaining = Counter(), {}
    for profile in sorted(surviving_profiles()):
        source, target, incidence = profile
        width = len(source)
        if width not in (2, 3, 4) or profile > transpose_profile(profile):
            continue
        orbit = sum(n*n for n in (*source, *target))-1
        for pencils, w in admissible_ranks(source, target, incidence):
            if not all(w):
                continue
            outcome = joint_dimension(source, target, pencils, w) >= orbit
            counts[width, outcome] += 1
            if outcome:
                remaining.setdefault(profile, set()).add((pencils, w))
    return counts, remaining


if __name__ == "__main__":
    counts, profiles = bounded_profiles()
    assert counts == {(2, False): 102, (2, True): 27,
                      (3, False): 1146, (3, True): 681,
                      (4, False): 517, (4, True): 438}, counts
    representatives = Counter(len(a) for a, _, _ in profiles)
    assert representatives == {2: 4, 3: 62, 4: 54}, representatives
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
