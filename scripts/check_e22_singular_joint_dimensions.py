"""Joint-rank and lift dimension bounds on singular E22 completions."""

from collections import Counter

from check_e22_singular_pencil_ranks import admissible_ranks
from check_e22_singular_profiles import surviving_profiles, transpose_profile


def restricted_rank_dimension(a, b, rank, kernel, image):
    """Dimension bound for rank-rank maps taking a fixed kernel into a fixed image."""
    return max(
        (t*(image-t)+(rank-t)*(b-rank)+rank*a-kernel*(rank-t)
         for t in range(max(0, rank+image-b, rank-a+kernel), min(rank, image)+1)),
        default=-1,
    )


def lift_dimension(a, b, pencil, successor, rank):
    u, v, _, vertical = pencil
    next_u, next_v, next_horizontal, _ = successor
    linear = (a*b-(a-u)*(b-next_u)-(a-v)*(b-next_v)
              +(a-vertical)*(b-next_horizontal))
    return min(
        linear,
        restricted_rank_dimension(a, b, rank, a-u, next_u),
        restricted_rank_dimension(a, b, rank, a-v, next_v),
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
                      (3, False): 1125, (3, True): 702,
                      (4, False): 509, (4, True): 446}, counts
    representatives = Counter(len(a) for a, _, _ in profiles)
    assert representatives == {2: 4, 3: 64, 4: 60}, representatives
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
