"""Reduce the remaining coincident-basepoint interval slices by transpose."""

from collections import Counter
from itertools import product

from sympy import Matrix, expand

from check_coincident_basepoint_lower_mixed import mixed_schur_profiles
from check_coincident_basepoint_singular_profiles import FIRST_SOURCE, FIRST_TARGET, first_nets
from check_e22_singular_profiles import transpose_profile


def check_first_nets():
    (u, v, w, t), (diagonal, jordan) = first_nets()
    diagonal_left = Matrix([[0, 0, 0, -t, 0], [-t, 0, 0, 0, 0], [0, 0, 0, 0, 1],
                            [0, -1, 0, 0, 0], [0, 0, -1, 0, 0]])
    diagonal_right = Matrix([[0, -t, 0, 0, 0], [0, 0, 0, -1, 0], [0, 0, 0, 0, -1],
                             [-t, 0, 0, 0, 0], [0, 0, 1, 0, 0]])
    jordan_left = Matrix([[0, 0, 0, 0, -1], [0, 0, -1, 0, 0], [0, 0, 0, -1, 1],
                          [0, 1, 1, 0, 0], [-1, -1, 0, 0, 0]])
    jordan_right = Matrix([[0, 0, 0, 0, -1], [0, 0, 0, 1, -1], [0, -1, 0, 1, 0],
                           [0, 0, -1, 0, 0], [-1, 0, 1, 0, 0]])
    cases = ((diagonal, {v: w, w: v}, diagonal_left, diagonal_right, -t**2),
             (jordan, {v: -v}, jordan_left, jordan_right, -1))
    for net, substitution, left, right, determinant in cases:
        assert left.det() == right.det() == determinant
        assert (left*net-net.xreplace(substitution).T*right).applyfunc(expand) == Matrix.zeros(5)
        assert all(FIRST_SOURCE[i]+FIRST_TARGET[j] == 2
                   for i, j in product(range(5), repeat=2) if left[i, j] or right[j, i])


def reverse_intervals(intervals, last_weight):
    return tuple(sorted((last_weight-end, last_weight-start) for start, end in intervals))


def transpose_slice(key):
    kind, profile, source, target = key
    last_weight = len(profile[0])-1
    return (kind, transpose_profile(profile), reverse_intervals(target, last_weight),
            reverse_intervals(source, last_weight))


def transpose_representatives():
    slices = {(kind, profile, source, target)
              for (kind, profile), chains in mixed_schur_profiles()[1].items()
              for source, target, _, _ in chains}
    counts, representatives = Counter(), []
    for key in sorted(slices):
        kind, profile, _, _ = key
        dual = transpose_slice(key)
        assert transpose_slice(dual) == key
        if dual not in slices:
            outcome = "excluded"
        elif key > dual:
            outcome = "paired"
        else:
            outcome = "representative"
            representatives.append(key)
        counts[kind, len(profile[0]), outcome] += 1
    return counts, representatives


if __name__ == "__main__":
    check_first_nets()
    counts, representatives = transpose_representatives()
    assert counts == {
        (0, 3, "paired"): 3, (0, 3, "representative"): 3,
        (0, 4, "paired"): 5, (0, 4, "representative"): 7,
        (1, 3, "excluded"): 1, (1, 3, "paired"): 3, (1, 3, "representative"): 3,
        (1, 4, "excluded"): 4, (1, 4, "paired"): 5, (1, 4, "representative"): 7,
        (2, 3, "paired"): 3, (2, 3, "representative"): 3,
        (2, 4, "paired"): 5, (2, 4, "representative"): 7,
    }, counts
    print(dict(sorted(counts.items())))
