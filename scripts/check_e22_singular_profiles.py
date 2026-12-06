"""Necessary graded incidence profiles for singular E22 completions."""

from collections import Counter
from itertools import product

from sympy import Matrix, symbols

from check_e21_weighted_profiles import (
    capped_compositions, compositions, differential_rank_bound, matching,
)

FIRST_SOURCE = (0, 0, 1, 1, 2)
FIRST_TARGET = (0, 1, 2, 2, 1)
FIRST_ARROWS = {
    (0, 0), (0, 1), (1, 0), (1, 3), (2, 2), (2, 4),
    (3, 3), (3, 4), (4, 0), (4, 1), (4, 2), (4, 3),
}
ARROW_DEGREES = (0, 0, 1)


def tangent_rank(source, target, shift, arrow_degrees=ARROW_DEGREES):
    orbit = sum(source[i]*source[k] + target[i]*target[k]
                for i, k in product(range(len(source)), repeat=2) if k-i == shift)
    variations = sum(source[i]*target[k]*arrow_degrees.count(k-i-shift)
                     for i, k in product(range(len(source)), repeat=2))
    return variations-orbit+int(shift == 0)


def connected(source, target):
    vertices = {(side, i) for side, dims in enumerate((source, target))
                for i, size in enumerate(dims) if size}
    reached = {next(iter(vertices))}
    while True:
        expanded = reached | {(1-side, i+(1-2*side)*d) for side, i in reached
                              for d in (0, 1) if (1-side, i+(1-2*side)*d) in vertices}
        if expanded == reached:
            return reached == vertices
        reached = expanded


def support(source, target, first_source, first_target, first_arrows, arrow_degrees):
    width = len(source)
    first, second = {}, {}
    offset = max(*first_source, *first_target)
    for row, col, degree in product(range(5), range(5), arrow_degrees):
        shift = degree-first_target[row]+first_source[col]
        grades = tuple(i-first_source[col]+offset for i in range(width)
                       if source[i] and i+degree < width and target[i+degree])
        first.setdefault(shift, []).append(grades)
    for i, k, degree in product(range(width), range(width), arrow_degrees):
        shift = k-i-degree
        grades = tuple(sorted({i-first_source[c]+offset for r, c in first_arrows
                               if first_target[r]-first_source[c] == degree}))
        second.setdefault(shift, []).extend([grades]*(source[i]*target[k]))
    return first, second


def surviving_profiles(first_source=FIRST_SOURCE, first_target=FIRST_TARGET,
                       first_arrows=FIRST_ARROWS, arrow_degrees=ARROW_DEGREES):
    survivors = set()
    offset = max(*first_source, *first_target)
    first_input = tuple(first_source.count(i) for i in range(offset+1))
    first_output = tuple(first_target.count(i) for i in range(offset+1))
    for total in compositions(10):
        width = len(total)
        shifts = range(-max(3, width), max(3, width)+1)
        first_required = [tangent_rank(first_input, first_output, -t, arrow_degrees) for t in shifts]
        for source in capped_compositions(total, 5):
            target = tuple(n-a for n, a in zip(total, source))
            if not connected(source, target):
                continue
            second_required = [tangent_rank(source, target, t, arrow_degrees) for t in shifts]
            if min(second_required) < 0:
                continue
            cols = [[c for c, i in product(range(5), range(width))
                     if i-first_source[c] == g for _ in range(source[i])]
                    for g in range(-offset, width)]
            rows = [[r for r, k in product(range(5), range(width))
                     if k-first_target[r] == g for _ in range(target[k])]
                    for g in range(-offset, width)]
            caps = tuple(matching([[i for i, r in enumerate(rs) if (r, c) in first_arrows]
                                   for c in cs]) for cs, rs in zip(cols, rows))
            first, second = support(source, target, first_source, first_target, first_arrows, arrow_degrees)
            for ranks in capped_compositions(caps, 18):
                kernel = [len(cs)-r for cs, r in zip(cols, ranks)]
                cokernel = [len(rs)-r for rs, r in zip(rows, ranks)]
                for t, q_first, q_second in zip(shifts, first_required, second_required):
                    sizes = [n*cokernel[i+t] if 0 <= i+t < len(cokernel) else 0
                             for i, n in enumerate(kernel)]
                    if (max(q_first, q_second) > sum(sizes)
                        or q_first > 0 and differential_rank_bound(first.get(t, ()), sizes) < q_first
                        or q_second > 0 and differential_rank_bound(second.get(t, ()), sizes) < q_second):
                        break
                else:
                    survivors.add((source, target, ranks))
    return survivors


def transpose_profile(profile):
    source, target, ranks = profile
    return target[::-1], source[::-1], ranks[::-1]


def check_transpose():
    u, v, w = symbols("u v w")
    first = Matrix([[-v, u, 0, 0, 0], [-w, 0, 0, u, 0], [0, 0, -w, 0, u],
                    [0, 0, 0, -w, v], [-w, -w, v, v, 0]])
    left = Matrix([[0, 0, -1, 0, 0], [0, 0, 0, 1, 0], [0, 1, 0, 0, 0],
                   [0, 1, 0, 0, -1], [-1, 0, 0, 0, 0]])
    right = Matrix([[0, 0, 0, 0, 1], [0, 0, -1, -1, 0], [1, 0, 0, 0, 0],
                    [0, -1, 0, 0, 0], [0, 0, 0, 1, 0]])
    assert left.det() and right.det()
    assert left*first == first.xreplace({u: v, v: u}).T*right
    assert all(FIRST_SOURCE[i]+FIRST_TARGET[j] == 2
               for i, j in product(range(5), repeat=2) if left[i, j] or right[j, i])


if __name__ == "__main__":
    profiles = surviving_profiles()
    by_width = Counter(len(a) for a, _, _ in profiles)
    dimensions = {(a, b) for a, b, _ in profiles}
    assert by_width == {2: 11, 3: 197, 4: 270, 5: 37}, by_width
    assert len(dimensions) == 65, len(dimensions)
    check_transpose()
    assert {transpose_profile(p) for p in profiles} == profiles
    representatives = Counter(len(p[0]) for p in profiles if p <= transpose_profile(p))
    assert representatives == {2: 6, 3: 100, 4: 136, 5: 19}, representatives
    print(dict(sorted(by_width.items())))
    print(dict(sorted(representatives.items())))
    print(len(profiles), len(dimensions))
