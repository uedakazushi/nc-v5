"""Bound singular E22 profiles by pencil and incidence ranks."""

from collections import Counter
from functools import lru_cache
from itertools import product

from check_e21_coefficient_ranks import flow_bound, triangular_matchings
from check_e22_singular_profiles import (
    FIRST_SOURCE, FIRST_TARGET, surviving_profiles, transpose_profile,
)

FIRST_LABELS = {
    (0, 0): "v", (0, 1): "u", (1, 0): "w", (1, 3): "u",
    (2, 2): "w", (2, 4): "u", (3, 3): "w", (3, 4): "v",
    (4, 0): "w", (4, 1): "w", (4, 2): "v", (4, 3): "v",
}


def pencil_ranks(a, b):
    for u, v in product(range(min(a, b)+1), repeat=2):
        for horizontal in range(max(u, v), min(b, u+v)+1):
            for vertical in range(max(u, v), min(a, u+v)+1):
                yield u, v, horizontal, vertical


@lru_cache(maxsize=8192)
def schur_capacity(source, target, pencils, w):
    width = len(source)
    coefficient_ranks = {
        (i, degree, arrow): rank
        for i, (u, v) in enumerate(pencils)
        for degree, arrow, rank in ((0, "u", u), (0, "v", v),
                                   (1, "w", w[i] if i+1 < width else 0))
    }
    return graded_schur_capacity(source, target, coefficient_ranks)


def graded_schur_capacity(source, target, coefficient_ranks):
    width = len(source)
    for shift in range(1-width, width):
        sizes = [dims[i]*dims[i+shift] if 0 <= i+shift < width else 0
                 for dims in (source, target) for i in range(width)]
        required = sum(sizes)-int(shift == 0)
        if required <= 0:
            continue
        equations, caps = [], {}
        for (i, degree, arrow), rank in coefficient_ranks.items():
            k = i+degree
            if k+shift not in range(width):
                continue
            shifted = coefficient_ranks.get((i+shift, degree, arrow), 0)
            from_x = source[i]*shifted
            from_y = target[k+shift]*rank
            if from_x:
                caps[i, len(equations)] = from_x
            if from_y:
                caps[width+k, len(equations)] = from_y
            equations.append(from_x+from_y-rank*shifted)
        if flow_bound(sizes, equations, {edge: edge for edge in caps}, caps) < required:
            return False
    return True


def admissible_ranks(source, target, incidence):
    width = len(source)
    patterns = []
    for grade, needed in zip(range(-2, width), incidence):
        a = tuple(source[i+grade] if 0 <= i+grade < width else 0 for i in FIRST_SOURCE)
        b = tuple(target[k+grade] if 0 <= k+grade < width else 0 for k in FIRST_TARGET)
        edges = {(c, r): (i+grade, label)
                 for (r, c), label in FIRST_LABELS.items() if a[c] and b[r]
                 for i in (FIRST_SOURCE[c],)}
        patterns.append((a, b, edges, triangular_matchings(edges), needed))

    pencil_options = [tuple(pencil_ranks(a, b)) for a, b in zip(source, target)]
    w_options = [range(min(a, b)+1) for a, b in zip(source, target[1:])]
    zero = (0, 0, 0, 0)
    orbit_dimension = sum(n*n for n in (*source, *target))-1
    for pencils in product(*pencil_options):
        padded = (zero, zero, *pencils, zero, zero)
        if any(
            needed < padded[j][2] + sum(padded[j+1][:2]) + padded[j+2][3]
            for j, needed in enumerate(incidence)
        ):
            continue
        if any(sum(pencil[d] for pencil in pencils) > 4 for d in (0, 1)):
            continue
        if source == target and all(max(p[0], p[1]) == a for a, p in zip(source, pencils)):
            continue
        pencil_dimension = sum(r*(a+b-r) for a, b, p in zip(source, target, pencils)
                               for r in p[:2])
        for w in product(*w_options):
            if pencil_dimension+sum(r*(a+b-r) for a, b, r in zip(source, target[1:], w)) < orbit_dimension:
                continue
            if any(vertical + (w[i] if i+1 < width else 0) < source[i]
                   or horizontal + (w[i-1] if i else 0) < target[i]
                   for i, (_, _, horizontal, vertical) in enumerate(pencils)):
                continue
            if any(
                rank > min(u + next_u, v + next_v,
                           vertical + next_u + next_v - next_horizontal,
                           next_horizontal + u + v - vertical)
                for rank, (u, v, _, vertical), (next_u, next_v, next_horizontal, _) in
                zip(w, pencils, pencils[1:])
            ):
                continue
            ranks = {(i, label): value for i, (u, v, _, _) in enumerate(pencils)
                     for label, value in (("u", u), ("v", v))}
            ranks.update({(i, "w"): rank for i, rank in enumerate(w)})
            if any(any(sum(ranks[edge] for edge in diagonal) > needed for diagonal in diagonals)
                   or flow_bound(a, b, edges, ranks) < needed
                   for a, b, edges, diagonals, needed in patterns):
                continue
            if schur_capacity(source, target, tuple(p[:2] for p in pencils), w):
                yield pencils, w


if __name__ == "__main__":
    profiles = surviving_profiles()
    remaining = {(a, b, r) for a, b, r in profiles if (a, b, r) <= transpose_profile((a, b, r))
                 and next(admissible_ranks(a, b, r), None) is not None}
    counts = Counter(len(a) for a, _, _ in remaining)
    assert counts == {2: 6, 3: 69, 4: 79, 5: 5}, counts
    print(dict(sorted(counts.items())))
    print(len(remaining))
