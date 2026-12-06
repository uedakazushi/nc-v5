"""Impose the individual and joint pencil ranks on the E22 interval slices."""

from collections import Counter
from functools import lru_cache

from check_e22_singular_difference_ranks import remaining_profiles
from check_e22_singular_lift_chains import lift_space
from check_e22_singular_lift_codimension import (
    blocks, codimension_profiles, has_hitting_set, minor_supports,
)


@lru_cache(maxsize=4096)
def generic_rank(matrix):
    return matrix.rank()


def pencil_blocks(a, b, coefficients, width):
    u, v, _ = coefficients
    for i in range(width):
        rows = [k for k, value in enumerate(b) if value == i]
        cols = [k for k, value in enumerate(a) if value == i]
        ui, vi = u.extract(rows, cols), v.extract(rows, cols)
        yield tuple(matrix.as_immutable() for matrix in (ui, vi, ui.row_join(vi), ui.col_join(vi)))


def pencil_obstruction(profile, w, y, x, spare, assignments):
    source, _, incidence = profile
    a, b, coefficients, variables = lift_space(y, x)
    pencil = tuple(pencil_blocks(a, b, coefficients, len(source)))
    bridge = coefficients[2]
    shared = set()
    for i, required in enumerate(w):
        rows = [j for j, k in enumerate(b) if k == i+1]
        cols = [j for j, k in enumerate(a) if k == i]
        shared.update(minor_supports(bridge.extract(rows, cols).as_immutable(), required+1, variables))
    for block, required in zip(blocks((a, b), coefficients), incidence):
        shared.update(minor_supports(block.as_immutable(), required+1, variables))

    counts = Counter()
    for ranks in sorted(assignments):
        tests = tuple((matrix, rank) for level, grade_ranks in zip(pencil, ranks)
                      for matrix, rank in zip(level, grade_ranks))
        if any(generic_rank(matrix) < rank for matrix, rank in tests):
            counts["lower rank"] += 1
            continue
        supports = shared.copy()
        for matrix, rank in tests:
            supports.update(minor_supports(matrix, rank+1, variables))
            if not has_hitting_set(frozenset(supports), spare):
                counts["pencil minors"] += 1
                break
        else:
            counts["remaining"] += 1
    return counts


def pencil_profiles():
    assignments = remaining_profiles()[1]
    counts, remaining = Counter(), {}
    for profile, slices in codimension_profiles()[1].items():
        width = len(profile[0])
        for w, y, x, spare in slices:
            ranks = {pencils for pencils, edge_ranks in assignments[profile] if edge_ranks == w}
            outcomes = pencil_obstruction(profile, w, y, x, spare, ranks)
            for outcome, number in outcomes.items():
                counts[width, outcome] += number
            if outcomes["remaining"]:
                remaining.setdefault(profile, []).append((w, y, x, spare))
    return counts, remaining


if __name__ == "__main__":
    counts, remaining = pencil_profiles()
    assert counts == {(3, "lower rank"): 9, (3, "pencil minors"): 97, (3, "remaining"): 114,
                      (4, "lower rank"): 24, (4, "pencil minors"): 77, (4, "remaining"): 53}, counts
    representatives = Counter(len(a) for a, _, _ in remaining)
    assert representatives == {3: 23, 4: 9}, representatives
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
