"""Enumerate dimension and incidence-rank profiles for regular E21 completions."""

from collections import Counter
from itertools import product

FIRST_SOURCE = (0, 1, 1, 2, 3)
FIRST_TARGET = (0, 1, 1, 3, 2)
FIRST_ARROWS = {
    (0, 0), (0, 1), (1, 0), (1, 2), (2, 0), (2, 3),
    (3, 3), (3, 4), (4, 1), (4, 2), (4, 3), (4, 4),
}


def compositions(total):
    if not total:
        yield ()
    for head in range(1, total+1):
        for tail in compositions(total-head):
            yield (head,) + tail


def capped_compositions(caps, total):
    if not caps:
        if total == 0:
            yield ()
        return
    for head in range(max(0, total-sum(caps[1:])), min(caps[0], total)+1):
        for tail in capped_compositions(caps[1:], total-head):
            yield (head,) + tail


def matching(adjacency):
    occupants = {}

    def augment(source, seen):
        for target in adjacency[source]:
            if target in seen:
                continue
            seen.add(target)
            if target not in occupants or augment(occupants[target], seen):
                occupants[target] = source
                return True
        return False

    return sum(augment(source, set()) for source in range(len(adjacency)))


def connected(source, target):
    vertices = {(side, i) for side, dims in enumerate((source, target))
                for i, dimension in enumerate(dims) if dimension}
    reached = {next(iter(vertices))}
    while True:
        expanded = reached | {(1-side, j) for side, i in reached
                              for j in (i-1, i, i+1) if (1-side, j) in vertices}
        if expanded == reached:
            return reached == vertices
        reached = expanded


def required_tangent_rank(source, target, degree):
    pairs = list(product(range(len(source)), repeat=2))
    endomorphisms = sum(source[i]*source[j] + target[i]*target[j]
                        for i, j in pairs if j-i == degree)
    variations = sum(source[i]*target[j] for i, j in pairs if abs(j-i-degree) <= 1)
    return variations-endomorphisms+int(degree == 0)


def enumerate_profiles():
    counts, by_width = Counter(), Counter()
    for total in compositions(10):
        width = len(total)
        shifts = range(-max(width, 4), max(width, 4)+1)
        first_required = [required_tangent_rank((1, 1, 2, 1), (1, 1, 2, 1), shift)
                          for shift in shifts]
        for source in capped_compositions(total, 5):
            target = tuple(n-a for n, a in zip(total, source))
            if not connected(source, target):
                continue
            counts["connected"] += 1
            second_required = [required_tangent_rank(source, target, shift) for shift in shifts]
            if min(second_required) < 0:
                continue
            counts["Schur"] += 1
            a = [i for i, n in enumerate(source) for _ in range(n)]
            b = [i for i, n in enumerate(target) for _ in range(n)]
            if matching([[j for j, y in enumerate(b) if abs(x-y) <= 1] for x in a]) != 5:
                continue
            counts["determinant"] += 1
            cols = [[j for j, x in product(range(5), a) if x-FIRST_SOURCE[j] == g]
                    for g in range(-3, width)]
            rows = [[i for i, y in product(range(5), b) if y-FIRST_TARGET[i] == g]
                    for g in range(-3, width)]
            caps = [matching([[i for i, r in enumerate(rs) if (r, c) in FIRST_ARROWS]
                              for c in cs]) for cs, rs in zip(cols, rows)]
            if sum(caps) < 18:
                continue
            counts["incidence"] += 1
            required = [max(x, y) for x, y in zip(first_required, second_required)]
            surviving_ranks = 0
            for ranks in capped_compositions(tuple(caps), 18):
                kernel = [len(c)-r for c, r in zip(cols, ranks)]
                cokernel = [len(c)-r for c, r in zip(rows, ranks)]
                if all(sum(k*cokernel[i+t] for i, k in enumerate(kernel)
                           if 0 <= i+t < len(cokernel)) >= bound
                       for t, bound in zip(shifts, required)):
                    surviving_ranks += 1
            if surviving_ranks:
                counts["rigid profiles"] += 1
                counts["rigid ranks"] += surviving_ranks
                by_width[width] += surviving_ranks
    return counts, by_width


if __name__ == "__main__":
    counts, by_width = enumerate_profiles()
    assert counts == {
        "connected": 6090, "Schur": 875, "determinant": 875, "incidence": 875,
        "rigid profiles": 447, "rigid ranks": 4979,
    }, counts
    assert by_width == {2: 18, 3: 397, 4: 1581, 5: 1801, 6: 1004, 7: 176, 8: 2}, by_width
    print(dict(counts))
    print("Rank profiles by occupied weight count:", dict(sorted(by_width.items())))
