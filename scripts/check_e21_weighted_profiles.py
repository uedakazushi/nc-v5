"""Enumerate dimension and incidence-rank profiles for regular E21 completions."""

from collections import Counter
from itertools import permutations, product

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


def differential_support(source, target, nonzero=None):
    """Possible source grades reached by each entry of either variation."""
    first, second = {}, {}
    width = len(source)
    for r, c, arrow in product(range(5), range(5), (-1, 0, 1)):
        shift = arrow-FIRST_TARGET[r]+FIRST_SOURCE[c]
        grades = tuple(i-FIRST_SOURCE[c]+3 for i in range(width)
                       if source[i] and 0 <= i+arrow < width and target[i+arrow]
                       and (nonzero is None or (i, i+arrow) in nonzero))
        first.setdefault(shift, []).append(grades)
    for i, k, arrow in product(range(width), range(width), (-1, 0, 1)):
        shift = k-i-arrow
        grades = tuple(sorted({i-FIRST_SOURCE[c]+3 for r, c in FIRST_ARROWS
                               if FIRST_TARGET[r]-FIRST_SOURCE[c] == arrow}))
        second.setdefault(shift, []).extend([grades]*(source[i]*target[k]))
    return first, second


def differential_rank_bound(variables, capacities):
    slots = {}
    start = 0
    for grade, size in enumerate(capacities):
        slots[grade] = range(start, start+size)
        start += size
    return matching([[slot for grade in grades for slot in slots[grade]]
                     for grades in variables])


def triangular_lower_bound(allowed, forced):
    """Largest triangular minor certified by forced nonzero diagonal entries."""
    def acyclic(edges):
        remaining = set(edges)
        while remaining:
            sinks = {(source, target) for source, target in remaining
                     if all(other_source == source or (other_source, target) not in allowed
                            for other_source, _ in remaining)}
            if not sinks:
                return False
            remaining -= sinks
        return True

    sources = sorted(forced)

    def search(index, selected, targets):
        if index == len(sources):
            return len(selected)
        source = sources[index]
        best = search(index+1, selected, targets)
        for target in forced.get(source, ()):
            if target in targets:
                continue
            edges = selected+[(source, target)]
            if acyclic(edges):
                best = max(best, search(index+1, edges, targets | {target}))
        return best

    return search(0, [], set())


def determinant_lower_bounds(source, target, width):
    """One vector of certified incidence lower bounds per viable determinant term."""
    a = [i for i, n in enumerate(source) for _ in range(n)]
    b = [i for i, n in enumerate(target) for _ in range(n)]
    blocks = []
    for grade in range(-3, width):
        inputs = [(c, i) for c, i in product(range(5), repeat=2) if a[i]-FIRST_SOURCE[c] == grade]
        outputs = [(r, k) for r, k in product(range(5), repeat=2) if b[k]-FIRST_TARGET[r] == grade]
        labels = {(s, t): (i, k) for s, (c, i) in enumerate(inputs)
                  for t, (r, k) in enumerate(outputs) if (r, c) in FIRST_ARROWS}
        blocks.append(labels)

    vectors = set()
    for permutation in permutations(range(5)):
        shifts = {b[k]-a[i] for i, k in enumerate(permutation)}
        if len(shifts) == 1 or not shifts <= {-1, 0, 1}:
            continue
        bounds = []
        for labels in blocks:
            edges = [(s, t) for (s, t), (i, k) in labels.items() if permutation[i] == k]
            forced = {}
            for s, t in edges:
                forced.setdefault(s, []).append(t)
            bounds.append(triangular_lower_bound(labels, forced))
        vectors.add(tuple(bounds))
    return vectors


def enumerate_profiles(on_candidate=None, *, singular=False):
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
            if not singular:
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
            first_support, second_support = differential_support(source, target)
            surviving_ranks = 0
            support_ranks = 0
            determinant_ranks = 0
            lower_bounds = None
            for ranks in capped_compositions(tuple(caps), 18):
                kernel = [len(c)-r for c, r in zip(cols, ranks)]
                cokernel = [len(c)-r for c, r in zip(rows, ranks)]
                capacities = [
                    [k*cokernel[i+t] if 0 <= i+t < len(cokernel) else 0
                     for i, k in enumerate(kernel)]
                    for t in shifts
                ]
                if any(sum(slots) < bound for slots, bound in zip(capacities, required)):
                    continue
                surviving_ranks += 1
                if all(
                    (first_bound <= 0 or differential_rank_bound(first_support.get(t, ()), slots) >= first_bound)
                    and (second_bound <= 0 or differential_rank_bound(second_support.get(t, ()), slots) >= second_bound)
                    for t, slots, first_bound, second_bound in
                    zip(shifts, capacities, first_required, second_required)
                ):
                    support_ranks += 1
                    if singular:
                        by_width[width] += 1
                        if on_candidate is not None:
                            on_candidate(source, target, tuple(ranks))
                        continue
                    if lower_bounds is None:
                        lower_bounds = determinant_lower_bounds(source, target, width)
                    if any(all(lo <= rank for lo, rank in zip(bounds, ranks)) for bounds in lower_bounds):
                        determinant_ranks += 1
                        if on_candidate is not None:
                            on_candidate(source, target, tuple(ranks))
            if surviving_ranks:
                counts["rigid profiles"] += 1
                counts["rigid ranks"] += surviving_ranks
            if support_ranks:
                counts["support profiles"] += 1
                counts["support ranks"] += support_ranks
            if determinant_ranks:
                counts["determinant profiles"] += 1
                counts["determinant ranks"] += determinant_ranks
                by_width[width] += determinant_ranks
    return counts, by_width


if __name__ == "__main__":
    counts, by_width = enumerate_profiles()
    assert counts == {
        "connected": 6090, "Schur": 875, "determinant": 875, "incidence": 875,
        "rigid profiles": 447, "rigid ranks": 4979, "support profiles": 428,
        "support ranks": 4619, "determinant profiles": 400, "determinant ranks": 3319,
    }, counts
    assert by_width == {2: 18, 3: 351, 4: 1173, 5: 1144, 6: 549, 7: 84}, by_width
    print(dict(counts))
    print("Rank profiles by occupied weight count:", dict(sorted(by_width.items())))
