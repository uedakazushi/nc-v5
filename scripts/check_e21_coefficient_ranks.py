"""Check E21 incidence profiles using the ranks of individual coefficient blocks."""

from collections import Counter, deque
from functools import lru_cache
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_seven_weights import FIRST
from check_e21_weighted_profiles import (
    FIRST_ARROWS, FIRST_SOURCE, FIRST_TARGET, differential_rank_bound,
    differential_support, enumerate_profiles, required_tangent_rank,
)


def flow_bound(source, target, edges, ranks):
    """Rank upper bound from a bipartite block pattern and edge capacities."""
    size = len(source)+len(target)+2
    sink = size-1
    capacity = [[0]*size for _ in range(size)]
    for i, dimension in enumerate(source, start=1):
        capacity[0][i] = dimension
    for j, dimension in enumerate(target, start=1+len(source)):
        capacity[j][sink] = dimension
    for (i, k), block in edges.items():
        capacity[i+1][k+1+len(source)] = ranks[block]
    total = 0
    while True:
        parent = {0: None}
        queue = deque([0])
        while queue and sink not in parent:
            i = queue.popleft()
            for j, room in enumerate(capacity[i]):
                if room and j not in parent:
                    parent[j] = i
                    queue.append(j)
        if sink not in parent:
            return total
        path = []
        j = sink
        while (i := parent[j]) is not None:
            path.append((i, j))
            j = i
        amount = min(capacity[i][j] for i, j in path)
        for i, j in path:
            capacity[i][j] -= amount
            capacity[j][i] += amount
        total += amount


def triangular_matchings(edges):
    """Block labels in triangular square patterns with disjoint block vertices."""
    def collect(source, selected, targets):
        if source == 5:
            if selected:
                yield tuple(edges[edge] for edge in selected)
            return
        yield from collect(source+1, selected, targets)
        for i, j in edges:
            if i != source or j in targets:
                continue
            candidate = selected+[(i, j)]
            pending = set(candidate)
            while pending:
                sinks = {(k, l) for k, l in pending
                         if all(other == k or (other, l) not in edges for other, _ in pending)}
                if not sinks:
                    break
                pending -= sinks
            if not pending:
                yield from collect(source+1, candidate, targets | {j})

    return set(collect(0, [], set()))


def connected_nonzero(source, target, nonzero):
    total = sum(n > 0 for n in source)+sum(n > 0 for n in target)
    reached = {(0, next(i for i, n in enumerate(source) if n))}
    while True:
        expanded = reached | {(1, k) for i, k in nonzero if (0, i) in reached}
        expanded |= {(0, i) for i, k in nonzero if (1, k) in reached}
        if expanded == reached:
            return len(reached) == total
        reached = expanded


@lru_cache(maxsize=4096)
def rank_stratum_witness(source, target, assignments):
    """Incidence ranks at one rational point of the exact coefficient-rank stratum."""
    blocks = {}
    for (i, k), rho in assignments:
        seed = 1+7*i+11*k
        left = s.Matrix(target[k], rho, lambda j, r: (1+(seed+13*j) % 37)*(2+seed+j)**r)
        right = s.Matrix(rho, source[i], lambda r, l: (1+(3*seed+11*l) % 41)*(3+2*seed+l)**r)
        blocks[i, k] = left*right
    a = [(i, q) for i, n in enumerate(source) for q in range(n)]
    b = [(k, p) for k, n in enumerate(target) for p in range(n)]
    incidence_ranks = []
    for grade in range(-3, len(source)):
        cols = [(c, i, q) for c, (i, q) in product(range(5), a) if i-FIRST_SOURCE[c] == grade]
        rows = [(r, k, p) for r, (k, p) in product(range(5), b) if k-FIRST_TARGET[r] == grade]
        block = s.Matrix(
            len(rows), len(cols),
            lambda r, c: FIRST[rows[r][0], cols[c][0]]
            * blocks[cols[c][1], rows[r][1]][rows[r][2], cols[c][2]]
            if (rows[r][0], cols[c][0]) in FIRST_ARROWS else 0,
        )
        incidence_ranks.append(DomainMatrix.from_Matrix(block).rank())
    return tuple(incidence_ranks)


def second_capacity_patterns(source, target, kernel, cokernel):
    degrees = sorted({FIRST_TARGET[r]-FIRST_SOURCE[c] for r, c in FIRST_ARROWS})
    source_weights = {d: {FIRST_SOURCE[c] for r, c in FIRST_ARROWS
                         if FIRST_TARGET[r]-FIRST_SOURCE[c] == d} for d in degrees}
    width = len(source)
    patterns = {}
    for i, k, d in product(range(width), range(width), degrees):
        if not source[i] or not target[k]:
            continue
        shift = k-i-d
        entries = []
        for weight in source_weights[d]:
            grade = i-weight+3
            if 0 <= grade+shift < len(cokernel):
                p = min(source[i], kernel[grade])
                q = min(target[k], cokernel[grade+shift])
                if p and q:
                    entries.append((grade, p, q))
        patterns.setdefault(shift, []).append((i, k, entries))
    return patterns


def second_capacity_bound(source, target, patterns, kernel, cokernel, shift, ranks=None):
    sizes = []
    edges = {}
    capacities = {}
    for index, (i, k, reached) in enumerate(patterns.get(shift, ())):
        rho = min(source[i], target[k]) if ranks is None else ranks[i, k]
        sizes.append(rho*(source[i]+target[k]-rho))
        for grade, p, q in reached:
            edge = index, grade
            edges[edge] = edge
            capacities[edge] = p*q-max(0, p-rho)*max(0, q-rho)
    target_sizes = [n*cokernel[j+shift] if 0 <= j+shift < len(cokernel) else 0
                    for j, n in enumerate(kernel)]
    return flow_bound(sizes, target_sizes, edges, capacities)


def check_profile(source, target, incidence_ranks, accept_assignment=None, *, singular=False):
    width = len(source)
    net_edges = {(i, k): (i, k) for i, k in product(range(width), repeat=2)
                 if source[i] and target[k] and abs(i-k) <= 1}
    caps = {block: min(source[block[0]], target[block[1]]) for block in net_edges}
    patterns = []
    for grade, required in zip(range(-3, width), incidence_ranks):
        a = tuple(source[i+grade] if 0 <= i+grade < width else 0 for i in FIRST_SOURCE)
        b = tuple(target[k+grade] if 0 <= k+grade < width else 0 for k in FIRST_TARGET)
        edges = {(c, r): (FIRST_SOURCE[c]+grade, FIRST_TARGET[r]+grade)
                 for r, c in FIRST_ARROWS if a[c] and b[r]}
        for block in edges.values():
            caps[block] = min(caps[block], required)
        patterns.append((a, b, edges, triangular_matchings(edges), required))
    if not singular and flow_bound(source, target, net_edges, caps) < 5:
        return False
    if any(flow_bound(a, b, edges, caps) < required for a, b, edges, _, required in patterns):
        return False
    orbit_dimension = sum(n*n for n in (*source, *target))-1
    kernel = [sum(a)-r for a, _, _, _, r in patterns]
    cokernel = [sum(b)-r for _, b, _, _, r in patterns]
    capacity_patterns = second_capacity_patterns(source, target, kernel, cokernel)
    for t in capacity_patterns:
        required = required_tangent_rank(source, target, t)
        if required > 0 and second_capacity_bound(
            source, target, capacity_patterns, kernel, cokernel, t
        ) < required:
            return False
    first_dimensions = (1, 1, 2, 1)
    first_requirements = {
        t: required_tangent_rank(first_dimensions, first_dimensions, t)
        for t in range(-4, 5)
    }
    verified_supports = {}
    for values in product(*(range(cap+1) for cap in caps.values())):
        ranks = dict(zip(caps, values))
        if any(sum(rank for (i, k), rank in ranks.items() if k-i == d) > 4 for d in (-1, 0, 1)):
            continue
        if any(sum(ranks[block] for block in diagonal) > required
               for _, _, _, diagonals, required in patterns for diagonal in diagonals):
            continue
        stratum_dimension = sum(rho*(source[i]+target[k]-rho) for (i, k), rho in ranks.items())
        if stratum_dimension < orbit_dimension:
            continue
        if not singular and flow_bound(source, target, net_edges, ranks) < 5:
            continue
        if any(flow_bound(a, b, edges, ranks) < required for a, b, edges, _, required in patterns):
            continue
        nonzero = frozenset(block for block, rho in ranks.items() if rho)
        if nonzero not in verified_supports:
            if not connected_nonzero(source, target, nonzero):
                verified_supports[nonzero] = None
                continue
            first_support, _ = differential_support(source, target, nonzero)
            if any(
                bound > 0 and differential_rank_bound(
                    first_support.get(t, ()),
                    [n*cokernel[j+t] if 0 <= j+t < len(cokernel) else 0
                     for j, n in enumerate(kernel)],
                ) < bound
                for t, bound in first_requirements.items()
            ):
                verified_supports[nonzero] = None
                continue
            verified_supports[nonzero] = [
                triangular_matchings({edge: block for edge, block in edges.items() if block in nonzero})
                for _, _, edges, _, _ in patterns
            ]
        diagonals = verified_supports[nonzero]
        if diagonals is None:
            continue
        if any(sum(ranks[block] for block in diagonal) > required
               for diagonals_at_grade, required in zip(diagonals, incidence_ranks)
               for diagonal in diagonals_at_grade):
            continue
        required_in_stratum = stratum_dimension-orbit_dimension
        if required_in_stratum and second_capacity_bound(
            source, target, capacity_patterns, kernel, cokernel, 0, ranks
        ) < required_in_stratum:
            continue
        if stratum_dimension == orbit_dimension:
            # A full block flow realizes an invertible specialization in the
            # closure of the coefficient-rank stratum. A full-dimensional
            # Schur orbit would meet that open locus.
            if singular and flow_bound(source, target, net_edges, ranks) == 5:
                continue
            witness = rank_stratum_witness(source, target, tuple(ranks.items()))
            if any(found > required for found, required in zip(witness, incidence_ranks)):
                continue
        if accept_assignment is not None and not accept_assignment(source, target, tuple(ranks.items())):
            continue
        return True
    return False


def surviving_profiles():
    profiles = set()

    def check(source, target, ranks):
        if len(source) > 5 or required_tangent_rank(source, target, 0) == 0:
            return
        if check_profile(source, target, ranks):
            profiles.add((source, target, ranks))

    enumerate_profiles(check)
    return profiles


if __name__ == "__main__":
    profiles = surviving_profiles()
    counts = Counter(len(source) for source, _, _ in profiles)
    dimensions = {(source, target) for source, target, _ in profiles}
    assert len(dimensions) == 139
    assert counts == {3: 94, 4: 359, 5: 275}, counts
    print("Remaining dimension profiles:", len(dimensions))
    print("Remaining incidence-rank profiles:", dict(sorted(counts.items())))
