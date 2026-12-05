#!/usr/bin/env python3
"""Open-orbit certificates for diagonal supports with a weight dimension above two."""

from collections import Counter
from functools import lru_cache
from itertools import product
from random import Random

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_diagonal_thin_completions import (
    SHIFTS, endpoints, first_nets, second_rigidity_rank, support_trees,
)


def graphs():
    supports = set()
    for edge_count in range(1, 9):
        for tree in support_trees(edge_count):
            source, target = endpoints(tree)
            allowed = {(x, y, arrow) for x, y in source
                       for arrow, (dx, dy) in enumerate(SHIFTS) if (x+dx, y+dy) in target}
            extras = allowed.difference(tree)
            assert len(extras) <= 1
            supports.add(tree)
            if extras:
                supports.add(tuple(sorted((*tree, *extras))))
    return sorted(supports)


@lru_cache(None)
def compositions(total, count):
    if count == 1:
        return ((total,),) if total > 0 else ()
    return tuple((size, *tail) for size in range(1, total-count+2)
                 for tail in compositions(total-size, count-1))


def supports_matching(edges, dims, source_count):
    @lru_cache(None)
    def match(remainder):
        if not any(remainder):
            return True
        source = next(i for i in range(source_count) if remainder[i])
        for i, j in edges:
            if i == source and remainder[j]:
                next_remainder = list(remainder)
                next_remainder[i] -= 1
                next_remainder[j] -= 1
                if match(tuple(next_remainder)):
                    return True
        return False

    return match(dims)


def candidates():
    for graph in graphs():
        source, target = [sorted(side) for side in endpoints(graph)]
        source_count = len(source)
        edges = [(source.index((x, y)), source_count+target.index((x+SHIFTS[a][0], y+SHIFTS[a][1])))
                 for x, y, a in graph]
        for ds, dt in product(compositions(5, len(source)), compositions(5, len(target))):
            dims = ds+dt
            if max(dims) <= 2:
                continue
            euler = sum(d*d for d in dims) - sum(dims[i]*dims[j] for i, j in edges)
            if euler <= 1 and supports_matching(edges, dims, source_count):
                assert max(dims) == 3 and euler == 1
                yield graph, dims, edges, source_count


def generically_decomposes(dims, edges):
    neighbors = [set() for _ in dims]
    for i, j in edges:
        neighbors[i].add(j)
        neighbors[j].add(i)
    large = [i for i, d in enumerate(dims) if d > 1]
    if len(large) != 2:
        return False
    i, j = sorted(large, key=lambda k: dims[k], reverse=True)
    if j not in neighbors[i]:
        return False
    if dims[j] == 3:
        leaves = (neighbors[i] | neighbors[j]) - {i, j}
        return len(leaves) == 4 and all(len(neighbors[k]) == 1 for k in leaves)
    # A doubled vertex on the hexagon adjacent to the triple vertex, which has a leaf.
    return (len(edges) == len(dims) == 7 and len(neighbors[i]) == 3
            and len(neighbors[j]) == 2 and
            any(len(neighbors[k]) == 1 for k in neighbors[i] - {j}))


def coordinate_indices(dimensions):
    start, result = 0, []
    for size in dimensions:
        result.append(range(start, start+size))
        start += size
    return result


def graded_endomorphism_rank(edges, dims, blocks):
    coordinates = coordinate_indices([size**2 for size in dims])
    entries = {}
    row = 0
    for (i, j), block in zip(edges, blocks):
        m, n = dims[j], dims[i]
        for r, c in product(range(m), range(n)):
            for k in range(m):
                if block[k, c]:
                    entries[row, coordinates[j][r*m+k]] = s.ZZ(int(block[k, c]))
            for k in range(n):
                if block[r, k]:
                    entries[row, coordinates[i][k*n+c]] = s.ZZ(-int(block[r, k]))
            row += 1
    dimension = sum(size**2 for size in dims)
    return DomainMatrix.from_dok(entries, (row, dimension), s.ZZ).rank()


def open_orbit_models():
    rng = Random(1)
    excluded, representatives = 0, []
    for graph, dims, edges, source_count in candidates():
        if generically_decomposes(dims, edges):
            excluded += 1
            continue
        for _ in range(20):
            blocks = [s.Matrix(dims[j], dims[i], [rng.randint(-9, 9)
                                                 for _ in range(dims[i]*dims[j])])
                      for i, j in edges]
            if graded_endomorphism_rank(edges, dims, blocks) == sum(d*d for d in dims)-1:
                break
        else:
            raise AssertionError(('No certified open orbit representative', graph, dims))

        coordinates = coordinate_indices(dims[:source_count]) + coordinate_indices(dims[source_count:])
        entries = [(arrow, row, col, block[r, c])
                   for (_, _, arrow), (i, j), block in zip(graph, edges, blocks)
                   for r, row in enumerate(coordinates[j])
                   for c, col in enumerate(coordinates[i]) if block[r, c]]
        assert s.SparseMatrix(5, 5, {(row, col): value for _, row, col, value in entries}).det() != 0
        representatives.append(entries)
    assert excluded == 15 and len(representatives) == 60
    return representatives


def main():
    representatives = open_orbit_models()
    print('75 weighted supports: 15 generically decomposable; 60 certified open orbit representatives.')
    for name, first in first_nets():
        ranks = Counter()
        for entries in representatives:
            values = {(5*i+r, 5*j+c): s.ZZ(int(m*value))
                      for a, r, c, value in entries for i, j, m in first[a]}
            phi = DomainMatrix.from_dok(values, (25, 25), s.ZZ)
            if phi.rank() == 18:
                ranks[second_rigidity_rank(first, phi)] += 1
        assert max(ranks, default=0) <= 21
        print(name, 'rank-18 open orbits:', sum(ranks.values()),
              'maximum second rigidity rank:', max(ranks, default=0), flush=True)


if __name__ == '__main__':
    main()
