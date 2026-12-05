#!/usr/bin/env python3
"""Exact rank tests for multiplicity-free supports under the diagonal torus."""

import argparse
from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_jordan_split_singular import arrow_stabilizer
from check_linear_kernel_extensions import (
    CROSS_Q, JORDAN_Q, K, SPLIT_Q, U, V, W, VARIABLES, cross_lift,
    jordan_lift, split_lift, split_representatives,
)

SHIFTS = ((0, 0), (1, 0), (0, 1))
EXPECTED_LEVELS = (3, 6, 14, 36, 99, 280, 810, 2274, 4554)


def endpoints(edges):
    source = {(x, y) for x, y, _ in edges}
    target = {(x + SHIFTS[arrow][0], y + SHIFTS[arrow][1]) for x, y, arrow in edges}
    return source, target


def translation_class(edges):
    min_x = min(x for x, _, _ in edges)
    min_y = min(y for _, y, _ in edges)
    return tuple(sorted((x-min_x, y-min_y, arrow) for x, y, arrow in edges))


def support_trees(edge_count=9):
    level = {((0, 0, arrow),) for arrow in range(3)}
    counts = [len(level)]
    for _ in range(edge_count-1):
        following = set()
        for edges in level:
            source, target = endpoints(edges)
            if len(target) < 5:
                for x, y in source:
                    for arrow, (dx, dy) in enumerate(SHIFTS):
                        if (x+dx, y+dy) not in target:
                            following.add(translation_class((*edges, (x, y, arrow))))
            if len(source) < 5:
                for x, y in target:
                    for arrow, (dx, dy) in enumerate(SHIFTS):
                        if (x-dx, y-dy) not in source:
                            following.add(translation_class((*edges, (x-dx, y-dy, arrow))))
        level = following
        counts.append(len(level))
    assert tuple(counts) == EXPECTED_LEVELS[:edge_count]
    return sorted(level)


def cyclic_supports(trees):
    supports = {}
    for tree in trees:
        source, target = endpoints(tree)
        allowed = {(x, y, arrow) for x, y in source
                   for arrow, (dx, dy) in enumerate(SHIFTS) if (x+dx, y+dy) in target}
        available = sorted(allowed.difference(tree))
        for count in range(1, len(available)+1):
            for extra in combinations(available, count):
                graph = tuple(sorted((*tree, *extra)))
                supports.setdefault(graph, tuple(indexed_edge(graph, edge) for edge in extra))
    assert Counter(len(extra) for extra in supports.values()) == {1: 300, 2: 3}
    return supports


def indexed_edges(edges):
    source, target = (sorted(vertices) for vertices in endpoints(edges))
    return [(arrow, target.index((x+SHIFTS[arrow][0], y+SHIFTS[arrow][1])),
             source.index((x, y))) for x, y, arrow in edges]


def indexed_edge(edges, edge):
    return indexed_edges(edges)[edges.index(edge)]


def has_perfect_matching(edges):
    source, target = set(range(5)), set(range(5))
    while source:
        from_source = {p: [] for p in source}
        from_target = {p: [] for p in target}
        for _, row, column in edges:
            if row in target and column in source:
                from_source[column].append(row)
                from_target[row].append(column)
        if any(not neighbors for neighbors in (*from_source.values(), *from_target.values())):
            return False
        # Every leaf edge of this forest is forced in a perfect matching.
        leaf = next(((column, rows[0]) for column, rows in from_source.items() if len(rows) == 1),
                    None)
        if leaf is None:
            leaf = next((columns[0], row) for row, columns in from_target.items() if len(columns) == 1)
        source.remove(leaf[0])
        target.remove(leaf[1])
    return True


def first_nets():
    fs, gs = split_representatives()
    representatives = [
        ('J4', jordan_lift(U*V, 0), JORDAN_Q),
        ('J6', jordan_lift(V**2, 0), JORDAN_Q),
        *((f'S{i}{j}', split_lift(fs[i], gs[j]), SPLIT_Q)
          for i, j in ((0, 1), (0, 2), (1, 1), (1, 2), (2, 2))),
        ('X', cross_lift(W**2, -W**3), CROSS_Q),
    ]
    for name, extension, quotient in representatives:
        first = K.row_join(extension).col_join(s.zeros(2, 3).row_join(quotient))
        arrows = s.Matrix.hstack(*(s.Matrix(list(a)) for a in arrow_stabilizer(first)))
        assert all(arrows.row_join(s.eye(9)[:, i]).rank() == arrows.rank() for i in (0, 4, 8))
        coefficients = [first.diff(z) for z in VARIABLES]
        assert all(value.is_Integer for matrix in coefficients for value in matrix)
        support = [[(i, j, int(matrix[i, j]))
                    for i, j in product(range(5), repeat=2) if matrix[i, j]]
                   for matrix in coefficients]
        yield name, support


def incidence(first, edges):
    entries = {(5*i+row, 5*j+column): s.ZZ(coefficient)
               for arrow, row, column in edges for i, j, coefficient in first[arrow]}
    # Each source-target pair supports at most one arrow, so these indices are distinct.
    return DomainMatrix.from_dok(entries, (25, 25), s.ZZ)


def second_rigidity_rank(first, matrix):
    left = matrix.transpose().nullspace().to_list()
    right = matrix.nullspace().to_list()
    left_support = [[[(k, int(vec[5*i+r])) for k, vec in enumerate(left) if vec[5*i+r]]
                     for r in range(5)] for i in range(5)]
    right_support = [[[(k, int(vec[5*i+c])) for k, vec in enumerate(right) if vec[5*i+c]]
                      for c in range(5)] for i in range(5)]
    entries = {}
    for arrow, support in enumerate(first):
        for row, column in product(range(5), repeat=2):
            normal = [0]*49
            for i, j, coefficient in support:
                for a, x in left_support[i][row]:
                    for b, y in right_support[j][column]:
                        normal[7*a+b] += coefficient*x*y
            variable = 25*arrow+5*row+column
            entries.update({(i, variable): s.ZZ(value) for i, value in enumerate(normal) if value})
    return DomainMatrix.from_dok(entries, (49, 75), s.ZZ).rank()


def minor_at_rank_nineteen(matrix):
    columns = DomainMatrix.from_Matrix(matrix).rref()[1]
    if len(columns) <= 18:
        return None
    columns = columns[:19]
    rows = DomainMatrix.from_Matrix(matrix[:, columns].T).rref()[1]
    minor = DomainMatrix.from_Matrix(matrix[rows, columns])
    return minor.domain.to_sympy(minor.det())


def variable_support(first, edges, extra, parameters):
    matrix = incidence(first, edges).to_Matrix()
    for (arrow, row, column), parameter in zip(extra, parameters):
        for i, j, coefficient in first[arrow]:
            matrix[5*i+row, 5*j+column] = parameter*coefficient
    return matrix


def check_cyclic_support(first, edges, extra):
    z, w = s.symbols('z w')
    if len(extra) == 1:
        matrix = variable_support(first, edges, extra, (z,))
        minor = minor_at_rank_nineteen(matrix)
        if minor is None:
            # At a rank-18 point the free arrow can move in the rank-18 locus.
            return None
        factors = {factor for factor, _ in s.factor_list(minor, z)[1]}
        assert factors <= {z, z-1}
    else:
        matrix = variable_support(first, edges, extra, (z, w))
        minor = minor_at_rank_nineteen(matrix)
        assert minor is not None
        factors = {factor for factor, _ in s.factor_list(minor, z, w)[1]}
        assert factors <= {z, w, z-1, w-1, z-w}
        for substitution, parameter in (({z: 1}, w), ({w: 1}, z), ({w: z}, z)):
            line_minor = minor_at_rank_nineteen(matrix.subs(substitution))
            assert line_minor is not None
            assert {factor for factor, _ in s.factor_list(line_minor, parameter)[1]} <= {
                parameter, parameter-1,
            }

    fixed = incidence(first, edges)
    fixed_rank = fixed.rank()
    if len(extra) == 2:
        assert fixed_rank != 18
    if fixed_rank == 18:
        rank = second_rigidity_rank(first, fixed)
        assert rank < 26
        return rank
    return None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--first', help='restrict verification to a single named first net')
    args = parser.parse_args()
    trees = support_trees()
    cyclic = cyclic_supports(trees)
    models = [indexed_edges(tree) for tree in trees]
    models = [edges for edges in models if has_perfect_matching(edges)]
    assert len(models) == 3732
    tested = 0
    for name, first in first_nets():
        if args.first is not None and name != args.first:
            continue
        incidence_ranks = Counter()
        rigidity_ranks = Counter()
        for edges in models:
            if name.startswith('S') and any(sum(edge[0] == i for edge in edges) == 5 for i in (0, 1)):
                continue
            matrix = incidence(first, edges)
            rank = matrix.rank()
            incidence_ranks[rank] += 1
            if rank == 18:
                rigidity_ranks[second_rigidity_rank(first, matrix)] += 1
        print(name, 'rank 18:', incidence_ranks[18],
              'maximum second rigidity rank:', max(rigidity_ranks), flush=True)
        assert max(rigidity_ranks) < 26
        cyclic_ranks = Counter()
        for support, extra in cyclic.items():
            edges = indexed_edges(support)
            if name.startswith('S') and any(sum(edge[0] == i for edge in edges) == 5 for i in (0, 1)):
                continue
            rank = check_cyclic_support(first, edges, extra)
            if rank is not None:
                cyclic_ranks[rank] += 1
        print(name, 'cyclic rank-18 specializations:', sum(cyclic_ranks.values()),
              'maximum second rigidity rank:', max(cyclic_ranks, default=0), flush=True)
        tested += 1
    assert tested == (8 if args.first is None else 1)


if __name__ == '__main__':
    main()
