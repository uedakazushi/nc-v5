#!/usr/bin/env python3
"""Exact checks for repeated diagonal weights whose nonzero blocks all have rank one."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_diagonal_thin_completions import (
    SHIFTS, endpoints, first_nets, incidence, minor_at_rank_nineteen,
    second_rigidity_rank, support_trees,
)


def graphs():
    supports = set()
    for edge_count in range(5, 9):
        for tree in support_trees(edge_count):
            source, target = endpoints(tree)
            allowed = {(x, y, arrow) for x, y in source
                       for arrow, (dx, dy) in enumerate(SHIFTS) if (x+dx, y+dy) in target}
            extras = allowed.difference(tree)
            assert len(extras) <= 1
            if min(len(source), len(target)) < 3:
                continue
            supports.add(tree)
            if extras:
                supports.add(tuple(sorted((*tree, *extras))))
    return sorted(supports)


def directions(degree):
    if degree == 2:
        return ((0, 1),)
    assert degree == 3
    return ((0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2))


def coordinate_indices(weights, doubled):
    result = {}
    next_index = 0
    for weight in weights:
        size = 2 if weight in doubled else 1
        result[weight] = tuple(range(next_index, next_index+size))
        next_index += size
    assert next_index == 5
    return result


def normalize_edges(graph, ends, source_indices, target_indices, vertex_labels):
    edge_labels = {}
    magnitude_groups = {}
    for vertex, (incidence_indices, labels) in vertex_labels.items():
        magnitude_groups[vertex] = 1 if 2 in labels else 2
        for i, label in zip(incidence_indices, labels):
            edge_labels.setdefault(i, []).append((vertex, label))
    nodes = [
        (side, point, group)
        for side, vertices in enumerate((source_indices, target_indices))
        for point in vertices for group in range(magnitude_groups.get((side, point), 1))
    ]
    components = {node: {node} for node in nodes}
    constant, variable = [], []
    free_arrows = 0
    for i, ((_, _, arrow), (a, b)) in enumerate(zip(graph, ends)):
        rows, columns = target_indices[b], source_indices[a]
        start, end = (0, a, 0), (1, b, 0)
        for vertex, label in edge_labels.get(i, ()):
            group = label if magnitude_groups[vertex] == 2 else 0
            if vertex[0] == 0:
                start = (0, a, group)
                if label != 2:
                    columns = (columns[label],)
            else:
                end = (1, b, group)
                if label != 2:
                    rows = (rows[label],)
        entries = [(arrow, row, column) for row, column in product(rows, columns)]
        if components[start] == components[end]:
            free_arrows += 1
            variable.extend(entries)
        else:
            joined = components[start] | components[end]
            for node in joined:
                components[node] = joined
            constant.extend(entries)
    if len(next(iter(components.values()))) == len(components):
        assert free_arrows <= 1
        yield tuple(sorted(constant)), tuple(sorted(variable))


def models_for_support(graph):
    source, target = (sorted(vertices) for vertices in endpoints(graph))
    ends = [((x, y), (x+SHIFTS[arrow][0], y+SHIFTS[arrow][1])) for x, y, arrow in graph]
    for doubled_source, doubled_target in product(combinations(source, 5-len(source)),
                                                  combinations(target, 5-len(target))):
        doubled = [(side, point) for side, vertices in enumerate((doubled_source, doubled_target))
                   for point in vertices]
        incident = {vertex: [i for i, pair in enumerate(ends) if pair[vertex[0]] == vertex[1]]
                    for vertex in doubled}
        if any(len(indices) < 2 for indices in incident.values()):
            continue
        # Orbit dimension cannot exceed the dimension of the rank-one block stratum.
        euler = (len(source) + len(target) - len(graph)
                 + sum(3-len(indices) for indices in incident.values()))
        if euler > 1:
            continue
        source_indices = coordinate_indices(source, doubled_source)
        target_indices = coordinate_indices(target, doubled_target)
        for labels in product(*(directions(len(incident[vertex])) for vertex in doubled)):
            vertex_labels = {vertex: (incident[vertex], labels[i])
                             for i, vertex in enumerate(doubled)}
            yield from normalize_edges(graph, ends, source_indices, target_indices, vertex_labels)


def model_determinant(constant, variable, z):
    matrix = s.zeros(5)
    for _, row, col in constant:
        matrix[row, col] = 1
    for _, row, col in variable:
        matrix[row, col] = z
    return matrix.det()


def check_candidate(first, constant, variable, z):
    if not variable:
        matrix = incidence(first, constant)
        if matrix.rank() != 18:
            return None
        return second_rigidity_rank(first, matrix)

    matrix = incidence(first, constant).to_Matrix()
    for arrow, row, column in variable:
        for i, j, coefficient in first[arrow]:
            matrix[5*i+row, 5*j+column] = coefficient*z
    minor = minor_at_rank_nineteen(matrix)
    if minor is None:
        # The sole free edge moves inside any nonempty rank-18 locus.
        return None
    factors = {f for f, _ in s.factor_list(minor, z)[1]}
    assert factors <= {z, z-1, z+1}, factors
    ranks = []
    for value in (1, -1):
        if minor.subs(z, value) != 0 or model_determinant(constant, variable, value) == 0:
            continue
        specialized = DomainMatrix.from_Matrix(matrix.subs(z, value))
        if specialized.rank() == 18:
            ranks.append(second_rigidity_rank(first, specialized))
    return max(ranks, default=None)


def main():
    z = s.Symbol('z')
    supports = graphs()
    support_counts = Counter(map(len, supports))
    assert support_counts == {5: 75, 6: 275, 7: 816, 8: 2301, 9: 108}
    print('Supports:', dict(sorted(support_counts.items())), flush=True)
    models = set(model for support in supports for model in models_for_support(support))
    models = {model for model in models if model_determinant(*model, z) != 0}
    model_counts = Counter(bool(v) for _, v in models)
    assert model_counts == {False: 2544, True: 165}
    print('Normalized models with nonzero determinant:', dict(model_counts), flush=True)
    for name, first in first_nets():
        ranks = Counter()
        for constant, variable in sorted(models):
            rank = check_candidate(first, constant, variable, z)
            if rank is not None:
                ranks[rank] += 1
        print(name, 'rank-18 fixed cases:', sum(ranks.values()),
              'maximum second rigidity rank:', max(ranks, default=0), flush=True)
        assert max(ranks, default=0) < 26


if __name__ == '__main__':
    main()
