#!/usr/bin/env python3
"""Exact certificates for diagonal weights of dimension at most two with invertible blocks."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_diagonal_rank_one_blocks import coordinate_indices, graphs
from check_diagonal_thin_completions import (
    SHIFTS, endpoints, first_nets, minor_at_rank_nineteen, second_rigidity_rank,
)

A, B, C, Z = s.symbols('a b c z')
LINE_PARAMETERS = (A, B, C)


def line_partitions(count):
    partitions = ((),)
    for _ in range(count):
        partitions = tuple((*p, j) for p in partitions for j in range(max(p, default=-1)+2))
    return [p for p in partitions if max(p, default=-1) >= 1]


def identify(nodes, edges):
    components = {node: {node} for node in nodes}
    for source, target in edges:
        joined = components[source] | components[target]
        for node in joined:
            components[node] = joined
    return {node: min(component) for node, component in components.items()}


def normalize_arrows(graph, edges, doubled, indices, isomorphisms):
    source_indices, target_indices = indices
    vertices = [*((0, point) for point in source_indices),
                *((1, point) for point in target_indices)]
    clusters = identify(vertices, [edges[i] for i in isomorphisms])
    flags = {cluster: [] for cluster in sorted({clusters[point] for point in doubled})}
    for i, edge in enumerate(edges):
        if i not in isomorphisms:
            for side, vertex in enumerate(edge):
                if clusters[vertex] in flags:
                    flags[clusters[vertex]].append((i, side))

    for partitions in product(*(line_partitions(len(group)) for group in flags.values())):
        labels = {}
        gauges = {}
        parameter_count = 0
        for (cluster, group), partition in zip(flags.items(), partitions):
            distinct = max(partition)+1
            points = [(1, 0), (0, 1), (1, 1)]
            for _ in range(3, distinct):
                points.append((1, LINE_PARAMETERS[parameter_count]))
                parameter_count += 1
            gauges[cluster] = 2 if distinct == 2 else 1
            for (i, side), label in zip(group, partition):
                x, y = points[label]
                # A source flag is the kernel line of the covector.
                coordinates = (-y, x) if side == 0 else (x, y)
                sheet = (1-label if side == 0 else label) if distinct == 2 else 0
                labels[i, side] = coordinates, sheet

        nodes = [(cluster, sheet) for cluster in set(clusters.values())
                 for sheet in range(gauges.get(cluster, 1))]
        components = {node: {node} for node in nodes}
        entries = []
        free_arrows = 0
        for i, ((source, target), (_, _, arrow)) in enumerate(zip(edges, graph)):
            columns = source_indices[source[1]]
            rows = target_indices[target[1]]
            if i in isomorphisms:
                entries.extend((arrow, row, col, s.Integer(1)) for row, col in zip(rows, columns))
                continue
            covector, source_sheet = labels.get((i, 0), ((1,), 0))
            vector, target_sheet = labels.get((i, 1), ((1,), 0))
            start = (clusters[source], source_sheet)
            end = (clusters[target], target_sheet)
            if components[start] == components[end]:
                scale = Z
                free_arrows += 1
            else:
                scale = 1
                joined = components[start] | components[end]
                for node in joined:
                    components[node] = joined
            entries.extend((arrow, row, col, s.sympify(scale*x*y))
                           for row, x in zip(rows, vector) for col, y in zip(columns, covector)
                           if x and y)
        if len(next(iter(components.values()))) == len(components):
            assert free_arrows <= 1
            yield tuple(sorted(entries))


def models_for_support(graph):
    source, target = (sorted(weights) for weights in endpoints(graph))
    edges = [((0, (x, y)), (1, (x+SHIFTS[arrow][0], y+SHIFTS[arrow][1])))
             for x, y, arrow in graph]
    for ds, dt in product(combinations(source, 5-len(source)), combinations(target, 5-len(target))):
        doubled = {(0, point) for point in ds} | {(1, point) for point in dt}
        possible = [i for i, (a, b) in enumerate(edges) if a in doubled and b in doubled]
        dimensions = [3-len([edge for edge in edges if vertex in edge]) for vertex in doubled]
        if not possible:
            continue
        indices = coordinate_indices(source, ds), coordinate_indices(target, dt)
        for count in range(1, len(possible)+1):
            # The ambient dimension here respects the prescribed ranks of the blocks.
            euler = len(source)+len(target)-len(edges)+sum(dimensions)-count
            if euler > 1:
                continue
            for isomorphisms in combinations(possible, count):
                yield from normalize_arrows(graph, edges, doubled, indices, isomorphisms)


def determinant(entries, selected=None):
    return s.SparseMatrix(5, 5, {
        (row, col): value for arrow, row, col, value in entries
        if selected is None or arrow == selected
    }).det()


def fixed_rigidity(first, matrix):
    exact = DomainMatrix.from_Matrix(matrix)
    if exact.rank() != 18:
        return None
    return second_rigidity_rank(first, exact.clear_denoms()[1])


def fixed_specializations(first, matrix, det, variables, minor):
    variable, = variables
    factors = {factor for factor, _ in s.factor_list(minor, variable)[1]}
    assert factors <= {variable, variable-1, variable+1}
    values = (-1, 1) if variable == Z else (-1,)
    for value in values:
        if minor.subs(variable, value) == 0 and det.subs(variable, value) != 0:
            yield fixed_rigidity(first, matrix.subs(variable, value))


def check_model(first, entries, det):
    matrix = s.SparseMatrix(25, 25, {(5*i+r, 5*j+c): coefficient*value
                                    for arrow, r, c, value in entries
                                    for i, j, coefficient in first[arrow]})
    variables = set().union(*(value.free_symbols for _, _, _, value in entries))
    if not variables:
        yield fixed_rigidity(first, matrix)
        return
    minor = minor_at_rank_nineteen(matrix)
    if minor is None:
        # The rank-18 locus is open in the normal-form family.
        return
    if len(variables) == 1:
        yield from fixed_specializations(first, matrix, det, variables, minor)
        return

    assert variables == {A, Z}
    factors = {factor for factor, _ in s.factor_list(minor, A, Z)[1]}
    curves = factors.difference({A, A-1, Z})
    assert curves <= {Z-1, Z+1, A*Z-Z-1, A*Z+1}
    for factor in curves:
        value, = s.solve(factor, Z)
        curve_matrix = matrix.subs(Z, value).applyfunc(s.cancel)
        curve_minor = minor_at_rank_nineteen(curve_matrix)
        if curve_minor is not None:
            numerator, denominator = s.cancel(curve_minor).as_numer_denom()
            for polynomial in (numerator, denominator):
                assert {f for f, _ in s.factor_list(polynomial, A)[1]} <= {A, A-1}
        # Otherwise any rank-18 point moves along this curve with A as coordinate.


def main():
    models = {model for graph in graphs() for model in models_for_support(graph)}
    models = {model: value for model in models if (value := determinant(model)) != 0}
    counts = Counter(len(set().union(*(v.free_symbols for _, _, _, v in model))) for model in models)
    assert counts == {0: 1674, 1: 228, 2: 6}
    print('Nonzero determinant models by parameter count:', dict(sorted(counts.items())), flush=True)
    for name, first in first_nets():
        ranks = Counter()
        for model, det in models.items():
            if name.startswith('S') and any(determinant(model, arrow) != 0 for arrow in (0, 1)):
                continue
            for rank in check_model(first, model, det):
                if rank is not None:
                    ranks[rank] += 1
        assert max(ranks, default=0) < 26
        print(name, 'rank-18 fixed cases:', sum(ranks.values()),
              'maximum second rigidity rank:', max(ranks, default=0), flush=True)


if __name__ == '__main__':
    main()
