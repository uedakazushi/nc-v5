#!/usr/bin/env python3
"""Finite torus supports and open-orbit tests for (vw, u^2 w)."""

from collections import Counter
from itertools import product
from random import Random

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_diagonal_large_weights import (
    compositions, coordinate_indices, graded_endomorphism_rank, supports_matching,
)
from check_diagonal_thin_completions import second_rigidity_rank
from check_linear_kernel_incidence import K, U, V, W

def support_pairs():
    shifts = (0, 1, 2)
    level = {((0,), ())}
    while level:
        yield from sorted(level)
        next_level = set()
        for x, y in level:
            if len(y)<5:
                for i in x:
                    for j in shifts:
                        if i+j not in y:
                            next_level.add((x,tuple(sorted((*y,i+j)))))
            if len(x)<5:
                for i in y:
                    for j in shifts:
                        if i-j not in x:
                            offset=min(0,i-j)
                            next_level.add((tuple(k-offset for k in sorted((*x,i-j))),
                                     tuple(k-offset for k in y)))
        level = next_level

def candidates():
    for x, y in support_pairs():
        if not y:
            continue
        edges = tuple((i, j+len(x)) for i, left in enumerate(x)
                      for j, right in enumerate(y) if 0 <= right-left <= 2)
        for dx, dy in product(compositions(5, len(x)), compositions(5, len(y))):
            d = dx + dy
            euler = sum(z*z for z in d) - sum(d[i]*d[j] for i, j in edges)
            if euler > 1:
                continue
            k = sum(r*dr for r, dr in zip(y, dy)) - sum(l*dl for l, dl in zip(x, dx))
            if not 0 < k < 10 or not supports_matching(edges, d, len(x)):
                continue
            yield x, y, d, edges, k, euler
def first_coefficients():
    extension = s.Matrix([[0, W], [W, 0], [0, 0]])
    quotient = s.Matrix([[U, W], [0, V]])
    matrix = K.row_join(extension).col_join(s.zeros(2, 3).row_join(quotient))
    return [[(i, j, int(value)) for (i, j), value in s.SparseMatrix(matrix.diff(z)).todok().items()]
            for z in (U, V, W)]


def reflection_excludes_schur(dims, edges):
    """Apply dimension-decreasing sink/source reflections on dense open loci."""
    dims = list(dims)
    edges = list(edges)
    while True:
        active = [i for i, dimension in enumerate(dims) if dimension]
        if len(active) == 1:
            return dims[active[0]] != 1
        for i in active:
            incoming = [j for j, k in edges if k == i]
            outgoing = [k for j, k in edges if j == i]
            if incoming and outgoing:
                continue
            total = sum(dims[j] for j in incoming + outgoing)
            if dims[i] > total:
                return True
            reflected = total - dims[i]
            if reflected < dims[i]:
                dims[i] = reflected
                edges = [(j, k) if i not in (j, k) else (k, j)
                         for j, k in edges if dims[j] and dims[k]]
                break
        else:
            return False


def hom_rank(source, target, edges, source_blocks, target_blocks):
    """Rank of the equations for maps between two graded representations."""
    coordinates = coordinate_indices([a*b for a, b in zip(source, target)])
    entries = {}
    row = 0
    for (i, j), A, B in zip(edges, source_blocks, target_blocks):
        for r, c in product(range(target[j]), range(source[i])):
            for k in range(source[j]):
                if A[k, c]:
                    entries[row, coordinates[j][r*source[j]+k]] = s.ZZ(int(A[k, c]))
            for k in range(target[i]):
                if B[r, k]:
                    entries[row, coordinates[i][k*source[i]+c]] = s.ZZ(-int(B[r, k]))
            row += 1
    return DomainMatrix.from_dok(entries, (row, sum(a*b for a, b in zip(source, target))),
                                 s.ZZ).rank()


def generic_decomposition(dims, edges):
    """Find a decomposition whose two off-diagonal Ext groups vanish."""
    rng = Random(2)
    for left in product(*(range(size+1) for size in dims)):
        right = tuple(size-a for size, a in zip(dims, left))
        if not any(left) or left >= right:
            continue
        lr = sum(left[i]*right[j] for i, j in edges)
        rl = sum(right[i]*left[j] for i, j in edges)
        if max(lr, rl) > sum(a*b for a, b in zip(left, right)):
            continue
        L, R = ([s.Matrix(d[j], d[i], [rng.randint(-9, 9) for _ in range(d[i]*d[j])])
                 for i, j in edges] for d in (left, right))
        if hom_rank(left, right, edges, L, R) == lr and hom_rank(right, left, edges, R, L) == rl:
            return True
    return False


def generic_end_dimension(dims, edges):
    """Normalize invertible square blocks on a forest before computing rank."""
    groups = list(range(len(dims)))
    remaining = []
    for i, j in edges:
        if dims[i] == dims[j] and groups[i] != groups[j]:
            old, new = groups[j], groups[i]
            groups = [new if value == old else value for value in groups]
        else:
            remaining.append((i, j))
    roots = sorted(set(groups))
    width = sum(dims[root]**2 for root in roots)
    by_root = dict(zip(roots, coordinate_indices([dims[root]**2 for root in roots])))
    coordinates = [by_root[root] for root in groups]
    equations = s.MutableSparseMatrix(sum(dims[i]*dims[j] for i, j in remaining), width, {})
    row = 0
    for edge, (i, j) in enumerate(remaining):
        m, n = dims[j], dims[i]
        block = s.Matrix(m, n, s.symbols(f"x{edge}_0:{m*n}"))
        source = slice(coordinates[i].start, coordinates[i].stop)
        target = slice(coordinates[j].start, coordinates[j].stop)
        rows = slice(row, row+m*n)
        equations[rows, source] = -s.kronecker_product(block, s.eye(n))
        equations[rows, target] += s.kronecker_product(s.eye(m), block.T)
        row += m*n
    rank = len(DomainMatrix.from_Matrix(equations).to_sparse().rref(method="FF")[1])
    return width - rank


def open_orbit_test(x, y, dims, edges, first, rng):
    """Certify the open orbit by an exact graded endomorphism rank."""
    for _ in range(8):
        blocks = [s.Matrix(dims[j], dims[i], [rng.randint(-9, 9)
                                             for _ in range(dims[i]*dims[j])])
                  for i, j in edges]
        if graded_endomorphism_rank(edges, dims, blocks) == sum(d*d for d in dims)-1:
            break
    else:
        if reflection_excludes_schur(dims, edges):
            return "Schur exclusion"
        if generic_decomposition(dims, edges):
            return "decomposition exclusion"
        if generic_end_dimension(dims, edges) > 1:
            return "symbolic exclusion"
        return "no representative"

    count = len(x)
    coordinates = coordinate_indices(dims[:count]) + coordinate_indices(dims[count:])
    arrows = (2, 0, 1)  # Weight order w, u, v in the coefficient order u, v, w.
    values = {}
    for (i, j), block in zip(edges, blocks):
        arrow = arrows[y[j-count]-x[i]]
        for r, row in enumerate(coordinates[j]):
            for c, column in enumerate(coordinates[i]):
                for a, b, coefficient in first[arrow]:
                    values[5*a+row, 5*b+column] = s.ZZ(int(coefficient*block[r, c]))
    phi = DomainMatrix.from_dok(values, (25, 25), s.ZZ)
    if phi.rank() != 18:
        return "incidence exclusion"
    if second_rigidity_rank(first, phi) < 26:
        return "rigidity exclusion"
    return "open orbit remaining"


def main():
    first = first_coefficients()
    rng = Random(1)
    support_counts = Counter()
    remaining = Counter()
    tests = Counter()
    for x, y, dims, edges, _, euler in candidates():
        support_counts[euler] += 1
        if euler == 1:
            tests[open_orbit_test(x, y, dims, edges, first, rng)] += 1
        elif not reflection_excludes_schur(dims, edges) and not generic_decomposition(dims, edges):
            remaining[euler] += 1
    assert support_counts == {-3: 11, -2: 54, -1: 169, 0: 406, 1: 627}, support_counts
    assert tests == {
        "Schur exclusion": 154, "decomposition exclusion": 136, "symbolic exclusion": 21,
        "incidence exclusion": 254, "rigidity exclusion": 62,
    }, tests
    assert remaining == {-3: 11, -2: 54, -1: 166, 0: 366}, remaining
    print("Euler counts:", dict(sorted(support_counts.items())), flush=True)
    print("Euler-one exclusions:", dict(tests), flush=True)
    print("Remaining:", dict(sorted(remaining.items())), flush=True)


if __name__ == "__main__":
    main()
