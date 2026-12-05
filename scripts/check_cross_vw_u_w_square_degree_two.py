#!/usr/bin/env python3
"""Exclude degree-two charts with a forced direct summand."""

from itertools import product

import sympy as s

from check_cross_vw_u_square_w_graded import generic_block_rank
from check_cross_vw_u_w_square import (
    candidates, first_coefficients, generic_decomposition, graded_rank_cases,
    reflection_excludes_schur,
)

ARROW_WEIGHTS = (1, 1, 0)


def graded_cases():
    first = first_coefficients()
    for source, target, dims, edges, degree, _ in candidates():
        if degree != 2 or reflection_excludes_schur(dims, edges):
            continue
        if generic_decomposition(dims, edges):
            continue
        split = len(source)
        x = tuple(a for a, n in zip(source, dims[:split]) for _ in range(n))
        y = tuple(b for b, n in zip(target, dims[split:]) for _ in range(n))
        _, blocks, distributions = graded_rank_cases(
            x, y, first, first_source=(1, 1, 0, 1, 2),
            first_target=(1, 1, 2, 2, 3), arrow_weights=ARROW_WEIGHTS,
            symbolic_bounds=False,
        )
        if distributions:
            (ranks,) = distributions
            yield x, y, {
                degree: (block, rank) for (degree, block), rank in zip(blocks.items(), ranks)
            }


def arrow_matrix(source, target, arrow):
    return s.Matrix(5, 5, lambda i, j: (
        s.Symbol(f"n{arrow}_{5*i+j}") if target[i]-source[j] == ARROW_WEIGHTS[arrow] else 0
    ))


def rank_charts(source, target, arrows):
    u, v, w = s.symbols("u v w")
    levels = sorted(set(source) & set(target))
    for ranks in product(*(range(min(source.count(a), target.count(a))+1) for a in levels)):
        if sum(ranks) < 3:
            continue
        by_level = dict(zip(levels, ranks))
        normal = s.zeros(5)
        for level, rank in by_level.items():
            rows = [i for i, a in enumerate(target) if a == level]
            cols = [j for j, a in enumerate(source) if a == level]
            for i, j in zip(rows[:rank], cols[:rank]):
                normal[i, j] = 1
        if (u*arrows[0] + v*arrows[1] + w*normal).det(method="domain-ge") != 0:
            yield ranks, by_level, normal


def direct_summand_side(source, target, arrows, blocks, w_ranks):
    top = max(target)
    if top not in source and target.count(top) == 1 and source.count(top-1) == 2:
        row = target.index(top)
        cols = [j for j, a in enumerate(source) if a == top-1]
        u, v = [arrow.extract([row], cols) for arrow in arrows[:2]]
        block, rank = blocks[1-top]
        rows = sorted({i for i, _ in block})
        columns = sorted({j for _, j in block})
        actual = s.Matrix([[block.get((i, j), 0) for j in columns] for i in rows])
        assert actual == v.col_join(-u) and rank == 1
        if w_ranks[top-1] == 1:
            return "top"

    bottom = min(source)
    if bottom not in target and source.count(bottom) == 1 and target.count(bottom+1) == 2:
        col = source.index(bottom)
        rows = [i for i, b in enumerate(target) if b == bottom+1]
        v = arrows[1].extract(rows, [col])
        block, rank = blocks[2-bottom]
        assert set(block.values()) == set(v) and rank == 0
        if w_ranks[bottom+1] == 1:
            return "bottom"
    return "remaining"



def check_full_bottom_chart(source, target, arrows, blocks, normal):
    """Check the affine family after normalizing the nonzero bottom u arrow."""
    subs = {value: normal[i, j]
            for (i, j), value in s.SparseMatrix(arrow_matrix(source, target, 2)).todok().items()}
    subs.update(dict(zip(
        s.symbols("n0_0 n0_5 n1_0 n1_5"), map(s.Integer, (1, 0, 0, 0))
    )))
    block, rank = blocks[1]
    positions = sorted(block)
    rows = sorted({i for i, _ in positions})
    cols = sorted({j for _, j in positions})
    matrix = s.Matrix([[block.get((i, j), s.S.Zero) for j in cols] for i in rows]).xreplace(subs)
    a, b, c, d = s.symbols("n1_11 n1_12 n1_16 n1_17")
    assert rank == 3 and matrix == s.Matrix([
        [0, 1, 0, 1, 0], [0, 0, 0, 0, 1], [0, 0, 1, 1, 0], [0, 0, 0, 0, 1],
        [0, 0, 0, a, b], [0, 0, 0, c, d],
    ])
    subs.update({a: s.S.Zero, c: s.S.Zero})
    parameters = (arrows[0] + arrows[1]).xreplace(subs).free_symbols
    assert len(parameters) == 8
    for block, rank in blocks.values():
        specialized = {key: f for key, value in block.items() if (f := value.xreplace(subs))}
        assert generic_block_rank(specialized) == rank


def main():
    results = []
    for source, target, blocks in graded_cases():
        arrows = [arrow_matrix(source, target, a) for a in range(3)]
        charts = []
        for ranks, by_level, normal in rank_charts(source, target, arrows):
            status = direct_summand_side(source, target, arrows, blocks, by_level)
            if source == (0, 1, 1, 2, 3) and ranks == (2, 1, 1):
                check_full_bottom_chart(source, target, arrows, blocks, normal)
                status = "second rigidity"
            charts.append((ranks, status))
        results.append(charts)
        print(source, target, charts)
    assert results == [
        [((1, 1, 1), "remaining")],
        [((1, 1, 1), "top"), ((1, 1, 2), "remaining")],
        [((1, 1, 1), "top")],
        [((1, 1, 1), "bottom"), ((2, 1, 1), "second rigidity")],
    ], results


if __name__ == "__main__":
    main()
