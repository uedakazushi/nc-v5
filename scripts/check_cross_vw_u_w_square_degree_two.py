#!/usr/bin/env python3
"""Check the direct-sum and rigidity exclusions in degree two."""

from functools import lru_cache
from itertools import combinations, product

import sympy as s

from check_cross_vw_u_square_w_graded import generic_block_rank
from check_cross_vw_u_w_square import (
    candidates, first_coefficients, generic_decomposition, graded_rank_cases,
    reflection_excludes_schur,
)

ARROW_WEIGHTS = (1, 1, 0)


def graded_layouts(determinant_degree):
    first = first_coefficients()
    for source, target, dims, edges, degree, _ in candidates():
        if degree != determinant_degree or reflection_excludes_schur(dims, edges):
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
            yield x, y, blocks, distributions


def graded_cases():
    for x, y, blocks, distributions in graded_layouts(2):
        (ranks,) = distributions
        yield x, y, {
            degree: (block, rank) for (degree, block), rank in zip(blocks.items(), ranks)
        }


def arrow_matrix(source, target, arrow):
    return s.Matrix(5, 5, lambda i, j: (
        s.Symbol(f"n{arrow}_{5*i+j}") if target[i]-source[j] == ARROW_WEIGHTS[arrow] else 0
    ))


def rank_charts(source, target, arrows, determinant_degree=2):
    u, v, w = s.symbols("u v w")
    levels = sorted(set(source) & set(target))
    for ranks in product(*(range(min(source.count(a), target.count(a))+1) for a in levels)):
        if sum(ranks) < 5 - determinant_degree:
            continue
        by_level = dict(zip(levels, ranks))
        normal = s.zeros(5)
        for level, rank in by_level.items():
            rows = [i for i, a in enumerate(target) if a == level]
            cols = [j for j, a in enumerate(source) if a == level]
            for i, j in zip(rows[:rank], cols[:rank]):
                normal[i, j] = 1
        determinant = (u*arrows[0] + v*arrows[1] + w*normal).det(method="domain-ge")
        if determinant != 0:
            yield ranks, by_level, normal, s.Poly(determinant, u, v, w).coeffs()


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



def upper_rank_equations(block, rank):
    rows = sorted({i for i, _ in block})
    cols = sorted({j for _, j in block})

    @lru_cache(None)
    def determinant(left, right):
        if not left:
            return s.S.One
        return s.expand(sum(
            (-1)**j * entry * determinant(left[1:], right[:j] + right[j+1:])
            for j, col in enumerate(right)
            if (entry := block.get((left[0], col), 0))
        ))

    return {minor for left, right in product(combinations(rows, rank+1),
                                             combinations(cols, rank+1))
            if (minor := determinant(left, right))}



def check_rank_ideal(blocks, subs, variables, expected, *, equality=True):
    actual = set()
    for block, rank in blocks.values():
        specialized = {key: f for key, value in block.items() if (f := value.xreplace(subs))}
        actual.update(upper_rank_equations(specialized, rank))
    parameters = sorted(set().union(*(subs.get(v, v).free_symbols for v in variables)), key=str)
    computed = s.groebner(sorted(actual, key=str), parameters, order="grevlex")
    if equality:
        assert computed == s.groebner(expected, parameters, order="grevlex")
    else:
        assert all(computed.reduce(f)[1] == 0 for f in expected)


def check_three_dimensional_level(arrows, blocks, normal):
    """Check the rank ideals on the two invertible and the split pencil charts."""
    p, q, b, c = s.symbols("n0_5 n1_5 n0_11 n1_11")
    u_symbols = s.symbols("n0_17 n0_18 n0_19 n0_22 n0_23 n0_24")
    v_symbols = s.symbols("n1_17 n1_18 n1_19 n1_22 n1_23 n1_24")
    u = s.Matrix(2, 3, u_symbols)
    minors = tuple(u[:, [i, j]].det() for i, j in combinations(range(3), 2))
    identity_tail = (1, 0, 0, 1)
    w_subs = {value: normal[i, j] for (i, j), value in s.SparseMatrix(arrows[2]).todok().items()}
    variables = set().union(*(arrow.free_symbols for arrow in arrows[:2]))
    check_rank_ideal(blocks, w_subs | dict(zip(
        (u_symbols[i] for i in (1, 2, 4, 5)), map(s.Integer, identity_tail)
    )), variables, (1,))
    check_rank_ideal(blocks, w_subs | dict(zip(
        v_symbols, map(s.Integer, (0, 1, 0, 0, 0, 1))
    )), variables, (*minors, c*(p-q), b-c))
    sum_subs = dict(zip(v_symbols, (-u_symbols[0], 1-u_symbols[1], -u_symbols[2],
                                    -u_symbols[3], -u_symbols[4], 1-u_symbols[5])))
    check_rank_ideal(blocks, w_subs | sum_subs, variables, minors, equality=False)
    h = u_symbols[0]
    split_subs = dict(zip(u_symbols[1:], map(s.Integer, (1, 0, 0, 0, 0))))
    split_subs.update(dict(zip(v_symbols, (-h, 0, 0, 0, 0, 1))))
    split_subs = {z: s.sympify(value) for z, value in split_subs.items()}
    check_rank_ideal(blocks, w_subs | split_subs, variables, (b*h*(p*c-b*q),))


def check_full_top_chart(arrows, blocks, normal):
    """Verify the four rank ideals after normalizing the top and middle rows."""
    a, b, p, c, d, e, f, q, lam, g = s.symbols(
        "n0_16 n0_17 n0_5 n1_11 n1_12 n1_16 n1_17 n1_5 lam n0_11"
    )
    top = s.symbols("n0_23 n0_24 n1_23 n1_24")
    middle = (g, s.Symbol("n0_12"), c, d)
    cases = (
        ((1, 0, lam, 0), (0, 1, c, d),
         (c, d-lam, lam*(f-lam*b), lam*(e-a), lam*e*(p-q))),
        ((1, 0, lam, 0), (g, 0, 0, 1), (1,)),
        ((0, 0, 1, 0), (0, 1, c, d),
         (e-a-b*c, f-b*d, a*(p-q))),
        ((0, 0, 1, 0), (g, 0, 0, 1),
         (g*b, g*((g*f-a)*q+p*e))),
    )
    w_subs = {value: normal[i, j] for (i, j), value in s.SparseMatrix(arrows[2]).todok().items()}
    variables = set().union(*(arrow.free_symbols for arrow in arrows[:2]))
    for top_values, middle_values, expected in cases:
        subs = w_subs | dict(zip(top+middle, map(s.sympify, top_values+middle_values)))
        check_rank_ideal(blocks, subs, variables, expected)
    u = s.Matrix([[0, 1], [a, b]])
    v = s.Matrix([[0, lam], [a, lam*b]])
    source_end = s.diag(0, 1)
    target_end = s.Matrix([[1, 0], [b, 0]])
    assert all(target_end*arrow == arrow*source_end for arrow in (u, v))


def main():
    results = []
    for source, target, blocks in graded_cases():
        arrows = [arrow_matrix(source, target, a) for a in range(3)]
        charts = []
        for ranks, by_level, normal, _ in rank_charts(source, target, arrows):
            status = direct_summand_side(source, target, arrows, blocks, by_level)
            if source == (0, 1, 1, 2, 3) and ranks == (2, 1, 1):
                check_full_bottom_chart(source, target, arrows, blocks, normal)
                status = "second rigidity"
            if source == (0, 1, 1, 2, 2) and ranks == (1, 1, 2):
                check_full_top_chart(arrows, blocks, normal)
                status = "top row charts"
            if source == (0, 1, 2, 2, 2):
                check_three_dimensional_level(arrows, blocks, normal)
                status = "pencil charts"
            charts.append((ranks, status))
        results.append(charts)
        print(source, target, charts)
    assert results == [
        [((1, 1, 1), "pencil charts")],
        [((1, 1, 1), "top"), ((1, 1, 2), "top row charts")],
        [((1, 1, 1), "top")],
        [((1, 1, 1), "bottom"), ((2, 1, 1), "second rigidity")],
    ], results


if __name__ == "__main__":
    main()
