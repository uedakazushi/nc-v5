#!/usr/bin/env python3
"""Check the compressed incidence and first rigidity for coupled cross types."""

import argparse
from collections import Counter
from functools import lru_cache
from itertools import combinations

import sympy as s
from sympy.polys.rings import ring

from check_coupled_cross_weight_supports import groebner, layouts
from rank_drop_models import centralizer_basis, common_end_dimension


def polynomial_matrix(matrix, polynomial_ring):
    return [list(map(polynomial_ring.from_expr, matrix.row(i))) for i in range(matrix.rows)]


def minor_evaluator(entries, zero, reduce):
    @lru_cache(None)
    def determinant(rs, cs):
        if not rs:
            return zero.ring.one
        if len(rs) == 1:
            return entries[rs[0]][cs[0]]
        return reduce(sum((
            (-1)**index * entries[rs[0]][col] * determinant(rs[1:], cs[:index] + cs[index + 1:])
            for index, col in enumerate(cs) if entries[rs[0]][col]
        ), zero))
    return determinant


def normal_forms(ideal):
    polynomial_ring, *_ = ring(ideal.gens, s.QQ, ideal.order)
    equations = [polynomial_ring.from_expr(f.as_expr()) for f in ideal.polys]

    def reduce(value):
        return value.rem(equations) if value and equations else value

    return polynomial_ring, reduce


def incidence_ideal(equations, lift_ideal):
    """Adjoin the minor equations in increasing degree, reducing each batch."""
    if len(equations) < 100:
        return groebner([*lift_ideal, *equations], lift_ideal.gens)
    current = lift_ideal
    polynomial_ring, _ = normal_forms(current)
    ordered = sorted(equations, key=lambda f: (
        sum(polynomial_ring.from_expr(f).LM), s.count_ops(f), str(f)
    ))
    for start in range(0, len(ordered), 32):
        polynomial_ring, reduce = normal_forms(current)
        batch = {value.as_expr() for f in ordered[start:start + 32]
                 if (value := reduce(polynomial_ring.from_expr(f)))}
        if batch:
            current = groebner([*current, *batch], current.gens)
        if list(current) == [1]:
            break
    return current


def four_minors(matrix, ideal):
    """Generate rank-at-most-three equations after eliminating unit pivots."""
    polynomial_ring, reduce = normal_forms(ideal)
    entries = polynomial_matrix(matrix, polynomial_ring)
    rows = [i for i in range(matrix.rows) if any(entries[i])]
    cols = [j for j in range(matrix.cols) if any(entries[i][j] for i in rows)]
    order = 4
    while order > 1:
        pivot = next(((i, j) for i in rows for j in cols
                      if entries[i][j] and entries[i][j].is_ground), None)
        if pivot is None:
            break
        i, j = pivot
        inverse = s.QQ.one / entries[i][j].LC
        rows.remove(i)
        cols.remove(j)
        for row in rows:
            for col in cols:
                entries[row][col] = reduce(
                    entries[row][col] - inverse * entries[row][j] * entries[i][col]
                )
        order -= 1
    determinant = minor_evaluator(entries, polynomial_ring.zero, reduce)
    supports = {i: {j for j in cols if entries[i][j]} for i in rows}
    result = set()
    for rs in combinations(rows, order):
        candidate_cols = sorted(set().union(*(supports[row] for row in rs)))
        for cs in combinations(candidate_cols, order):
            value = determinant(rs, cs)
            if value:
                result.add(value)
    return [value.as_expr() for value in result]


def first_tangent_bound(matrix, directions, ideal):
    """Rank of differentiated fourth minors, capped at the required rank five."""
    polynomial_ring, reduce = normal_forms(ideal)
    determinant = minor_evaluator(polynomial_matrix(matrix, polynomial_ring),
                                  polynomial_ring.zero, reduce)
    slots = {
        (i, j + 5): tuple(polynomial_ring.from_expr(direction[i, j]) for direction in directions)
        for i in range(5) for j in range(5)
    }
    slots = {position: values for position, values in slots.items() if any(values)}
    active_rows = {row for row, _ in slots}
    active_cols = {col for _, col in slots}
    rows = [i for i in range(10) if i in active_rows or any(matrix.row(i))]
    cols = [j for j in range(10) if j in active_cols or any(matrix.col(j))]
    field = polynomial_ring.to_field()
    basis = []
    seen = set()
    for rs in combinations(rows, 4):
        if rs[0] >= 5:
            continue
        for cs in combinations(cols, 4):
            if cs[-1] < 5:
                continue
            coefficients = [polynomial_ring.zero] * 6
            for i, row in enumerate(rs):
                for j, col in enumerate(cs):
                    values = slots.get((row, col))
                    if values is None:
                        continue
                    cofactor = (-1)**(i+j)*determinant(rs[:i] + rs[i+1:], cs[:j] + cs[j+1:])
                    if cofactor:
                        coefficients = [x+cofactor*y for x,y in zip(coefficients, values)]
            normal = tuple(map(reduce, coefficients))
            if not any(normal) or normal in seen:
                continue
            seen.add(normal)
            row = list(map(field, normal))
            for pivot, previous in basis:
                coefficient = row[pivot]
                if coefficient:
                    row = [x - coefficient*y for x, y in zip(row, previous)]
            if any(row):
                pivot = next(i for i, entry in enumerate(row) if entry)
                coefficient = row[pivot]
                basis.append((pivot, [entry/coefficient for entry in row]))
                if len(basis) == 5:
                    return 5
    return len(basis)


def factor_branches(P, B, matrix, directions, ideal):
    """Cover the incidence locus by splitting factorizable equations."""
    counts = Counter()
    seen = set()
    centralizer = centralizer_basis(P)
    pending = [ideal]
    while pending:
        branch = pending.pop()
        equations = tuple(branch)
        if equations in seen:
            continue
        seen.add(equations)

        def normal(A):
            return A.applyfunc(lambda x: branch.reduce(x)[1])

        if common_end_dimension(P, normal(B), centralizer) != 1:
            counts["Schur exclusions"] += 1
            continue
        if first_tangent_bound(normal(matrix), [normal(E) for E in directions], branch) < 5:
            counts["rigidity exclusions"] += 1
            continue
        for equation in sorted(equations, key=lambda f: (s.count_ops(f), str(f))):
            factors = s.factor_list(equation)[1]
            if len(factors) > 1 or any(exponent > 1 for _, exponent in factors):
                pending.extend(groebner([*equations, factor], branch.gens)
                               for factor, _ in factors)
                counts["splits"] += 1
                break
        else:
            counts["unresolved branches"] += 1
    return counts


def census(alpha, extreme=False):
    counts = Counter()
    survivors = []
    for layout, P, B, S in layouts(alpha):
        if extreme and set(layout[:2]) != {1, 4}:
            continue
        counts["layouts"] += 1
        if B == s.zeros(5):
            continue
        centralizer = centralizer_basis(P)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["linear Schur remaining"] += 1
        variables = sorted(B.free_symbols | S.free_symbols, key=str)
        lift_equations = list(S*B-B*S-B**2)
        lift_equations.extend(s.trace(B**power) for power in range(1, 6))
        ideal = groebner(lift_equations, variables)

        def normal(matrix):
            return matrix.applyfunc(lambda x: ideal.reduce(x)[1])

        B = normal(B)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        Q = s.eye(5) - P
        G = P**2 * Q if alpha == 1 else P * Q**2
        small = normal((P*B-B*P).row_join(G-B**2*Q).col_join(s.zeros(5).row_join(B*P)))
        incidence_equations = four_minors(small, ideal)
        ideal = incidence_ideal(incidence_equations, ideal)
        B = normal(B)
        if common_end_dimension(P, B, centralizer) != 1:
            continue
        counts["full incidence remaining"] += 1
        directions = [-B**2*Q, -B*Q**2, -Q**3, P**3, P**2*Q, P*Q**2]
        if first_tangent_bound(normal(small), [normal(E) for E in directions], ideal) == 5:
            counts["first rigidity remaining"] += 1
            survivors.append(layout)
            branches = factor_branches(P, B, small, directions, ideal)
            counts.update(branches)
            if branches["unresolved branches"]:
                counts["unresolved layouts"] += 1
                print("  unresolved layout:", layout, flush=True)
    return counts, survivors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("alpha", nargs="?", type=int, choices=(1, 2))
    parser.add_argument("--extreme", action="store_true", help="only chain lengths 1 and 4")
    args = parser.parse_args()
    keys = ("layouts", "linear Schur remaining", "full incidence remaining",
            "first rigidity remaining")
    expected = {(1, True): (12, 7, 5, 0), (2, True): (22, 4, 2, 0),
                (1, False): (196, 76, 74, 2), (2, False): (594, 66, 64, 1)}
    expected_layouts = {
        1: [(1, 3, 0, (0, 0, 1, 2, -1)), (1, 3, 0, (0, 1, 2, 3, 1))],
        2: [(2, 2, 0, (0, -2, -1, 1, -1))],
    }
    for value in ((args.alpha,) if args.alpha else (2, 1)):
        counts, survivors = census(value, args.extreme)
        actual = tuple(counts[key] for key in keys)
        assert actual == expected[value, args.extreme], (value, actual)
        assert not counts["unresolved branches"], counts
        if not args.extreme:
            assert survivors == expected_layouts[value], survivors
        counts.setdefault("unresolved branches", 0)
        counts.setdefault("first rigidity remaining", 0)
        print(value, dict(counts), flush=True)
        for layout in survivors:
            print("  layout before factoring:", layout, flush=True)


if __name__ == "__main__":
    main()
