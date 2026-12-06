"""Support and saturated incidence tests for regular E21 at six weights."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_seven_weights import FIRST, rank_bounds
from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET, enumerate_profiles


RESIDUAL_PROFILES = {
    ((0, 1, 1, 1, 2, 0), (1, 0, 1, 1, 1, 1)): (
        {(0, 0), (1, 0), (1, 1), (1, 2), (3, 2), (3, 3), (3, 4), (4, 3), (4, 4)},
        {(2, 3), (2, 4)},
    ),
    ((1, 0, 1, 1, 1, 1), (0, 1, 1, 1, 2, 0)): (
        {(0, 0), (0, 1), (1, 1), (2, 1), (2, 3), (3, 3), (3, 4), (4, 3), (4, 4)},
        {(3, 2), (4, 2)},
    ),
}
RESIDUAL_RANKS = (0, 1, 2, 2, 4, 4, 4, 1, 0)


def connected(support):
    reached = {0}
    while True:
        expanded = reached | {5+k for k, i in support if i in reached}
        expanded |= {i for k, i in support if 5+k in reached}
        if expanded == reached:
            return len(reached) == 10
        reached = expanded


def remove_unit_monomial(poly, variables):
    terms = poly.terms()
    common = [min(exponents[i] for exponents, _ in terms) for i in range(len(variables))]
    reduced = {tuple(e-a for e, a in zip(exponents, common)): c for exponents, c in terms}
    return s.Poly.from_dict(reduced, variables).monic().as_expr()


def check_ranks(blocks, ranks, bounds, variables, pure, mixed):
    equations = set(pure)
    for block, rank, (_, upper) in zip(blocks, ranks, bounds):
        if rank >= upper:
            continue
        for rows, cols in product(combinations(range(block.rows), rank+1),
                                  combinations(range(block.cols), rank+1)):
            minor = s.Poly(block.extract(rows, cols).det(), *variables)
            if not minor.is_zero:
                equations.add(remove_unit_monomial(minor, variables))
    inverse = s.Symbol("z")
    basis = s.groebner([*equations, inverse*s.prod(variables)-1], inverse, *variables)
    if list(basis) == [1]:
        return "saturated"
    if not any(basis.reduce(coefficient)[1] != 0 for coefficient in mixed):
        return "determinant"
    b33, b34, b43, b44 = s.symbols("b33 b34 b43 b44")
    assert {b33, b34, b43, b44} <= set(variables)
    assert basis.reduce(b33*b44-b34*b43)[1] == 0
    return "remaining"


def check_profiles(profiles):
    counts = Counter()
    remaining = defaultdict(set)
    left = s.Matrix(5, 5, s.symbols("x:25"))
    right = s.Matrix(5, 5, s.symbols("y:25"))
    u, v, w = s.symbols("u v w")
    for (source, target), rank_vectors in profiles.items():
        a = [i for i, dimension in enumerate(source) for _ in range(dimension)]
        b = [i for i, dimension in enumerate(target) for _ in range(dimension)]
        positions = [(k, i) for k, i in product(range(5), repeat=2) if abs(b[k]-a[i]) <= 1]
        terms = [p for p in permutations(range(5))
                 if len({b[p[i]]-a[i] for i in range(5)}) > 1
                 and all((p[i], i) in positions for i in range(5))]
        input_blocks = [[(c, i) for c, i in product(range(5), repeat=2)
                         if a[i]-FIRST_SOURCE[c] == grade] for grade in range(-3, len(source))]
        output_blocks = [[(r, k) for r, k in product(range(5), repeat=2)
                          if b[k]-FIRST_TARGET[r] == grade] for grade in range(-3, len(source))]
        for flags in product((0, 1), repeat=len(positions)):
            support = {position for position, flag in zip(positions, flags) if flag}
            if not any(all((p[i], i) in support for i in range(5)) for p in terms):
                continue
            if not connected(support):
                counts["disconnected"] += 1
                continue
            net = s.Matrix(5, 5, lambda k, i: s.Symbol(f"b{k}{i}") if (k, i) in support else 0)
            coefficients = [s.Matrix(5, 5, lambda k, i: net[k, i] if b[k]-a[i] == degree else 0)
                            for degree in (-1, 0, 1)]
            equations = [entry for c in coefficients for entry in right*c-c*left]
            system, _ = s.linear_eq_to_matrix(equations, list(left)+list(right))
            if DomainMatrix.from_Matrix(system).rank() < 49:
                counts["Schur"] += 1
                continue

            variables = sorted(net.free_symbols, key=str)
            blocks = [s.Matrix(len(rows), len(cols), lambda j, i: FIRST[rows[j][0], cols[i][0]]
                               * net[rows[j][1], cols[i][1]])
                      for cols, rows in zip(input_blocks, output_blocks)]
            bounds = [rank_bounds(block, variables) for block in blocks]
            compatible = [vector for vector in rank_vectors
                          if all(lo <= rank <= hi for rank, (lo, hi) in zip(vector, bounds))]
            if not compatible:
                counts["rank"] += 1
                continue

            determinant = s.Poly(sum((q*c for q, c in zip((u, v, w), coefficients)), s.zeros(5)).det(),
                                 u, v, w)
            pure = {c for monomial, c in determinant.terms() if max(monomial) == 5}
            mixed = {c for monomial, c in determinant.terms() if max(monomial) < 5 and c}
            for vector in compatible:
                outcome = check_ranks(blocks, vector, bounds, variables, pure, mixed)
                counts[outcome] += 1
                if outcome == "remaining":
                    mandatory, optional = RESIDUAL_PROFILES[source, target]
                    assert mandatory < support <= mandatory | optional
                    assert vector == RESIDUAL_RANKS
                    remaining[source, target].add(vector)
    return counts, remaining


if __name__ == "__main__":
    profiles = defaultdict(set)

    def collect(source, target, ranks):
        if len(source) == 6:
            profiles[source, target].add(ranks)

    enumerate_profiles(collect)
    assert len(profiles) == 114 and sum(map(len, profiles.values())) == 549
    counts, remaining = check_profiles(profiles)
    assert counts == {"disconnected": 75178, "Schur": 23416, "rank": 4544,
                      "determinant": 258, "saturated": 36, "remaining": 6}, counts
    assert len(remaining) == sum(map(len, remaining.values())) == 2, remaining
    print(dict(counts))
    print("Remaining dimension and rank profiles:", len(remaining), sum(map(len, remaining.values())))
