"""Exact support exclusion for regular E21 completions with seven weights."""

from collections import Counter, defaultdict
from itertools import combinations, permutations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET, enumerate_profiles

FIRST = s.Matrix([
    [-1, 1, 0, 0, 0],
    [-1, 0, 1, 0, 0],
    [-1, 0, 0, 1, 0],
    [0, 0, 0, -1, 1],
    [0, -1, -1, 1, 1],
])


def rank_bounds(block, variables):
    upper = DomainMatrix.from_Matrix(block).rank()
    for size in range(upper, 0, -1):
        for rows, cols in product(combinations(range(block.rows), size),
                                  combinations(range(block.cols), size)):
            minor = s.Poly(block.extract(rows, cols).det(), *variables)
            if not minor.is_zero and len(minor.terms()) == 1:
                return size, upper
    return 0, upper


def check_profiles(profiles):
    counts = Counter()
    left = s.Matrix(5, 5, s.symbols("x:25"))
    right = s.Matrix(5, 5, s.symbols("y:25"))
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
            net = s.Matrix(5, 5, lambda k, i: s.Symbol(f"b{k}{i}") if (k, i) in support else 0)
            coefficients = [s.Matrix(5, 5, lambda k, i: net[k, i] if b[k]-a[i] == degree else 0)
                            for degree in (-1, 0, 1)]
            equations = [entry for c in coefficients for entry in right*c-c*left]
            system, _ = s.linear_eq_to_matrix(equations, list(left)+list(right))
            if DomainMatrix.from_Matrix(system).rank() < 49:
                counts["Schur"] += 1
                continue

            variables = sorted(net.free_symbols, key=str)
            bounds = []
            for cols, rows in zip(input_blocks, output_blocks):
                block = s.Matrix(len(rows), len(cols),
                                 lambda j, i: FIRST[rows[j][0], cols[i][0]]
                                 * net[rows[j][1], cols[i][1]])
                bounds.append(rank_bounds(block, variables))
            if any(all(lo <= rank <= hi for rank, (lo, hi) in zip(vector, bounds))
                   for vector in rank_vectors):
                raise AssertionError((source, target, support, bounds))
            counts["rank"] += 1
    return counts


if __name__ == "__main__":
    profiles = defaultdict(set)

    def collect(source, target, ranks):
        if len(source) == 7:
            profiles[source, target].add(ranks)

    enumerate_profiles(collect)
    assert len(profiles) == 28 and sum(map(len, profiles.values())) == 84
    counts = check_profiles(profiles)
    assert counts == {"Schur": 3794, "rank": 142}, counts
    print(dict(counts))
