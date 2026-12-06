"""Codimension certificates for the residual E21 incidence conditions."""

from collections import Counter
from functools import lru_cache
from itertools import combinations, product

import sympy as s

from check_e21_rank_stratum_schur import checked_assignments, coefficient_blocks
from check_e21_seven_weights import FIRST
from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET


FINAL_ASSIGNMENTS = (((0, 1, 2, 2, 0),
  (1, 0, 2, 1, 1),
  (0, 1, 3, 4, 5, 4, 1, 0),
  (((1, 0), 1), ((1, 2), 1), ((2, 2), 2), ((2, 3), 1), ((3, 2), 2), ((3, 3), 1), ((3, 4), 1))),
 ((0, 2, 1, 2, 0),
  (1, 1, 1, 1, 1),
  (0, 2, 3, 5, 4, 3, 1, 0),
  (((1, 0), 1),
   ((1, 1), 1),
   ((1, 2), 1),
   ((2, 1), 1),
   ((2, 2), 1),
   ((2, 3), 0),
   ((3, 2), 1),
   ((3, 3), 1),
   ((3, 4), 1))),
 ((0, 2, 2, 1),
  (1, 1, 2, 1),
  (0, 1, 3, 5, 5, 3, 1),
  (((1, 0), 1),
   ((1, 1), 1),
   ((1, 2), 2),
   ((2, 1), 1),
   ((2, 2), 1),
   ((2, 3), 1),
   ((3, 2), 1),
   ((3, 3), 1))),
 ((0, 2, 2, 1),
  (1, 1, 2, 1),
  (0, 1, 3, 5, 5, 3, 1),
  (((1, 0), 1),
   ((1, 1), 1),
   ((1, 2), 2),
   ((2, 1), 1),
   ((2, 2), 2),
   ((2, 3), 1),
   ((3, 2), 1),
   ((3, 3), 1))),
 ((0, 2, 2, 1, 0),
  (1, 1, 1, 1, 1),
  (0, 2, 3, 4, 5, 3, 1, 0),
  (((1, 0), 1),
   ((1, 1), 1),
   ((1, 2), 1),
   ((2, 1), 1),
   ((2, 2), 1),
   ((2, 3), 1),
   ((3, 2), 1),
   ((3, 3), 0),
   ((3, 4), 1))))

@lru_cache(maxsize=16384)
def monomial_height(supports):
    if not supports:
        return 0
    shortest = min(supports, key=len)
    return 1+min(monomial_height(frozenset(edge for edge in supports if i not in edge))
                 for i in shortest)


def leading_support(poly):
    return frozenset(i for i, exponent in enumerate(poly.monoms(order="grevlex")[0]) if exponent)


def codimension_test(source, target, incidence_ranks, assignments):
    net = sum(coefficient_blocks(source, target, assignments), s.zeros(5))
    a = [i for i, n in enumerate(source) for _ in range(n)]
    b = [i for i, n in enumerate(target) for _ in range(n)]
    parameters = sorted(net.free_symbols, key=str)
    assert len(parameters) == sum(rho*(source[i]+target[k]-rho) for (i, k), rho in assignments)
    spare = len(parameters)-sum(n*n for n in (*source, *target))+1
    units = []
    for (i, k), rho in assignments:
        if rho:
            pivot = s.Matrix(rho, rho, lambda r, l: s.Symbol(f"r_{i}_{k}_{r}_{l}"))
            units.append(s.Poly(pivot.det(), *parameters))

    equations, leading = set(), set()
    for grade, needed in zip(range(-3, len(source)), incidence_ranks):
        cols = [(c, i) for c, i in product(range(5), repeat=2) if a[i]-FIRST_SOURCE[c] == grade]
        rows = [(r, k) for r, k in product(range(5), repeat=2) if b[k]-FIRST_TARGET[r] == grade]
        block = s.Matrix(len(rows), len(cols), lambda j, i: FIRST[rows[j][0], cols[i][0]]
                         * net[rows[j][1], cols[i][1]])
        for rr, cc in product(combinations(range(block.rows), needed+1),
                              combinations(range(block.cols), needed+1)):
            minor = s.Poly(block.extract(rr, cc).det(method="domain-ge"), *parameters)
            if minor.is_zero:
                continue
            for unit in units:
                while minor.total_degree() >= unit.total_degree() and minor.rem(unit).is_zero:
                    minor = minor.exquo(unit)
            if minor.total_degree() == 0:
                return "minors"
            equations.add(minor.monic().as_expr())
            leading.add(leading_support(minor))
            if monomial_height(frozenset(leading)) > spare:
                return "minors"
    if equations:
        basis = s.groebner(sorted(equations, key=str), *parameters, order="grevlex", method="f5b")
        supports = frozenset(leading_support(poly) for poly in basis.polys)
        if frozenset() in supports or monomial_height(supports) > spare:
            return "basis"
    return "remaining"


if __name__ == "__main__":
    counts = Counter()
    dimensions, profiles, residual = set(), set(), set()
    for a, b, ranks, assignments, schur in checked_assignments():
        if not schur:
            continue
        outcome = codimension_test(a, b, ranks, assignments)
        counts[outcome] += 1
        if outcome == "remaining":
            residual.add((a, b, ranks, assignments))
            dimensions.add((a, b))
            profiles.add((a, b, ranks))
    assert counts == {"minors": 90, "basis": 22, "remaining": 5}, counts
    assert residual == set(FINAL_ASSIGNMENTS), residual
    assert len(dimensions) == len(profiles) == 4
    assert Counter(len(a) for a, _, _ in profiles) == {4: 1, 5: 3}
    print(dict(counts))
    print("Remaining dimensions and rank representatives:", len(dimensions),
          dict(sorted(Counter(len(a) for a, _, _ in profiles).items())))
