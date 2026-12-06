"""Eliminate the five final fixed-rank assignments for regular E21."""

from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_rank_chart_codimension import FINAL_ASSIGNMENTS
from check_e21_rank_stratum_schur import coefficient_blocks
from check_e21_seven_weights import FIRST
from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET

U, V, W = s.symbols("u v w")


def rank_conditions(source, target, incidence_ranks, assignments):
    coefficients = coefficient_blocks(source, target, assignments)
    net = sum(coefficients, s.zeros(5))
    a = [i for i, n in enumerate(source) for _ in range(n)]
    b = [i for i, n in enumerate(target) for _ in range(n)]
    parameters = sorted(net.free_symbols, key=str)
    units = []
    for (i, k), rho in assignments:
        if rho:
            pivot = s.Matrix(rho, rho, lambda r, l: s.Symbol(f"r_{i}_{k}_{r}_{l}"))
            units.append(s.Poly(pivot.det(), *parameters))
    equations = set()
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
            equations.add(minor.monic().as_expr())
    basis = s.groebner(sorted(equations, key=str), *parameters, order="grevlex")
    return coefficients, basis


def check_determinant_conditions():
    for index, case in enumerate(FINAL_ASSIGNMENTS):
        coefficients, basis = rank_conditions(*case)
        net = sum((q*c for q, c in zip((U, V, W), coefficients)), s.zeros(5))
        determinant = s.Poly(net.det(method="domain-ge"), U, V, W)
        reduced = {monomial: basis.reduce(c)[1] for monomial, c in determinant.terms()}
        if index < 4:
            assert not any(reduced.values()), (case, reduced)
        else:
            relation = s.Matrix([[net[1, 2]/U, net[1, 3]/U], [net[3, 2]/W, net[3, 3]/W]]).det()
            assert basis.reduce(s.cancel(relation))[1] == 0
            assert {m for m, c in reduced.items() if c} == {(1, 2, 2)}
    print("Four identically singular assignments and the last row dependence verified.")


def check_tangent_family():
    p, q, c, h, j = s.symbols("p q c h j")
    net = s.Matrix([[U, 0, 0, 0, 0], [0, V, 0, U*c, 0], [W*p, W*q, V, 0, U*h],
                    [0, 0, 0, W, 0], [0, 0, 0, 0, W*j]])
    first = [
        s.Matrix(5, 5, lambda i, j: FIRST[i, j] if FIRST_TARGET[i]-FIRST_SOURCE[j] == d else 0)
        for d in (-1, 0, 1)
    ]
    tensor = s.kronecker_product
    incidence = sum((tensor(m, net.diff(q)) for m, q in zip(first, (U, V, W))), s.zeros(25))
    matrix = DomainMatrix.from_Matrix(incidence)
    assert len(matrix.rref(method="FF")[1]) == 18
    left = matrix.transpose().nullspace().to_Matrix()
    right = matrix.nullspace().to_Matrix().T
    units = [s.eye(25)[:, i].reshape(5, 5) for i in range(25)]
    tangent = s.Matrix.hstack(*(s.Matrix(list(left*tensor(m, delta)*right))
                               for m in first for delta in units))
    assert len(DomainMatrix.from_Matrix(tangent.applyfunc(s.cancel)).rref(method="FF")[1]) == 23
    print("Last family: generic incidence rank 18 and second tangent rank 23.")


if __name__ == "__main__":
    check_determinant_conditions()
    check_tangent_family()
