"""Saturated spectral conditions for E22 with two distinct exterior eigenvalues."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

X, Y, INVERSE = s.symbols("x y z")


def schur_supports(multiplicity):
    reference = s.diag(*([0]*(3-multiplicity) + [2]*multiplicity + [3, 4]))
    endomorphism = s.Matrix(5, 5, s.symbols("t:25"))
    cut = 3-multiplicity
    for weights in product(range(5), repeat=5):
        if max(weights) == 0 or set(weights) != set(range(max(weights)+1)):
            continue
        if list(weights[:cut]) != sorted(weights[:cut]) or weights[3] > weights[4]:
            continue
        positions = [
            (i, j) for i, j in product(range(5), repeat=2)
            if weights[i] == weights[j]+1 and reference[i, i] != reference[j, j]
        ]
        for flags in product((0, 1), repeat=len(positions)):
            b = s.zeros(5)
            variables = []
            for index, ((i, j), active) in enumerate(zip(positions, flags)):
                if active:
                    b[i, j] = s.Symbol(f"b{index}")
                    variables.append(b[i, j])
            equations = list(endomorphism*reference-reference*endomorphism)
            equations += list(endomorphism*b-b*endomorphism)
            system, _ = s.linear_eq_to_matrix(equations, list(endomorphism))
            if DomainMatrix.from_Matrix(system).rank() == 24:
                yield weights, b, variables


def check_chart(multiplicity, chart, supports):
    p = s.diag(*([0]*(3-multiplicity) + [s.Rational(1, chart)]*multiplicity + [X, Y]))
    a = s.eye(5)-chart*p
    linear = (1+chart)*s.eye(5)-chart**2*p
    pivot = (p*a)[3:5, 3:5]
    denominator = pivot.det()
    forbidden = denominator*(X-Y)
    factors = {factor.monic().as_expr()
               for factor, _ in s.factor_list(s.Poly(forbidden, X, Y))[1]}
    counts = Counter()
    memo = {}
    multilevel = Counter()
    for weights, b, variables in supports:
        upper = p*b+chart*a*b*p
        lower = p*b*linear-b*(a+p)
        corner = -denominator*a*b**2*linear-upper[:, 3:5]*pivot.adjugate()*lower[3:5, :]
        residual = corner.row_join(denominator*upper[:, :3])
        residual = residual.col_join((denominator*lower[:3, :]).row_join(s.zeros(3)))
        residual = residual.applyfunc(s.expand)
        rows = [i for i in range(8) if any(residual.row(i))]
        cols = [i for i in range(8) if any(residual.col(i))]
        coefficients = set()
        for r, c in product(combinations(rows, 2), combinations(cols, 2)):
            minor = s.Poly(residual.extract(r, c).det(), *variables)
            if minor.is_zero or len(minor.terms()) != 1:
                continue
            coefficient = s.Poly(minor.terms()[0][1], X, Y)
            factors_with_exponents = s.factor_list(coefficient)[1]
            condition = s.prod(factor.monic().as_expr()**exponent
                               for factor, exponent in factors_with_exponents
                               if factor.monic().as_expr() not in factors)
            if condition == 1:
                coefficients = {s.Integer(1)}
                break
            coefficients.add(condition)
        key = frozenset(coefficients)
        if key not in memo:
            basis = s.groebner([*key, 1-INVERSE*forbidden], INVERSE, X, Y)
            memo[key] = tuple(str(polynomial) for polynomial in basis if not polynomial.has(INVERSE))
        conditions = memo[key]
        if not conditions:
            assert weights in ((0, 0, 0, 1, 1), (1, 1, 1, 0, 0))
        if conditions != ("1",) and weights not in ((0, 0, 0, 1, 1), (1, 1, 1, 0, 0)):
            assert chart in (2, 3) and conditions == (f"y - {s.Rational(1, chart-1)}",)
            assert weights in ((1, 2, 0, 0, 1), (1, 2, 1, 0, 1), (1, 3, 1, 0, 2))
            fixed = residual.subs(Y, s.Rational(1, chart-1))
            for r, c in product(combinations(rows, 2), combinations(cols, 2)):
                assert s.expand(fixed.extract(r, c).det()) == 0
            multilevel[weights] += 1
        counts[conditions] += 1
    expected_multilevel = Counter()
    if multiplicity == 1 and chart in (2, 3):
        expected_multilevel = Counter({(1, 2, 0, 0, 1): 1, (1, 2, 1, 0, 1): 1,
                                       (1, 3, 1, 0, 2): 1})
    assert multilevel == expected_multilevel
    return counts

if __name__ == "__main__":
    empty = Counter()
    expected = (
        (empty, empty, empty),
        (Counter({("1",): 277, (): 2}),
         Counter({("1",): 270, (): 2, ("x - 1",): 2, ("y - 1",): 5}),
         Counter({("1",): 270, (): 2, ("x - 1/2",): 2, ("y - 1/2",): 5})),
    )
    for multiplicity, charts in enumerate(expected):
        supports = list(schur_supports(multiplicity))
        for chart, prediction in enumerate(charts, start=1):
            result = check_chart(multiplicity, chart, supports)
            assert result == prediction, (multiplicity, chart, result)
            print(multiplicity, chart, len(supports), result, flush=True)
