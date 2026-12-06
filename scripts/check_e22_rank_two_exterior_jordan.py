"""Support and exterior-eigenvalue census for the E22 case with an exterior J2."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

EXTERIOR = s.Symbol("x")


def schur_supports(multiplicity):
    reference = s.diag(*([0]*(3-multiplicity) + [2]*multiplicity + [3, 3]))
    reference[3, 4] = 1
    endomorphism = s.Matrix(5, 5, s.symbols("t:25"))
    cut = 3-multiplicity
    for weights in product(range(4), repeat=4):
        if max(weights) == 0 or set(weights) != set(range(max(weights)+1)):
            continue
        if list(weights[:cut]) != sorted(weights[:cut]):
            continue
        if list(weights[cut:3]) != sorted(weights[cut:3]):
            continue
        vertex_weights = weights + (weights[3],)
        positions = [
            (i, j) for i, j in product(range(5), repeat=2)
            if vertex_weights[i] == vertex_weights[j]+1 and reference[i, i] != reference[j, j]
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
    p = s.diag(*([0]*(3-multiplicity) + [s.Rational(1, chart)]*multiplicity + [EXTERIOR]*2))
    p[3, 4] = 1
    a = s.eye(5)-chart*p
    linear = (1+chart)*s.eye(5)-chart**2*p
    pivot = (p*a)[3:5, 3:5]
    denominator, adjugate = pivot.det(), pivot.adjugate()
    forbidden = s.Poly(EXTERIOR*(1-chart*EXTERIOR), EXTERIOR)
    counts = Counter()
    for weights, b, variables in supports:
        upper = p*b+chart*a*b*p
        lower = p*b*linear-b*(a+p)
        corner = -denominator*a*b**2*linear-upper[:, 3:5]*adjugate*lower[3:5, :]
        residual = corner.row_join(denominator*upper[:, :3])
        residual = residual.col_join((denominator*lower[:3, :]).row_join(s.zeros(3)))
        residual = residual.applyfunc(s.expand)
        rows = [i for i in range(8) if any(residual.row(i))]
        cols = [i for i in range(8) if any(residual.col(i))]
        divisor = s.Poly(0, EXTERIOR)
        for r, c in product(combinations(rows, 2), combinations(cols, 2)):
            minor = s.Poly(residual.extract(r, c).det(), *variables)
            if minor.is_zero or len(minor.terms()) != 1:
                continue
            divisor = s.gcd(divisor, s.Poly(minor.terms()[0][1], EXTERIOR))
            while divisor.degree() > 0:
                factor = s.gcd(divisor, forbidden)
                if factor.degree() == 0:
                    break
                divisor = divisor.exquo(factor)
            if divisor.degree() == 0:
                break
        if divisor.is_zero:
            assert weights in ((0, 0, 0, 1), (1, 1, 1, 0))
            counts["no monomial"] += 1
        elif divisor.degree() == 0:
            counts["rank"] += 1
        else:
            assert chart == 2 and divisor.monic().as_expr() == s.expand((EXTERIOR-1)**divisor.degree())
            assert divisor.degree() in (1, 2)
            fixed_weights = {
                1: ((1, 1, 1, 0), (2, 2, 0, 1)),
                2: ((0, 0, 0, 1), (2, 0, 0, 1)),
            }
            assert weights in fixed_weights[multiplicity]
            counts["fixed"] += 1
    return counts["rank"], counts["no monomial"], counts["fixed"]


def check_fixed_forms():
    u, v, w = s.symbols("u v w")
    first = s.Matrix([[-v, u, 0, 0, 0], [-w, 0, 0, u, 0], [0, 0, -w, 0, u],
                      [0, 0, 0, -w, v], [-w, -w, v, v, 0]])
    first_coefficients = [first.diff(variable) for variable in (u, v, w)]
    tensor = s.kronecker_product
    units = [s.eye(25)[:, i].reshape(5, 5) for i in range(25)]
    cases = (
        (2, [(3, 0), (3, 1), (4, 2)], (18, 23)),
        (1, [(0, 3), (1, 4), (2, 4)], (18, 23)),
        (1, [(0, 3), (1, 4), (3, 2)], (18, 21)),
        (1, [(0, 3), (1, 4), (4, 2)], (19, None)),
        (2, [(3, 1), (4, 2), (0, 3)], (19, None)),
        (2, [(3, 1), (4, 2), (0, 4)], (18, 21)),
    )
    for multiplicity, positions, (incidence_rank, tangent_rank) in cases:
        p = s.diag(*([0]*(3-multiplicity) + [s.Rational(1, 2)]*multiplicity + [1, 1]))
        p[3, 4] = 1
        b = s.zeros(5)
        for position in positions:
            b[position] = 1
        second_coefficients = [s.eye(5)-2*p, p, b]
        incidence = sum((tensor(a, b) for a, b in zip(first_coefficients, second_coefficients)),
                        s.zeros(25))
        assert incidence.rank() == incidence_rank
        if tangent_rank is None:
            continue
        left = s.Matrix.hstack(*incidence.T.nullspace()).T
        right = s.Matrix.hstack(*incidence.nullspace())
        tangent = s.Matrix.hstack(*(s.Matrix(list(left*tensor(a, delta)*right))
                                   for a in first_coefficients for delta in units))
        assert tangent.rank() == tangent_rank


if __name__ == "__main__":
    for multiplicity in range(4):
        supports = list(schur_supports(multiplicity))
        for chart in (1, 2):
            expected = (0, 0, 0)
            if multiplicity in (1, 2):
                expected = (172, 4, 0) if chart == 1 else (154, 4, 18)
            result = check_chart(multiplicity, chart, supports)
            assert result == expected, (multiplicity, chart, result)
            print(multiplicity, chart, len(supports), result, flush=True)
    check_fixed_forms()
    print("Six fixed forms excluded by incidence or second tangent rank.")
