"""Exact E22 check at lower-block rank two with one exterior eigenline."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

EXTERIOR = s.Symbol("x")


def schur_supports(multiplicity):
    reference = s.diag(*([0]*(4-multiplicity) + [2]*multiplicity + [3]))
    reference[0, 1] = 1
    endomorphism = s.Matrix(5, 5, s.symbols("t:25"))
    for weights in product(range(4), repeat=4):
        if max(weights) == 0 or set(weights) != set(range(max(weights)+1)):
            continue
        cut = 3-multiplicity
        if list(weights[1:cut]) != sorted(weights[1:cut]):
            continue
        if list(weights[cut:3]) != sorted(weights[cut:3]):
            continue
        vertex_weights = (weights[0],) + weights
        coordinates = [
            (i, j) for i, j in product(range(5), repeat=2)
            if vertex_weights[i] == vertex_weights[j]+1
            and (reference[i, i] != reference[j, j]
                 or (i == 0 and j >= 2) or (j == 1 and i >= 2))
        ]
        for flags in product((0, 1), repeat=len(coordinates)):
            b = s.zeros(5)
            variables = []
            for index, ((i, j), active) in enumerate(zip(coordinates, flags)):
                if active:
                    b[i, j] = s.Symbol(f"b{index}")
                    variables.append(b[i, j])
            equations = list(endomorphism*reference-reference*endomorphism)
            equations += list(endomorphism*b-b*endomorphism)
            system, _ = s.linear_eq_to_matrix(equations, list(endomorphism))
            if DomainMatrix.from_Matrix(system).rank() == 24:
                yield b, variables


def check_chart(multiplicity, chart, supports):
    p = s.diag(*([0]*(4-multiplicity) + [s.Rational(1, chart)]*multiplicity + [EXTERIOR]))
    p[0, 1] = 1
    a = s.eye(5)-chart*p
    linear = (1+chart)*s.eye(5)-chart**2*p
    denominator = EXTERIOR*(1-chart*EXTERIOR)
    forbidden = s.Poly(denominator, EXTERIOR)
    counts = Counter()
    for b, variables in supports:
        upper = p*b+chart*a*b*p
        lower = p*b*linear-b*(a+p)
        corner = -denominator*a*b**2*linear
        corner -= denominator*upper[:, 1:2]*lower[:1, :] + upper[:, 4:5]*lower[4:5, :]
        residual = corner.row_join(denominator*upper[:, [0, 2, 3]])
        residual = residual.col_join((denominator*lower[[1, 2, 3], :]).row_join(s.zeros(3)))
        residual = residual.applyfunc(s.expand)
        rows = [i for i in range(8) if any(residual.row(i))]
        cols = [i for i in range(8) if any(residual.col(i))]
        divisor = s.Poly(0, EXTERIOR)
        minors = []
        for r, c in product(combinations(rows, 2), combinations(cols, 2)):
            minor = s.Poly(residual.extract(r, c).det(), *variables)
            minors.append(minor.as_expr())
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

        if divisor.degree() == 0:
            counts["rank"] += 1
            continue
        positions = {(i, j) for i, j in product(range(5), repeat=2) if b[i, j] != 0}
        if multiplicity == 1:
            fixed = {(0, 2), (4, 0), (4, 3)}
            assert positions in (fixed, fixed | {(4, 1)})
            assert not any(minors)
            counts["deform"] += 1
        else:
            fixed = {(0, 3), (1, 4), (4, 2)}
            assert multiplicity == chart == 2 and positions in (fixed, fixed | {(0, 4)})
            assert divisor.as_expr() == EXTERIOR-1
            assert not any(minor.subs(EXTERIOR, 1) for minor in minors)
            counts["fixed"] += 1
    return counts["rank"], counts["deform"], counts["fixed"]


def check_fixed_tangent():
    u, v, w = s.symbols("u v w")
    first = s.Matrix([[-v, u, 0, 0, 0], [-w, 0, 0, u, 0], [0, 0, -w, 0, u],
                      [0, 0, 0, -w, v], [-w, -w, v, v, 0]])
    first_coefficients = [first.diff(variable) for variable in (u, v, w)]
    p = s.diag(0, 0, s.Rational(1, 2), s.Rational(1, 2), 1)
    p[0, 1] = 1
    b = s.zeros(5)
    b[0, 3] = b[1, 4] = b[4, 2] = 1
    second_coefficients = [s.eye(5)-2*p, p, b]
    tensor = s.kronecker_product
    incidence = sum((tensor(a, b) for a, b in zip(first_coefficients, second_coefficients)), s.zeros(25))
    assert incidence.rank() == 18
    left = s.Matrix.hstack(*incidence.T.nullspace()).T
    right = s.Matrix.hstack(*incidence.nullspace())
    units = [s.eye(25)[:, i].reshape(5, 5) for i in range(25)]
    tangent = s.Matrix.hstack(*(s.Matrix(list(left*tensor(a, delta)*right))
                               for a in first_coefficients for delta in units))
    assert tangent.rank() == 23


if __name__ == "__main__":
    expected = (((0, 0, 0), (0, 0, 0)),
                ((166, 2, 0), (166, 2, 0)),
                ((176, 0, 0), (174, 0, 2)))
    for multiplicity, cases in enumerate(expected):
        supports = list(schur_supports(multiplicity))
        for chart, prediction in enumerate(cases, start=1):
            result = check_chart(multiplicity, chart, supports)
            assert result == prediction, (multiplicity, chart, result)
            print(multiplicity, chart, len(supports), result, flush=True)
    check_fixed_tangent()
    print("Fixed exterior-eigenline case: second tangent rank 23.")
