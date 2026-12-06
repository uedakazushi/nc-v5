"""Support and exterior-eigenvalue census for the E22 case with a repeated semisimple exterior eigenvalue."""

from collections import Counter
from itertools import combinations, product

import sympy as s
from sympy.polys.matrices import DomainMatrix

EXTERIOR = s.Symbol("x")


def schur_supports(multiplicity, resonant):
    reference = s.diag(*([0]*(3-multiplicity) + [2]*multiplicity + [3, 3]))
    endomorphism = s.Matrix(5, 5, s.symbols("t:25"))
    cut = 3-multiplicity
    for weights in product(range(5), repeat=5):
        if max(weights) == 0 or set(weights) != set(range(max(weights)+1)):
            continue
        if list(weights[:cut]) != sorted(weights[:cut]):
            continue
        if list(weights[cut:3]) != sorted(weights[cut:3]):
            continue
        if weights[3] > weights[4]:
            continue
        positions = [
            (i, j) for i, j in product(range(5), repeat=2)
            if weights[i] == weights[j]+1
            and (reference[i, i] != reference[j, j] or (resonant and i >= 3 and j >= 3))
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
                yield b, variables


def check_chart(multiplicity, chart, supports, resonant=False):
    eigenvalue = s.Rational(1, chart+1) if resonant else EXTERIOR
    p = s.diag(*([0]*(3-multiplicity) + [s.Rational(1, chart)]*multiplicity + [eigenvalue]*2))
    a = s.eye(5)-chart*p
    linear = (1+chart)*s.eye(5)-chart**2*p
    pivot = (p*a)[3:5, 3:5]
    denominator, adjugate = pivot.det(), pivot.adjugate()
    forbidden = s.Poly(EXTERIOR*(1-chart*EXTERIOR), EXTERIOR)
    counts = Counter()
    for b, variables in supports:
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
        assert divisor.degree() == 0, (multiplicity, chart, resonant, b, divisor)
        counts["rank"] += 1
    return counts["rank"]


if __name__ == "__main__":
    for multiplicity in range(4):
        for resonant in (False, True):
            supports = list(schur_supports(multiplicity, resonant))
            expected = (76 if resonant else 26) if multiplicity in (1, 2) else 0
            assert len(supports) == expected
            for chart in ((1,) if resonant else (1, 2)):
                excluded = check_chart(multiplicity, chart, supports, resonant)
                assert excluded == expected
                print(multiplicity, resonant, chart, excluded, flush=True)
