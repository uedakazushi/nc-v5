#!/usr/bin/env python3
"""Exact checks for the natural Poisson scheme of V_5.

2026-12-05 / v0.1.  Python 3 and SymPy (verified with 1.14.0).
Run from the repository root: python scripts/check_poisson.py

Input: E. Mayanskiy, arXiv:1303.5916, Section 3.3, PDF pp. 21--22
(printed page numbers), and the affine chart in the proof of Lemma 8.
The coordinate labels are (0, 1, 2, 3, 4, 5, 8), NOT (0,...,6).
The 23 quadrics below are transcribed from that paper.  Their row space is
independently checked by taking the local Schouten bracket of the Gaussian
forms z_j d z_i - z_i d z_j on the author's A^3 chart.

This program does not compute a radical, a saturation, the support of the
nilradical, or an AS-regular deformation.  The radical degree-two dimension
uses the published set-theoretic classification Gr(2,7) union a conic.
"""

from itertools import combinations, combinations_with_replacement
import json

import sympy as sp


LABELS = (0, 1, 2, 3, 4, 5, 8)
PAIRS = tuple(combinations(LABELS, 2))
A = {ij: sp.Symbol("a" + "".join(map(str, ij))) for ij in PAIRS}
VARIABLES = tuple(A.values())
MONOMIAL_PAIRS = tuple(combinations_with_replacement(range(21), 2))


def plucker(indices):
    i, j, k, ell = map(int, indices)
    return A[i, j] * A[k, ell] - A[i, k] * A[j, ell] + A[i, ell] * A[j, k]


def jacobi_quadrics():
    p = plucker
    equations = [p(x) for x in (
        "0348", "0125", "0138", "1348", "0245", "1238", "0235", "1245"
    )]
    equations.extend([
        p("0123") - p("2358"),
        p("0145") - 5 * p("2345"),
        p("0148") - 5 * p("2348"),
        p("0258") + 2 * p("2345"),
        p("1358") - 2 * p("2348"),
        p("0345") + 3 * p("1235") - 2 * p("2458"),
        p("0248") + 6 * p("2358") - 2 * p("0158") - p("1345"),
        2 * p("0128") + p("1234") - 3 * p("0358") - p("1458"),
        p("0134") - p("0238") - 2 * p("1248") + p("3458"),
        -2 * p("0135") + p("0234") - p("0458") + 3 * p("1258"),
        p("0124") + 2 * p("0345") + p("1235") + p("2458"),
        p("0128") - 4 * p("0358") - p("1234") - p("1458"),
        p("0135") + p("0234") + p("0458") - 4 * p("1258"),
        p("0248") + 2 * p("0158") - p("1345") - 2 * p("2358"),
        p("1248") + 3 * p("0238") + 2 * p("3458"),
    ])
    return tuple(sp.expand(f) for f in equations)


def coefficient_matrix(polynomials):
    rows = []
    for f in polynomials:
        poly = sp.Poly(f, *VARIABLES)
        rows.append([
            poly.coeff_monomial(VARIABLES[i] * VARIABLES[j])
            for i, j in MONOMIAL_PAIRS
        ])
    return sp.Matrix(rows)


def conic_parametrization(u, v):
    values = {a: sp.Integer(0) for a in VARIABLES}
    values.update({
        A[2, 3]: 4 * u * v,
        A[0, 1]: 10 * u * v,
        A[5, 8]: 18 * u * v,
        A[2, 8]: 3 * u**2,
        A[0, 3]: 5 * u**2,
        A[1, 4]: -15 * u**2,
        A[3, 5]: 6 * v**2,
        A[1, 2]: 10 * v**2,
        A[0, 4]: 30 * v**2,
    })
    return values


def independent_local_bracket_matrix():
    """Return coefficient quadrics obtained from alpha wedge d alpha.

    On the source's chart Z_8=1, take x=Z_1, y=Z_3, z=Z_4.
    Identifying a one-form with a bivector using dx wedge dy wedge dz,
    alpha wedge d alpha has coefficient alpha dot curl(alpha).
    The harmless nonzero overall scalar does not alter the ideal.
    """
    x, y, z = sp.symbols("x y z")
    coordinates = (x, y, z)
    sections = {
        0: -x**2 - y * z,
        1: x,
        2: -x * z + y * x**2 + y**2 * z,
        3: y,
        4: z,
        5: -x**3 - z**2 - x * y * z,
        8: sp.Integer(1),
    }
    forms = [sp.Matrix([
        sp.expand(sections[j] * sp.diff(sections[i], t)
                  - sections[i] * sp.diff(sections[j], t))
        for t in coordinates
    ]) for i, j in PAIRS]

    def curl(form):
        return sp.Matrix([
            sp.diff(form[2], y) - sp.diff(form[1], z),
            sp.diff(form[0], z) - sp.diff(form[2], x),
            sp.diff(form[1], x) - sp.diff(form[0], y),
        ])

    curls = list(map(curl, forms))
    rows = {}
    for column, (i, j) in enumerate(MONOMIAL_PAIRS):
        coefficient = forms[i].dot(curls[j])
        if i != j:
            coefficient += forms[j].dot(curls[i])
        for exponent, scalar in sp.Poly(sp.expand(coefficient), *coordinates).terms():
            if scalar:
                rows.setdefault(exponent, [0] * len(MONOMIAL_PAIRS))[column] = scalar
    return sp.Matrix(list(rows.values()))


def main():
    quadrics = jacobi_quadrics()
    pluckers = tuple(plucker(indices) for indices in combinations(LABELS, 4))
    jacobi_matrix = coefficient_matrix(quadrics)
    plucker_matrix = coefficient_matrix(pluckers)
    jacobi_rank = jacobi_matrix.rank()
    plucker_rank = plucker_matrix.rank()
    assert jacobi_rank == 23
    assert plucker_rank == 35

    u, v = sp.symbols("u v")
    conic = conic_parametrization(u, v)
    assert all(sp.expand(f.subs(conic)) == 0 for f in quadrics)
    restrictions = [sp.Poly(p.subs(conic), u, v) for p in pluckers]
    restriction_matrix = sp.Matrix([
        [f.coeff_monomial(u**i * v**(4-i)) for i in range(5)]
        for f in restrictions
    ])
    restriction_rank = restriction_matrix.rank()
    assert restriction_rank == 5
    for indices, expected in (
        ("0134", 75 * u**4), ("0128", 30 * u**3 * v),
        ("0123", 90 * u**2 * v**2), ("0135", 60 * u * v**3),
        ("0345", -180 * v**4),
    ):
        assert sp.expand(plucker(indices).subs(conic) - expected) == 0

    witness = plucker("2348")
    assert sp.expand(witness.subs(conic)) == 0
    augmented_rank = jacobi_matrix.col_join(coefficient_matrix([witness])).rank()
    assert augmented_rank == 24

    local_matrix = independent_local_bracket_matrix()
    local_rank = local_matrix.rank()
    combined_rank = jacobi_matrix.col_join(local_matrix).rank()
    assert local_rank == combined_rank == 23

    jacobian = sp.Matrix(quadrics).jacobian(VARIABLES)
    conic_point = {a: 0 for a in VARIABLES}
    conic_point.update({A[3, 5]: 3, A[1, 2]: 5, A[0, 4]: 15})
    pencil_point = {a: 0 for a in VARIABLES}
    pencil_point[A[0, 1]] = 1
    assert all(f.subs(conic_point) == 0 for f in quadrics)
    assert all(f.subs(pencil_point) == 0 for f in quadrics)
    conic_tangent_rank = jacobian.subs(conic_point).rank()
    pencil_tangent_rank = jacobian.subs(pencil_point).rank()
    assert conic_tangent_rank == 19
    assert pencil_tangent_rank == 10

    print(json.dumps({
        "field": "Q (exact arithmetic)",
        "jacobi_quadratic_span_dimension": jacobi_rank,
        "plucker_quadratic_span_dimension": plucker_rank,
        "restriction_to_conic_rank": restriction_rank,
        "radical_degree_two_dimension_using_published_classification":
            plucker_rank - restriction_rank,
        "degree_two_nilradical_dimension_using_published_classification":
            plucker_rank - restriction_rank - jacobi_rank,
        "witness": str(witness),
        "rank_after_adding_witness": augmented_rank,
        "independent_local_bracket_rank": local_rank,
        "combined_local_and_published_rank": combined_rank,
        "jacobian_rank_at_conic_representative": conic_tangent_rank,
        "jacobian_rank_at_coordinate_pencil": pencil_tangent_rank,
        "not_checked": ["radical computation", "saturation", "nilradical support",
                        "all projective tangent spaces", "AS-regularity"],
    }, indent=2))


if __name__ == "__main__":
    main()
