#!/usr/bin/env python3
"""Exact certificates for the natural Jacobi scheme of V_5.

2026-12-05 / v0.3.  Run: python scripts/check_jacobi_scheme.py

The global conclusions use the proofs in papers/sections/jacobi_scheme.tex:
Borel's fixed-point theorem upgrades one tangent computation to all of Gr;
the presentation of m_C^2 proves that the displayed radical generators work
in every degree.  No probabilistic rank, numerical approximation, or full
Groebner/radical computation is used.  The full nilpotence exponent and length
of the vertex-supported nilradical are not computed.
"""

from itertools import combinations, combinations_with_replacement
import json

import sympy as sp
from sympy.polys.domains import QQ
from sympy.polys.matrices import DomainMatrix

import check_poisson as cp
from check_tensor_obstruction import exterior_action, irreducible_basis


def polynomial_rows(polynomials, degree):
    monomials = tuple(combinations_with_replacement(range(21), degree))
    positions = {m: i for i, m in enumerate(monomials)}
    rows = {}
    for i, f in enumerate(polynomials):
        row = {}
        for exponents, coefficient in sp.Poly(f, *cp.VARIABLES).terms():
            m = tuple(j for j, e in enumerate(exponents) for _ in range(e))
            row[positions[m]] = QQ.convert(coefficient)
        rows[i] = row
    return rows, len(monomials)


def echelon(rows, number_of_columns):
    matrix = DomainMatrix(rows, (len(rows), number_of_columns), QQ)
    reduced, pivots = matrix.rref()
    data = reduced.to_sparse().to_dod()
    return {pivot: data[i] for i, pivot in enumerate(pivots)}


def reduce_row(row, basis):
    result = dict(row)
    for pivot, vector in sorted(basis.items()):
        coefficient = result.get(pivot)
        if coefficient:
            for j, value in vector.items():
                result[j] = result.get(j, QQ.zero) - coefficient * value
                if not result[j]:
                    del result[j]
    return result


def add_row(row, basis):
    result = reduce_row(row, basis)
    if not result:
        return False
    pivot = min(result)
    coefficient = result[pivot]
    basis[pivot] = {j: value / coefficient for j, value in result.items()}
    return True


def exterior_projection():
    representation = {
        kind: exterior_action(6, 4, kind) for kind in ('h', 'e', 'f')
    }
    basis = irreducible_basis(representation, [12, 8, 6, 4, 0])
    return basis.inv()


def check_projective_tangents(projection):
    wedge4 = tuple(combinations(range(7), 4))
    selected = list(range(22)) + [34]
    normal_columns = [i for i, indices in enumerate(wedge4)
                      if indices[:2] == (0, 1)]
    normal_map = projection[selected, normal_columns]
    minor_rows = [0, 1, 2, 3, 4, 5, 6, 13, 14, 15]
    minor = normal_map[minor_rows, :]
    assert minor.det() == -388800000
    assert normal_map.rank() == 10

    point = {a: sp.Integer(0) for a in cp.VARIABLES}
    point.update({cp.A[3, 5]: 3, cp.A[1, 2]: 5, cp.A[0, 4]: 15})
    jacobian = sp.Matrix(cp.jacobi_quadrics()).jacobian(cp.VARIABLES)
    assert jacobian.subs(point).rank() == 19
    return {
        'grassmann_borel_fixed_point_normal_rank': 10,
        'normal_minor_determinant': -388800000,
        'conic_representative_jacobian_rank': 19,
    }


def check_radical_generators():
    p = cp.plucker
    q = cp.jacobi_quadrics()
    extra_quadrics = (
        p('0145'), p('0148'), p('0234') - 2*p('0135'),
        p('0134') + 5*p('0238'), p('0123') + p('0248'),
        3*p('0124') + 5*p('0345'), p('0358') - 3*p('0128'),
    )
    radical_quadrics = q + extra_quadrics
    assert cp.coefficient_matrix(radical_quadrics).rank() == 30
    u, v = sp.symbols('u v')
    conic = cp.conic_parametrization(u, v)
    assert all(sp.expand(f.subs(conic)) == 0 for f in radical_quadrics)

    # Coordinates U=u^2, V=uv, W=v^2 on the plane spanned by the conic.
    U = cp.A[2, 8]/3
    V = cp.A[2, 3]/4
    W = cp.A[3, 5]/6
    plane = {
        a: sp.Poly(value, u, v).coeff_monomial(u*u)*U
        + sp.Poly(value, u, v).coeff_monomial(u*v)*V
        + sp.Poly(value, u, v).coeff_monomial(v*v)*W
        for a, value in conic.items()
    }
    plane_linears = tuple(sp.expand(a-plane[a]) for a in cp.VARIABLES
                          if a not in (cp.A[2, 8], cp.A[2, 3], cp.A[3, 5]))
    assert len(plane_linears) == 18
    lifts = (p('0134')/75, p('0128')/30, p('0123')/90,
             p('0135')/60, -p('0345')/180)
    images = (U**2, U*V, U*W, V*W, W**2)
    assert all(sp.expand(a.subs(conic)-b.subs(conic)) == 0
               for a, b in zip(lifts, images))

    # The eight first relations of (U,V,W)^2 in k[U,V,W]/(V^2-UW).
    def eight_relations(b):
        return (
            V*b[0]-U*b[1], W*b[0]-U*b[2], V*b[1]-U*b[2],
            W*b[1]-U*b[3], V*b[2]-U*b[3], W*b[2]-U*b[4],
            V*b[3]-U*b[4], W*b[3]-V*b[4],
        )
    kernel_cubics = tuple(a*b for a in plane_linears for b in lifts)
    kernel_cubics += eight_relations(lifts)
    assert len(kernel_cubics) == 98
    assert all(sp.expand(f.subs(conic)) == 0 for f in kernel_cubics)

    i3_rows, ncols = polynomial_rows(
        [a*f for f in q for a in cp.VARIABLES], 3)
    i3_rank = len(echelon(i3_rows, ncols))
    assert i3_rank == 483
    quadratic_products, _ = polynomial_rows(
        [a*f for f in radical_quadrics for a in cp.VARIABLES], 3)
    basis = echelon(quadratic_products, ncols)
    assert len(basis) == 585
    ell = 2*cp.A[0, 1]-5*cp.A[2, 3]
    cubics = (ell*p('0128'), ell*p('0123'), ell*p('0135'))
    cubic_rows, _ = polynomial_rows(cubics, 3)
    assert all(add_row(row, basis) for row in cubic_rows.values())
    assert len(basis) == 588
    kernel_rows, _ = polynomial_rows(kernel_cubics, 3)
    assert all(not reduce_row(row, basis) for row in kernel_rows.values())

    # The two reduced cones meet in Spec k[U,V,W]/(U,V,W)^2.
    plane_variables = sp.symbols('U V W')
    substitution = dict(zip((cp.A[2, 8], cp.A[2, 3], cp.A[3, 5]),
                            (3*plane_variables[0], 4*plane_variables[1],
                             6*plane_variables[2])))
    plane_monomials = [plane_variables[i]*plane_variables[j]
                       for i, j in combinations_with_replacement(range(3), 2)]
    restriction_rows = []
    for indices in combinations(cp.LABELS, 4):
        f = p(indices).subs(plane, simultaneous=True).subs(substitution)
        f = sp.Poly(f, *plane_variables)
        restriction_rows.append([f.coeff_monomial(m) for m in plane_monomials])
    assert sp.Matrix(restriction_rows).rank() == 6
    return {
        'radical_quadratic_generators': 30,
        'radical_additional_cubic_generators': 3,
        'jacobi_degree_three_rank': i3_rank,
        'radical_quadrics_degree_three_product_rank': 585,
        'radical_degree_three_rank': 588,
        'nilradical_degree_three_dimension': 105,
        'all_98_kernel_cubics_verified': True,
        'intersection_length': 4,
        'intersection_hilbert_function': [1, 3],
    }


def check_nilradical_not_square_zero(projection):
    wedge2 = tuple(combinations(range(7), 2))
    wedge4 = tuple(combinations(range(7), 4))
    positions4 = {index: i for i, index in enumerate(wedge4)}
    monomials2 = tuple(combinations_with_replacement(range(21), 2))
    square = sp.zeros(35, len(monomials2))
    for column, (i, j) in enumerate(monomials2):
        indices = wedge2[i]+wedge2[j]
        if len(set(indices)) != 4:
            continue
        sign = (-1)**sum(indices[a] > indices[b]
                         for a in range(4) for b in range(a+1, 4))
        square[positions4[tuple(sorted(indices))], column] = 2*sign
    coefficients = projection*square
    polynomials = [{monomials2[j]: QQ.convert(coefficients[i, j])
                    for j in range(len(monomials2)) if coefficients[i, j]}
                   for i in range(35)]
    equations = [polynomials[i] for i in list(range(22))+[34]]
    weights = [12-2*sum(indices) for indices in wedge2]
    equation_weights = [sum(weights[j] for j in next(iter(f)))
                        for f in equations]

    weight = 12
    monomials4 = tuple(m for m in combinations_with_replacement(range(21), 4)
                       if sum(weights[j] for j in m) == weight)
    columns = {m: i for i, m in enumerate(monomials4)}
    rows = []
    for f, fw in zip(equations, equation_weights):
        for m in monomials2:
            if sum(weights[j] for j in m)+fw == weight:
                rows.append({columns[tuple(sorted(m+n))]: c
                             for n, c in f.items()})
    basis = echelon(dict(enumerate(rows)), len(monomials4))
    assert (len(rows), len(monomials4), len(basis)) == (217, 433, 207)

    # This polynomial is 1/20 times
    # nu=20 beta_0126 - 5 beta_0135 + 2 beta_0234,
    # the highest-weight coordinate in the omitted F6 summand.
    nu_over_20 = polynomials[22]
    pair_position = {indices: i for i, indices in enumerate(wedge2)}
    explicit_nu = {}
    for indices, coefficient in (((0, 1, 2, 6), 20),
                                  ((0, 1, 3, 5), -5),
                                  ((0, 2, 3, 4), 2)):
        i, j, k, ell = indices
        for left, right, sign in (((i, j), (k, ell), 1),
                                  ((i, k), (j, ell), -1),
                                  ((i, ell), (j, k), 1)):
            monomial = tuple(sorted((pair_position[left], pair_position[right])))
            explicit_nu[monomial] = explicit_nu.get(monomial, QQ.zero) \
                + QQ(coefficient*sign)
    assert {m: c/20 for m, c in explicit_nu.items() if c} == nu_over_20
    witness_square = {}
    for m, a in nu_over_20.items():
        for n, b in nu_over_20.items():
            column = columns[tuple(sorted(m+n))]
            witness_square[column] = witness_square.get(column, QQ.zero)+a*b
    assert add_row(witness_square, basis)
    assert len(basis) == 208
    return {
        'weight_12_degree_four_matrix_shape': [217, 433],
        'weight_12_jacobi_rank': 207,
        'rank_after_adding_nilradical_square': 208,
        'nilradical_square_is_nonzero': True,
        'nilpotence_exponent_lower_bound': 3,
    }


def main():
    projection = exterior_projection()
    result = {'field': 'Q (exact arithmetic)'}
    result.update(check_projective_tangents(projection))
    result.update(check_radical_generators())
    result.update(check_nilradical_not_square_zero(projection))
    result['not_computed'] = ['full nilradical length', 'nilpotence exponent',
                              'vertex primary component']
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
