#!/usr/bin/env python3
"""Finite recognition of the classical first net of nc-v5.

2026-12-05 / v0.5.  Exact rational arithmetic only.
The manuscript proves that det(M)=0 and rank C4(M)=15 characterize
the classical net among all 5-by-5 nets, without an alternating hypothesis.
This script computes that finite certificate.  It does not test general
AS/noetherianity or claim that a rank-dropping net admits an AS completion.
"""

import json

import sympy as s

from check_relation_net import Z, classical_net, polynomial_net


def monomials(degree):
    return tuple(Z[0]**a * Z[1]**b * Z[2]**(degree-a-b)
                 for a in range(degree+1) for b in range(degree+1-a))


def coefficient_matrix(polynomials, degree):
    polys = [s.Poly(p, *Z, domain=s.QQ) for p in polynomials]
    return s.Matrix([[p.coeff_monomial(m) for p in polys]
                     for m in monomials(degree)])


def recognize_classical_net(matrix):
    """Return exact finite invariants; correctness is the manuscript theorem."""
    assert matrix.shape == (5, 5)
    assert all(s.Poly(p, *Z).total_degree() <= 1 for p in matrix)
    assert matrix.subs(dict.fromkeys(Z, 0)) == s.zeros(5)
    determinant = s.Poly(s.expand(matrix.det()), *Z, domain=s.QQ)
    quartics = coefficient_matrix(matrix.adjugate(), 4)
    assert quartics.shape == (15, 25)
    rank = quartics.rank()
    return {
        'determinant_zero': determinant.is_zero,
        'four_minor_coefficient_rank': rank,
        'classical': determinant.is_zero and rank == 15,
    }


def rank_drop_net():
    """A first-net brick of type (1,2,1), with no rigid Schur completion.

    The exclusion is proved in boundary_completions.tex and certified by
    check_rank_drop_completion.py and check_rank_drop_nonsingular.py.
    """
    z0, z1, z2 = Z
    return s.Matrix([[-z2, -z2, 0, 0, 0],
                     [z1, 0, -z2, 0, -z0],
                     [0, z0, 0, -z2, z1],
                     [0, 0, z0, z1, 0],
                     [0, 0, 0, 0, z2]])


def cycle_net():
    """A skew brick with a base point in its quadratic primitive kernel."""
    matrices = [s.zeros(5) for _ in range(3)]
    for j, edges in enumerate((((0, 1),), ((1, 2), (3, 4)),
                               ((2, 3), (4, 0)))):
        for a, b in edges:
            matrices[j][a, b] = 1
            matrices[j][b, a] = -1
    return matrices


def main():
    z0, z1, z2 = Z
    m0 = polynomial_net(classical_net())
    classical = recognize_classical_net(m0)
    assert classical == {'determinant_zero': True,
                         'four_minor_coefficient_rank': 15,
                         'classical': True}

    # A fixed change of rows and columns makes the input nonalternating.
    left, right = s.eye(5), s.eye(5)
    left[0, 1], left[3, 4] = 2, -1
    right[1, 4], right[2, 0] = 3, 1
    nonalternating = left*m0*right
    assert nonalternating + nonalternating.T != s.zeros(5)
    assert recognize_classical_net(nonalternating) == classical

    # Recover the multiplication form of the Artin quotient from its quadrics.
    q = s.Matrix([z0*z0, 2*z0*z1, 2*z0*z2+z1*z1, 2*z1*z2, z2*z2])
    assert (q.T*m0).applyfunc(s.expand) == s.zeros(1, 5)
    coeff = coefficient_matrix(q, 2)
    assert coeff.rank() == 5
    lam, = coeff.T.nullspace()
    quadratic_monomials = monomials(2)
    pairing = s.Matrix(3, 3, lambda i, j:
                       lam[quadratic_monomials.index(Z[i]*Z[j])])
    assert pairing.det() != 0
    cubic_span = coefficient_matrix([z*qi for z in Z for qi in q], 3)
    assert cubic_span.rank() == 10
    t = s.Symbol('t')
    assert s.expand((1+3*t+t*t)*(1-t)**3) == 1-5*t*t+5*t**3-t**5

    # A genuine first relation inclusion with generic rank four, but not
    # constant rank.  It must fail the finite classical recognition test.
    drop = rank_drop_net()
    drop_data = recognize_classical_net(drop)
    assert drop_data == {'determinant_zero': True,
                        'four_minor_coefficient_rank': 10,
                        'classical': False}
    assert drop.subs({z0: 0, z1: 0, z2: 1}).rank() == 4
    # The first and fifth rows vanish identically along this line.
    assert drop.subs(z2, 0)[0, :] == s.zeros(1, 5)
    assert drop.subs(z2, 0)[4, :] == s.zeros(1, 5)
    assert drop.subs({z0: 1, z1: 1, z2: 0}).rank() == 3
    relation_inclusion = s.Matrix(15, 5, lambda ij, a:
        s.Poly(drop[ij//3, a], *Z).coeff_monomial(Z[ij % 3]))
    assert relation_inclusion.rank() == 5
    qdrop = s.Matrix([z0*z1, z0*z2, z1*z2, z2*z2, z0*z0-z1*z1])
    assert (qdrop.T*drop).applyfunc(s.expand) == s.zeros(1, 5)

    print(json.dumps({
        'field': 'QQ',
        'classical': classical,
        'nonalternating_change_of_bases_recognized': True,
        'classical_artin_hilbert_function': [1, 3, 1],
        'classical_multiplication_pairing_determinant': str(pairing.det()),
        'rank_drop_example': drop_data,
        'rank_drop_relation_inclusion_rank': relation_inclusion.rank(),
        'rank_drop_line': 'z2=0',
        'rank_drop_example_AS_status': 'no completion by thm:mdrop-no-rigid-completion; not proved by this geometry entry',
    }, indent=2))


if __name__ == '__main__':
    main()
