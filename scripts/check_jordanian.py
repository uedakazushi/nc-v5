#!/usr/bin/env python3
"""Exact coordinate checks for the Jordanian family of the V_5 helix.

The product is the known rising-factorial universal deformation formula.
These checks fix its signs, H=h/2 normalization, composition/path-order
flip, and the first relation net. They are not a finite test for AS
regularity: the filtered proof is in papers/sections/jordanian.tex.

Run from the repository root with Python 3 and SymPy:
    python scripts/check_jordanian.py
"""

import sympy as s

from check_classical_tensor import flattening, tensor_entries


T = s.Symbol("t")
Z = s.symbols("z0:3")
PAIRS = ((4, 2), (2, 4), (4, 6), (6, 4))


def rising(a, n):
    return s.prod(a + k for k in range(n))


def falling(a, n):
    return s.prod(a - k for k in range(n))


def representation(d):
    """Matrices on e_i=x^(d-i)y^i, with [H,E]=E and [E,F]=2H."""
    h = s.diag(*(s.Rational(d, 2) - i for i in range(d + 1)))
    e = s.SparseMatrix(d + 1, d + 1, {(i - 1, i): i for i in range(1, d + 1)})
    f = s.SparseMatrix(d + 1, d + 1, {(i + 1, i): d - i for i in range(d)})
    return h, e, f


def self_duality(d):
    """SL(2)-equivariant F_d^* -> F_d, in the two monomial bases."""
    return s.SparseMatrix(
        d + 1, d + 1,
        {(d - i, i): (-1) ** i * s.binomial(d, i) for i in range(d + 1)},
    )


def assert_zero(matrix):
    assert all(s.expand(x) == 0 for x in matrix)


def composition_twist(left_degree, right_degree, inverse=False):
    """Composition order: H on the left (target), E on the right (source)."""
    h, _, _ = representation(left_degree)
    _, e, _ = representation(right_degree)
    h_factor = s.eye(left_degree + 1)
    e_power = s.eye(right_degree + 1)
    result = s.zeros((left_degree + 1) * (right_degree + 1))
    for k in range(right_degree + 1):
        scalar = (T if inverse else -T) ** k / s.factorial(k)
        result += scalar * s.kronecker_product(h_factor, e_power)
        h_factor = h_factor * (h + (-k if inverse else k) * s.eye(left_degree + 1))
        e_power = e_power * e
    return result


def path_twist(source_degree, target_degree, inverse=False):
    """Path order: E on the source, rising/falling H on the target."""
    m, n = source_degree, target_degree
    result = s.zeros((m + 1) * (n + 1))
    for i in range(m + 1):
        for j in range(n + 1):
            beta = s.Rational(n, 2) - j
            for k in range(i + 1):
                h_factor = falling(beta, k) if inverse else rising(beta, k)
                result[(i - k) * (n + 1) + j, i * (n + 1) + j] = (
                    (T if inverse else -T) ** k * h_factor
                    * falling(i, k) / s.factorial(k)
                )
    return result


def path_to_composition(m, n):
    return s.SparseMatrix(
        (m + 1) * (n + 1), (m + 1) * (n + 1),
        {(j * (m + 1) + i, i * (n + 1) + j): 1
         for i in range(m + 1) for j in range(n + 1)},
    )


def check_normalizations():
    for d in (2, 4, 6):
        h, e, f = representation(d)
        assert h * e - e * h == e
        assert h * f - f * h == -f
        assert e * f - f * e == 2 * h
        assert e ** (d + 1) == s.zeros(d + 1)
        assert max(abs(h[i, i]) for i in range(d + 1)) <= 3
        duality = self_duality(d)
        for generator in (h, e, f):
            assert generator * duality == -duality * generator.T


def check_vandermonde(bound=6):
    alpha, beta = s.symbols("alpha beta")
    for r in range(bound + 1):
        for q in range(bound + 1):
            left = rising(alpha, r) * rising(alpha + beta + r, q)
            left /= s.factorial(r) * s.factorial(q)
            right = sum(
                rising(alpha, r + q - u) * rising(beta, u)
                / (s.factorial(r) * s.factorial(q - u) * s.factorial(u))
                for u in range(q + 1)
            )
            assert s.expand(left - right) == 0, (r, q)
    return (bound + 1) ** 2


def check_twists():
    for m, n in PAIRS:
        direct = path_twist(m, n)
        inverse = path_twist(m, n, inverse=True)
        identity = s.eye((m + 1) * (n + 1))
        assert_zero(direct * inverse - identity)
        assert_zero(inverse * direct - identity)
        assert direct.is_upper and inverse.is_upper
        assert all(direct[i, i] == inverse[i, i] == 1 for i in range(identity.rows))
        flip = path_to_composition(m, n)
        assert_zero(direct - flip.T * composition_twist(n, m) * flip)
        assert_zero(inverse - flip.T * composition_twist(n, m, inverse=True) * flip)
        _, source_e, _ = representation(m)
        target_h, _, _ = representation(n)
        assert direct.diff(T).subs(T, 0) == -s.kronecker_product(source_e, target_h)


def first_classical_relations():
    """F_4 in F_4 tensor F_2, also checked against the existing 4-tensor."""
    _, _, source_f = representation(4)
    _, _, target_f = representation(2)
    lowering = s.kronecker_product(source_f, s.eye(3))
    lowering += s.kronecker_product(s.eye(5), target_f)
    highest = s.zeros(15, 1)
    highest[1], highest[3] = 1, -1  # e_0 tensor q_1 - e_1 tensor q_0
    columns = [highest]
    for k in range(1, 5):
        columns.append(lowering * columns[-1] / (5 - k))
    relations = s.Matrix.hstack(*columns)
    assert relations.rank() == 5

    # The tensor script uses arrows F_d^*, not F_d. Transfer its first
    # flattening column space before comparing the two relation spaces.
    entries, _ = tensor_entries()
    tensor_relations = s.kronecker_product(self_duality(4), self_duality(2))
    tensor_relations *= flattening(entries, (0, 1))
    assert tensor_relations.rank() == 5
    assert relations.row_join(tensor_relations).rank() == 5

    for which in range(3):
        source = representation(4)[which]
        target = representation(2)[which]
        total = s.kronecker_product(source, s.eye(3))
        total += s.kronecker_product(s.eye(5), target)
        assert total * relations == relations * representation(4)[which]
    return relations


def first_relation_net():
    relations = path_twist(4, 2, inverse=True) * first_classical_relations()
    return s.Matrix(5, 5, lambda i, k: sum(
        Z[j] * relations[3 * i + j, k] for j in range(3)
    ))


def check_first_net():
    z0, z1, z2 = Z
    matrix = first_relation_net()
    expected = s.Matrix([
        [z1 - T*z0, z2/4, -T*z2/2, 3*T**2*z2/2, -6*T**3*z2],
        [-z0, z1/2 - 3*T*z0/2, z2/2, -3*T*z2/2, 6*T**2*z2],
        [0, -3*z0/4, -3*T*z0/2, 3*z2/4, -3*T*z2],
        [0, 0, -z0/2, -T*z0 - z1/2, z2],
        [0, 0, 0, -z0/4, -z1],
    ])
    assert_zero(matrix - expected)
    determinant = -s.Rational(3, 8) * T * z0
    determinant *= T*z0*z1 + z0*z2 - z1**2
    determinant *= 6*T**2*z0**2 + T*z0*z1 + z0*z2 - z1**2
    assert s.expand(matrix.det() - determinant) == 0
    assert matrix.subs(T, 0).det() == 0
    assert matrix.subs({T: 0, z0: 0, z1: 1, z2: 0}).rank() == 4
    assert s.Poly(determinant, *Z).coeff_monomial(z0**3 * z2**2) == -3*T/8
    return s.factor(determinant)


def main():
    check_normalizations()
    count = check_vandermonde()
    check_twists()
    determinant = check_first_net()
    print("H=h/2, E, F and equivariant self-dual bases: verified exactly")
    print("Polynomial Vandermonde identities checked:", count, "(0 <= r,s <= 6)")
    print("Adjacent representation pairs:", PAIRS)
    print("Polynomial inverse twists and composition/path-order flips: verified exactly")
    print("First relation space from classical 4-tensor: rank 5, exact agreement")
    print("First relation family: rank 5 (invertible polynomial twist)")
    print("Classical first net: generic rank 4, determinant identically zero")
    print("Jordanian first net determinant:", determinant)
    print("Coefficient of z0^3*z2^2: -3*t/8; every nonzero fiber has nonzero determinant")
    print("All checks passed. AS regularity uses the proof in the manuscript.")


if __name__ == "__main__":
    main()
