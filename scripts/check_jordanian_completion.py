#!/usr/bin/env python3
"""Exact certificates for Jordanian-first-net completion recognition.

The manuscript proves the lifting, ordinary Schur/rigidity preservation,
and classification of every completion.  This script certifies the path-
order gauge, exp/log and three-tensor identities, the known representative,
and the finite rank gates.  It does not infer global classification from
samples or impose a fixed nilpotence index on infinitesimal deformations.
"""
import sympy as s

from check_completion_classification import first_net, classical_quotient
from check_global_recognition import incidence, schur_differential
from check_jordanian import representation, path_twist, T, assert_zero
from check_tensor_obstruction import matrix_rank


def exp_nilpotent(a):
    out = s.eye(a.rows)
    power = s.eye(a.rows)
    for n in range(1, a.rows + 1):
        power = power * a
        if not any(power):
            return out
        out += power / s.factorial(n)
    raise AssertionError("matrix is not nilpotent within its dimension")


def log_one_minus(e):
    out = s.zeros(e.rows)
    power = s.eye(e.rows)
    for n in range(1, e.rows + 1):
        power = power * e
        if not any(power):
            return out
        out -= power / n
    raise AssertionError("matrix is not nilpotent within its dimension")


def gauge(d):
    h, e, _ = representation(d)
    out = s.zeros(d + 1)
    hfall = s.eye(d + 1)
    epower = s.eye(d + 1)
    for n in range(d + 1):
        out += T ** n * hfall * epower / s.factorial(n)
        hfall = hfall * (h - n * s.eye(d + 1))
        epower = epower * e
    return out


def relation_matrix(matrices):
    result = s.zeros(15, 5)
    for j, matrix in enumerate(matrices):
        for a in range(5):
            result[3 * a + j, :] = matrix[a, :]
    return result


def first_net_gauge():
    r = relation_matrix(first_net())
    ha, ea, _ = representation(4)
    hb, eb, _ = representation(2)
    g4, g2 = gauge(4), gauge(2)
    expected4 = s.eye(5)
    expected4[0, 1] = expected4[1, 2] = 2 * T
    expected4[3, 4] = -4 * T
    expected4[0, 2] = 2 * T ** 2
    expected2 = s.eye(3)
    expected2[0, 1] = T
    assert g4 == expected4 and g2 == expected2
    assert g4.det() == g2.det() == 1
    oriented = (s.eye(15) - T * s.kronecker_product(ha, eb)
                + T ** 2 * s.kronecker_product(ha * (ha - s.eye(5)), eb ** 2) / 2)
    path = path_twist(4, 2, inverse=True)
    assert_zero(s.kronecker_product(g4, g2) * path * r - oriented * r * g4)
    print("First-net orientation gauge: all coefficients agree over Q[t].")
    return r, g4.subs(T, 1), g2.subs(T, 1)


def nilpotent_block(n):
    result = s.zeros(n)
    for j in range(1, n):
        result[j - 1, j] = j
    return result


def check_operators(nu, title):
    ha, ea, _ = representation(4)
    hb, eb, _ = representation(2)
    na = -log_one_minus(ea) / 2
    nb = -log_one_minus(eb) / 2
    eu = s.eye(nu.rows) - exp_nilpotent(-2 * nu)
    assert_zero(-log_one_minus(eu) / 2 - nu)
    f = exp_nilpotent(2 * s.kronecker_product(hb, nu))
    fi = exp_nilpotent(-2 * s.kronecker_product(hb, nu))
    d1 = s.kronecker_product(nb, s.eye(nu.rows)) + s.kronecker_product(s.eye(3), nu)
    d0 = s.kronecker_product(eb, s.eye(nu.rows)) + s.kronecker_product(s.eye(3), eu)
    assert_zero(f * fi - s.eye(f.rows))
    assert_zero(f * exp_nilpotent(-2 * d1) * fi - (s.eye(f.rows) - d0))
    ia, ib, iu = s.eye(5), s.eye(3), s.eye(nu.rows)
    fab = s.kronecker_product(exp_nilpotent(2 * s.kronecker_product(ha, nb)), iu)
    fbu = s.kronecker_product(ia, f)
    fau = exp_nilpotent(2 * s.kronecker_product(ha, ib, nu))
    combined = exp_nilpotent(2 * s.kronecker_product(ha, d1))
    assert_zero(fau * fbu * fab - fbu * combined)
    print(title, ": exp/log, action conjugacy, three-factor identity checked over Q.")


def net_schur_rank(matrices):
    """Rank of the 75x50 endomorphism equations for a 5x5 ternary net."""
    assert len(matrices) == 3 and all(x.shape == (5, 5) for x in matrices)
    theta = []
    for side in (0, 1):
        for a in range(5):
            for b in range(5):
                unit = s.zeros(5)
                unit[a, b] = 1
                delta = ([-x * unit for x in matrices] if side == 0
                         else [unit * x for x in matrices])
                theta.append(s.Matrix.vstack(*(s.Matrix(list(x)) for x in delta)))
    return matrix_rank(s.Matrix.hstack(*theta))


def finite_gate_ranks(r, relation):
    """Exact Schur and relative-rigidity ranks for any rank-18 input pair."""
    quotient = s.Matrix.hstack(*relation.T.nullspace()).T
    matrices = [r[list(range(j, 15, 3)), :] for j in range(3)]
    n = [quotient[:, 5*j:5*j+5] for j in range(3)]
    phi = incidence(matrices, n)
    assert matrix_rank(quotient) == 5 and matrix_rank(phi) == 18
    left, right = schur_differential(phi)
    psi = []
    for j in range(3):
        for a in range(5):
            for b in range(5):
                unit = s.zeros(5)
                unit[a, b] = 1
                psi.append(s.Matrix(list(left * s.kronecker_product(matrices[j], unit) * right)))
    ranks = (net_schur_rank(n), matrix_rank(s.Matrix.hstack(*psi)))
    return ranks


def gates(r, relation):
    ranks = finite_gate_ranks(r, relation)
    assert ranks == (49, 26)
    return ranks


def known_representatives(r, g4, g2):
    ha, ea, _ = representation(4)
    hb, eb, _ = representation(2)
    q0 = s.Matrix.hstack(*classical_quotient())
    scl = s.Matrix.hstack(*q0.nullspace())
    rj = path_twist(4, 2, inverse=True).subs(T, 1) * r
    sj = path_twist(2, 4, inverse=True).subs(T, 1) * scl
    shat = s.kronecker_product(g2, s.eye(5)) * sj
    nb = -log_one_minus(eb) / 2
    nu = g4.inv() * (-log_one_minus(ea) / 2) * g4
    quotient = s.Matrix.hstack(*shat.T.nullspace()).T
    action = s.kronecker_product(nb, s.eye(5)) + s.kronecker_product(s.eye(3), nu)
    assert_zero(quotient * action * shat)
    assert_zero(nu ** 5)
    untwisted = exp_nilpotent(2 * s.kronecker_product(hb, nu)) * shat
    assert matrix_rank(untwisted.row_join(s.kronecker_product(s.eye(3), g4.inv()) * scl)) == 10
    print("Known Jordanian second relation untwists to the classical GL5 orbit.")
    print("Classical finite gates:", gates(r, scl))
    print("Jordanian finite gates:", gates(rj, sj))


def main():
    r, g4, g2 = first_net_gauge()
    known_representatives(r, g4, g2)
    check_operators(nilpotent_block(5), "Jordan type (5)")
    check_operators(s.diag(nilpotent_block(3), nilpotent_block(2)), "Jordan type (3,2)")
    # Regular representation of dual numbers: epsilon^2=0.  The perturbation
    # has nonzero infinitesimal trace and need not preserve the residue's index.
    epsilon = s.Matrix([[0, 1], [0, 0]])
    residue = nilpotent_block(2)
    perturbation = s.Matrix([[1, 2], [3, 4]])
    lift = s.kronecker_product(residue, s.eye(2)) + s.kronecker_product(perturbation, epsilon)
    assert lift ** 2 != s.zeros(4) and lift ** 4 == s.zeros(4)
    check_operators(lift, "Unrestricted dual-number lift")
    print("All Jordanian completion certificates passed.")


if __name__ == "__main__":
    main()
