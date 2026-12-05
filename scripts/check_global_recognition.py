#!/usr/bin/env python3
"""Exact two-net reconstruction and completion calculations for nc-v5.

The rank-18 incidence is a finite global parameter space.  These checks do
not assert that every incidence point is Koszul or noetherian.
"""
import sympy as s

from check_classical_tensor import tensor_entries, flattening
from check_jordanian import self_duality, path_twist, T
from check_tensor_obstruction import matrix_rank, pivot_columns


def basis(matrix):
    return matrix[:, pivot_columns(matrix)]


def vec(matrix):
    return s.Matrix(list(matrix))


def relation_pair(parameter):
    entries, _ = tensor_entries()
    r = s.kronecker_product(self_duality(4), self_duality(2))
    r = basis(r * flattening(entries, (0, 1)))
    q = s.kronecker_product(self_duality(2), self_duality(4))
    q = basis(q * flattening(entries, (1, 2)))
    r = path_twist(4, 2, inverse=True).subs(T, parameter) * r
    q = path_twist(2, 4, inverse=True).subs(T, parameter) * q
    quotient = s.Matrix.hstack(*q.T.nullspace()).T
    assert quotient.shape == (5, 15) and quotient * q == s.zeros(5, 10)
    m = [r[list(range(j, 15, 3)), :] for j in range(3)]
    n = [quotient[:, 5*j:5*j+5] for j in range(3)]
    return r, q, m, n


def incidence(m, n):
    return sum((s.kronecker_product(m[j], n[j]) for j in range(3)), s.zeros(25))


def schur_differential(phi):
    """Return L,R with d(D-C A^-1 B)=L(dPhi)R for a rank-18 minor."""
    cols = pivot_columns(phi)
    rows = pivot_columns(phi[:, cols].T)
    assert len(rows) == len(cols) == 18
    other_rows = [i for i in range(25) if i not in rows]
    other_cols = [i for i in range(25) if i not in cols]
    ai = phi[rows, cols].inv()
    left = s.zeros(7, 25)
    right = s.zeros(25, 7)
    lc = -phi[other_rows, cols] * ai
    rc = -ai * phi[rows, other_cols]
    for j, row in enumerate(rows):
        left[:, row] = lc[:, j]
    for j, row in enumerate(other_rows):
        left[j, row] = 1
    for j, col in enumerate(cols):
        right[col, :] = rc[j, :]
    for j, col in enumerate(other_cols):
        right[col, j] = 1
    assert left * phi == s.zeros(7, 25)
    assert phi * right == s.zeros(25, 7)
    return left, right


def gauge(m, n):
    """Lie action of GL(R), GL(V0), GL(V1), GL(V2), GL(W)."""
    columns = []
    for group, size in enumerate((5, 5, 3, 5, 5)):
        for a in range(size):
            for b in range(size):
                e = s.zeros(size)
                e[a, b] = 1
                dm = [s.zeros(5) for _ in range(3)]
                dn = [s.zeros(5) for _ in range(3)]
                if group == 0:
                    dm = [-x * e for x in m]
                elif group == 1:
                    dm = [e * x for x in m]
                elif group == 2:
                    dm[a] = m[b]
                    dn[b] = -n[a]
                elif group == 3:
                    dn = [-x * e for x in n]
                else:
                    dn = [e * x for x in n]
                columns.append(s.Matrix.vstack(*(vec(x) for x in dm + dn)))
    return s.Matrix.hstack(*columns)


def check_point(parameter):
    r, q, m, n = relation_pair(parameter)
    phi = incidence(m, n)
    assert matrix_rank(phi) == 18
    kernel = s.Matrix.hstack(*phi.nullspace())
    overlap = s.kronecker_product(r, s.eye(5)) * kernel
    quotient = s.Matrix.hstack(*n)
    assert matrix_rank(overlap) == 7
    assert s.kronecker_product(s.eye(5), quotient) * overlap == s.zeros(25, 7)
    entries = {(i, j, k, l): overlap[(i*3+j)*5+k, l]
               for i in range(5) for j in range(3)
               for k in range(5) for l in range(7)
               if overlap[(i*3+j)*5+k, l]}
    assert [matrix_rank(flattening(entries, (i, (i+1) % 4)))
            for i in range(4)] == [5, 10, 5, 10]
    assert [matrix_rank(flattening(entries, (i,)))
            for i in range(4)] == [5, 3, 5, 7]
    assert matrix_rank(basis(flattening(entries, (0, 1))).row_join(r)) == 5
    assert matrix_rank(basis(flattening(entries, (1, 2))).row_join(q)) == 10

    left, right = schur_differential(phi)
    columns = []
    for side in (0, 1):
        for j in range(3):
            for a in range(5):
                for b in range(5):
                    e = s.zeros(5)
                    e[a, b] = 1
                    delta = (s.kronecker_product(e, n[j]) if side == 0
                             else s.kronecker_product(m[j], e))
                    columns.append(vec(left * delta * right))
    differential = s.Matrix.hstack(*columns)
    g = gauge(m, n)
    assert differential * g == s.zeros(49, 109)
    expected = (26, 103) if parameter == 0 else (45, 105)
    assert (matrix_rank(differential), matrix_rank(g)) == expected
    fixed = differential[:, 75:]
    vertical = g[75:, 59:]
    assert vertical.shape == (75, 50)
    assert matrix_rank(vertical) == 49 and matrix_rank(fixed) == 26
    assert fixed * vertical == s.zeros(49, 50)
    pivot_rows = pivot_columns(vertical.T)
    normal_columns = [i for i in range(75) if i not in pivot_rows]
    normal = fixed[:, normal_columns]
    independent_equations = pivot_columns(normal.T)
    minor = normal[independent_equations, :].det()
    assert len(normal_columns) == len(independent_equations) == 26 and minor != 0
    expected_minor = (-2**73 * 3**31 * 5**20 if parameter == 0
                      else s.Rational(2**35 * 3**10 * 5**23, 7**4))
    assert minor == expected_minor
    print(f"t={parameter}: Phi rank18; overlap7; recovered tensor ranks(5,10,5,10)")
    print(f"  total Schur differential rank={expected[0]}, gauge rank={expected[1]}")
    print("  fixed-first-net differential rank26; vertical orbit49; normal minor", minor)
    print("  26 normal coordinates:", normal_columns)
    print("  26 independent Schur entries:", independent_equations)


if __name__ == "__main__":
    check_point(0)
    check_point(1)
    print("All computations are exact over Q. AS recognition requires the manuscript conditions.")
