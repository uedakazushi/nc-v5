#!/usr/bin/env python3
"""Independent small Koszul Hochschild complex versus incidence derivative."""
import sympy as s
from check_serre_recognition import Thread, GRAM, ARROWS, coordinates
from check_tensor_obstruction import matrix_rank
from check_global_recognition import incidence, schur_differential, gauge
from analyze_candidate import demo_pair


def cochains(thread, degree):
    return [(i, j, h, x)
            for (i, j), syzygies in thread.k.items()
            if j - i == degree
            for h in range(syzygies.cols)
            for x in range(int(GRAM[i, j]))]


def differential(thread, degree, source, target):
    positions = {entry: i for i, entry in enumerate(target)}
    entries = {}

    def add(row, col, value):
        if value:
            entries[row, col] = entries.get((row, col), 0) + value

    for col, (i, j, h, x) in enumerate(source):
        if i > 0 and (i - 1, j) in thread.k:
            coeff = thread.split_left[i - 1, j]
            old_size = thread.k[i, j].cols
            for arrow in range(ARROWS[i - 1]):
                value = thread.multiply(i - 1, i, j, arrow, x)
                for new_h in range(thread.k[i - 1, j].cols):
                    c = coeff[arrow * old_size + h, new_h]
                    for new_x, a in enumerate(value):
                        add(positions[i - 1, j, new_h, new_x], col, c * a)
        if j < 3 and (i, j + 1) in thread.k:
            coeff = thread.split_right[i, j + 1]
            for arrow in range(ARROWS[j]):
                value = thread.multiply(i, j, j + 1, x, arrow)
                for new_h in range(thread.k[i, j + 1].cols):
                    c = (-1) ** degree * coeff[h * ARROWS[j] + arrow, new_h]
                    for new_x, a in enumerate(value):
                        add(positions[i, j + 1, new_h, new_x], col, c * a)
    return s.SparseMatrix(len(target), len(source), entries)


def total_derivative(thread, r, t, basis2, koszul_last):
    quotient = s.Matrix.hstack(*t.T.nullspace()).T
    m = [r[list(range(j, 15, 3)), :] for j in range(3)]
    n = [quotient[:, 5*j:5*j+5] for j in range(3)]
    phi = incidence(m, n)
    left, right = schur_differential(phi)
    columns = []
    raw_to_relation = []
    quotient_change = quotient[:, thread.normal[1, 3]]
    coker_change = (left * s.kronecker_product(s.eye(5), quotient))[:, thread.normal[0, 3]].inv()
    kernel_in_r = coordinates(s.kronecker_product(r, s.eye(5)), thread.k[0, 3])
    kernel_change = coordinates(right, kernel_in_r)
    cochain_columns = []
    for side in (0, 1):
        for j in range(3):
            for a in range(5):
                for b in range(5):
                    elementary = s.zeros(5)
                    elementary[a, b] = 1
                    delta = (s.kronecker_product(elementary, n[j]) if side == 0
                             else s.kronecker_product(m[j], elementary))
                    columns.append(s.Matrix(list(left * delta * right)))
                    # Compare the actual maps, with the independently chosen
                    # bases of K and B_03 in the Koszul complex.
                    transformed = coker_change * left * delta * right * kernel_change
                    cochain_columns.append(s.Matrix(list(transformed.T)))
                    f, g = s.zeros(10, 5), s.zeros(5, 10)
                    if side == 0:
                        delta_r = s.zeros(15, 5)
                        delta_r[3*a+j, b] = 1
                        f = thread.q[0, 2] * delta_r
                    else:
                        delta_n = s.zeros(5, 15)
                        delta_n[a, 5*j+b] = 1
                        g = -quotient_change.inv() * delta_n * t
                    raw_to_relation.append(s.Matrix([
                        f[x, h] if (i, k) == (0, 2) else g[x, h]
                        for i, k, h, x in basis2]))
    total = s.Matrix.hstack(*columns)
    g = gauge(m, n)
    assert total * g == s.zeros(49, 109)
    # The Koszul convention in differential() has left-minus-right in
    # odd degree.  The incidence convention is its negative in degree 3.
    assert koszul_last * s.Matrix.hstack(*raw_to_relation) + s.Matrix.hstack(*cochain_columns) == s.zeros(49, 150)
    return matrix_rank(total), matrix_rank(g)


def check(name):
    r, t = demo_pair(name)
    thread = Thread(r, t)
    bases = [cochains(thread, degree) for degree in range(4)]
    dims = [len(basis) for basis in bases]
    assert dims == [4, 59, 100, 49]
    ds = [differential(thread, degree, bases[degree-1], bases[degree])
          for degree in range(1, 4)]
    assert ds[1] * ds[0] == s.zeros(100, 4)
    assert ds[2] * ds[1] == s.zeros(49, 59)
    ranks = [matrix_rank(matrix) for matrix in ds]
    assert ranks[0] == 3
    hh = [dims[j] - ([0] + ranks)[j] - (ranks + [0])[j]
          for j in range(4)]
    total_rank, gauge_rank = total_derivative(thread, r, t, bases[2], ds[2])
    assert ranks[2] == total_rank
    assert gauge_rank - 50 == ranks[1]
    if name == "classical":
        assert hh == [1, 3, 21, 23]
    elif name == "jordanian":
        assert hh == [1, 1, 0, 4]
    elif name == "quadratic-boundary":
        assert hh == [1, 4, 22, 23]
    print({"example": name, "cochain_dimensions": dims,
           "differential_ranks": ranks, "HH_dimensions": hh,
           "total_Petri_rank": total_rank, "raw_gauge_rank": gauge_rank}, flush=True)


if __name__ == "__main__":
    for example in ("classical", "jordanian", "quadratic-boundary"):
        check(example)
    print("Exact rational checks: complex identities, ranks, and the complete 49x150 Koszul/Petri identity agree.")
