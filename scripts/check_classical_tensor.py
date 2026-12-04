#!/usr/bin/env python3
"""Exact SL(2)-invariant tensor for the standard V_5 helix.

Arrow spaces are the duals of Sym^4, Sym^2, Sym^4, Sym^6, in bases dual
to x^(d-i)y^i. A tensor in their product is specified as a multilinear form
on the four binary-form spaces. Only its projective class matters.

The formula is ((f0,f1)_1,(f2,f3)_3)_4 using unnormalized transvectants.
The mathematical identification with the classical helix uses its known
SL(2)-representations and the Frobenius property; the ranks checked here
are not a standalone proof of AS regularity for arbitrary tensors.
"""

from functools import reduce
from itertools import product
from math import comb, factorial, gcd

import sympy as s
from sympy.polys.matrices import DomainMatrix

DIMS = (5, 3, 5, 7)
DEGREES = tuple(d - 1 for d in DIMS)


def falling(a, n):
    return factorial(a) // factorial(a - n) if a >= n >= 0 else 0


def transvectant_coefficient(d, e, r, i, j):
    """Coefficient of x^(d+e-r-i-j)y^(i+j-r) in the r-th transvectant."""
    return sum(
        (-1) ** q * comb(r, q)
        * falling(d - i, r - q) * falling(i, q)
        * falling(e - j, q) * falling(j, r - q)
        for q in range(r + 1)
    )


def tensor_entries():
    entries = {}
    for i, j, k, l in product(*(range(d) for d in DIMS)):
        if i + j + k + l != 8:
            continue
        u, v = i + j - 1, k + l - 3
        if not (0 <= u <= 4 and 0 <= v <= 4):
            continue
        coefficient = (
            transvectant_coefficient(4, 2, 1, i, j)
            * transvectant_coefficient(4, 6, 3, k, l)
            * transvectant_coefficient(4, 4, 4, u, v)
        )
        if coefficient:
            entries[(i, j, k, l)] = coefficient
    scale = reduce(gcd, entries.values())
    return {index: value // scale for index, value in entries.items()}, scale


def flattening(entries, row_axes):
    col_axes = tuple(a for a in range(4) if a not in row_axes)
    rows = list(product(*(range(DIMS[a]) for a in row_axes)))
    cols = list(product(*(range(DIMS[a]) for a in col_axes)))

    def coefficient(row, col):
        index = [0] * 4
        for axis, value in zip(tuple(row_axes) + col_axes, row + col):
            index[axis] = value
        return entries.get(tuple(index), 0)

    return s.Matrix([[coefficient(row, col) for col in cols] for row in rows])


def verify_invariance(entries):
    """Check the three sl_2 infinitesimal invariance equations exactly."""
    for index in product(*(range(d) for d in DIMS)):
        assert sum(DEGREES[a] - 2*index[a] for a in range(4)) * entries.get(index, 0) == 0
        raising = lowering = 0
        for axis in range(4):
            if index[axis] > 0:
                neighbor = list(index)
                neighbor[axis] -= 1
                raising += index[axis] * entries.get(tuple(neighbor), 0)
            if index[axis] < DEGREES[axis]:
                neighbor = list(index)
                neighbor[axis] += 1
                lowering += (DEGREES[axis]-index[axis]) * entries.get(tuple(neighbor), 0)
        assert raising == 0, ("raising", index, raising)
        assert lowering == 0, ("lowering", index, lowering)


def tangent_calculation(entries):
    """Exact tangent and gauge ranks for the two determinantal conditions.

    At a rank-r matrix M, tangent equations for rank<=r are L*dM*R=0,
    where rows of L span the left kernel and columns of R span the right
    kernel. Their coefficients are rational and ranks are computed over QQ.
    No conclusion about higher-order unobstructedness is built into this check.
    """
    indices = list(product(*(range(d) for d in DIMS)))
    positions = {index: pos for pos, index in enumerate(indices)}
    equations = []
    for axes in ((0, 1), (1, 2)):
        other = tuple(a for a in range(4) if a not in axes)
        row_indices = list(product(*(range(DIMS[a]) for a in axes)))
        col_indices = list(product(*(range(DIMS[a]) for a in other)))
        matrix = flattening(entries, axes)
        left_kernel = matrix.T.nullspace()
        right_kernel = matrix.nullspace()
        for left in left_kernel:
            left_support = [(i, v) for i, v in enumerate(left) if v]
            for right in right_kernel:
                right_support = [(i, v) for i, v in enumerate(right) if v]
                equation = {}
                for i, lv in left_support:
                    for j, rv in right_support:
                        index = [0] * 4
                        for axis, value in zip(axes + other, row_indices[i] + col_indices[j]):
                            index[axis] = value
                        equation[positions[tuple(index)]] = lv * rv
                equations.append(equation)
    linearization = s.SparseMatrix(
        len(equations), len(indices), lambda i, j: equations[i].get(j, 0)
    )

    gauge_columns = []
    for axis in range(4):
        for target in range(DIMS[axis]):
            for source in range(DIMS[axis]):
                column = {}
                for index, value in entries.items():
                    if index[axis] == source:
                        new_index = list(index)
                        new_index[axis] = target
                        pos = positions[tuple(new_index)]
                        column[pos] = column.get(pos, 0) + value
                gauge_columns.append(column)
    gauge = s.SparseMatrix(
        len(indices), len(gauge_columns), lambda i, j: gauge_columns[j].get(i, 0)
    )
    rank_linearization = DomainMatrix.from_Matrix(linearization).rank()
    rank_gauge = DomainMatrix.from_Matrix(gauge).rank()
    assert linearization.shape == (425, 525)
    assert gauge.shape == (525, 108)
    assert rank_linearization == 402
    assert rank_gauge == 102
    assert linearization * gauge == s.zeros(425, 108)
    tangent_dim = 525 - rank_linearization
    quotient_dim = tangent_dim - rank_gauge
    assert tangent_dim == 123
    assert quotient_dim == 21
    return linearization.shape, rank_linearization, rank_gauge, tangent_dim, quotient_dim


def main():
    entries, scale = tensor_entries()
    verify_invariance(entries)
    ranks = [flattening(entries, (i, (i+1) % 4)).rank() for i in range(4)]
    one_factor_ranks = [flattening(entries, (i,)).rank() for i in range(4)]
    assert ranks == [5, 10, 5, 10]
    assert one_factor_ranks == list(DIMS)
    assert len(entries) == 48

    # Check the finite-window overlap without constructing the full algebra.
    R0 = s.Matrix.hstack(*flattening(entries, (0, 1)).columnspace())
    R1 = s.Matrix.hstack(*flattening(entries, (1, 2)).columnspace())
    left = s.kronecker_product(R0, s.eye(DIMS[2]))
    right = s.kronecker_product(s.eye(DIMS[0]), R1)
    overlap = left.cols + right.cols - left.row_join(right).rank()
    assert overlap == 7
    tangent_shape, linear_rank, orbit_dim, tangent_dim, quotient_dim = tangent_calculation(entries)

    print("Tensor format:", DIMS)
    print("Formula: ((f0,f1)_1,(f2,f3)_3)_4")
    print("Common integer factor removed:", scale)
    print("Nonzero coefficients:", len(entries), "of", s.prod(DIMS))
    print("sl_2 invariance: verified exactly")
    print("Adjacent 2|2 flattening ranks:", ranks)
    print("One-factor flattening ranks:", one_factor_ranks)
    print("First-window cubic overlap dimension:", overlap)
    print("Determinantal tangent matrix:", tangent_shape, "rank", linear_rank)
    print("Affine tangent dimension:", tangent_dim)
    print("Gauge orbit tangent dimension:", orbit_dim)
    print("First-order tangent quotient dimension:", quotient_dim)
    print("Gauge directions satisfy all tangent equations: verified exactly")
    print("All checks passed. AS regularity comes from the geometric identification.")


if __name__ == "__main__":
    main()
