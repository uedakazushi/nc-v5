#!/usr/bin/env python3
"""An exact non-AS boundary point in the full-support rank-18 incidence.

The input is a single explicit diagonal degeneration of the classical
four-tensor, not the output of a random search.  Its first relation remains
classical.  All one- and two-factor ranks and the first cubic overlap have
the required dimensions, but another cyclic cubic overlap is too large.
Thus the 78-dimensional Frobenius algebra is NOT quadratic.  This is not
a counterexample to a sufficient criterion that also assumes quadraticity.

All ranks used for the obstruction are over QQ.  The general first-Serre
routine falls back to QQ reduction whenever its modular exactness
certificate does not apply; that fallback is used for this bad point.
"""

import sympy as s

from check_classical_tensor import DIMS, flattening, tensor_entries
from check_global_recognition import relation_pair
from check_serre_recognition import Thread, first_serre_test
from check_tensor_obstruction import matrix_rank, pivot_columns


def column_basis(matrix):
    return matrix[:, pivot_columns(matrix)]


def boundary_point():
    classical, _ = tensor_entries()
    bad = {index: coefficient for index, coefficient in classical.items()
           if index[2] >= 2 or index[3] == 6}
    assert len(classical) == 48 and len(bad) == 34
    # The apparent weight -2 never occurs.  Thus the rescaled family is
    # precisely w_bad + t * (w_classical - w_bad), with no negative powers.
    assert not any(index[2] >= 2 and index[3] == 6 for index in classical)
    third_weights = (0, 0, -1, -1, -1)
    fourth_weights = (0, 0, 0, 0, 0, 0, -1)
    for index in classical:
        exponent = 1 + third_weights[index[2]] + fourth_weights[index[3]]
        assert exponent == (0 if index in bad else 1)

    # An honest special-linear destabilizer of w_bad.
    third_sl = (-21, -21, 14, 14, 14)
    fourth_sl = (-5, -5, -5, -5, -5, -5, 30)
    assert sum(third_sl) == sum(fourth_sl) == 0
    assert {third_sl[index[2]] + fourth_sl[index[3]]
            for index in bad} == {9}

    relation_spaces = [column_basis(flattening(bad, (i, (i + 1) % 4)))
                       for i in range(4)]
    return classical, bad, relation_spaces


def kronecker_end_dimension(quotient):
    arrows = [quotient[:, 5 * b:5 * (b + 1)] for b in range(3)]
    columns = []
    for side in (0, 1):
        for a in range(5):
            for b in range(5):
                unit = s.zeros(5)
                unit[a, b] = 1
                images = [(unit * arrow if side == 0 else -arrow * unit)
                          for arrow in arrows]
                columns.append(s.Matrix.vstack(*images).reshape(75, 1))
    return 50 - matrix_rank(s.Matrix.hstack(*columns))


def terminal_serre_test(first, second):
    """Small necessary gate, sufficient on the two recognized first-net fibers.

For a general first net this function does not certify the AS condition.
Returns the three ranks and dimensions of End_C(M), Ext_C^1, Ext_C^2.
"""
    thread = Thread(first, second)
    bases = [thread.dual_basis(3, 3, p) for p in range(4)]
    assert [len(basis) for basis in bases] == [1, 25, 50, 49]
    maps = [thread.differential(3, 3, p, bases[p - 1], bases[p])
            for p in range(1, 4)]
    assert maps[1] * maps[0] == s.zeros(50, 1)
    assert maps[2] * maps[1] == s.zeros(49, 25)
    ranks = [matrix_rank(matrix) for matrix in maps]
    assert ranks[0] == 1
    self_ext = [25 - ranks[1], 50 - ranks[1] - ranks[2], 49 - ranks[2]]
    return ranks, self_ext


def main():
    for parameter in (0, 1):
        first, second, _, _ = relation_pair(parameter)
        ranks, self_ext = terminal_serre_test(first, second)
        assert ranks == [1, 24, 26]
        assert self_ext == [1, 0, 23]
        print(f"t={parameter}: terminal Serre ranks {ranks}, completion self-Ext {self_ext}",
              flush=True)
    classical, bad, relations = boundary_point()
    single = [matrix_rank(flattening(bad, (i,))) for i in range(4)]
    adjacent = [space.cols for space in relations]
    assert single == [5, 3, 5, 7]
    assert adjacent == [5, 10, 5, 10]
    classical_first = column_basis(flattening(classical, (0, 1)))
    assert matrix_rank(classical_first.row_join(relations[0])) == 5

    overlaps = []
    for i in range(4):
        middle, last = (i + 1) % 4, (i + 2) % 4
        left = s.kronecker_product(relations[i], s.eye(DIMS[last]))
        right = s.kronecker_product(s.eye(DIMS[i]), relations[middle])
        overlaps.append(left.cols + right.cols
                        - matrix_rank(left.row_join(right)))
    assert overlaps == [7, 6, 3, 5]
    # Together with the flattening ranks, the first overlap proves all
    # conditions of I, including both contractions and all supports.
    assert overlaps[0] == 7

    quotient = s.Matrix.hstack(*relations[1].T.nullspace()).T
    assert quotient.shape == (5, 15) and matrix_rank(quotient) == 5
    assert kronecker_end_dimension(quotient) == 5
    # The last three source basis vectors map into a two-dimensional
    # target subspace, so this second net is also Kronecker-unstable.
    restricted_images = s.Matrix.hstack(
        *(quotient[:, 5 * b + 2:5 * b + 5] for b in range(3)))
    assert matrix_rank(restricted_images) == 2

    terminal_ranks, self_ext = terminal_serre_test(relations[0], relations[1])
    assert terminal_ranks == [1, 20, 20]
    assert self_ext == [5, 10, 29]

    dimensions, ranks, cohomology = first_serre_test(relations[0], relations[1])
    assert dimensions == [179, 1608, 3230, 2898]
    assert ranks == [179, 1357, 1363]
    totals = [sum(matrix) for matrix in cohomology]
    assert totals == [0, 72, 510, 1535]
    assert cohomology[1][3, 3] == 4

    print("Classical tensor: 48 terms; explicit boundary tensor: 34 terms.")
    print("First relation is exactly classical; one-factor ranks:", single)
    print("Adjacent ranks:", adjacent, "; cyclic cubic overlaps:", overlaps)
    print("Full-support rank-18 incidence holds; quadraticity fails at cyclic index 1.")
    print("Second-net endomorphism dimension 5; a 3-dimensional source maps into dimension 2.")
    print("Bad terminal Serre ranks:", terminal_ranks, "; completion self-Ext:", self_ext)
    print("SL destabilizer has tensor weight 9.")
    print("Dual-Serre dimensions:", dimensions, "; exact QQ ranks:", ranks)
    print("Total Ext_B^p(DB,B), p=0,1,2,3:", totals)
    print("All finite gates and obstruction certificates passed.")
    print("The first-Serre test is sufficient only on the two proved first-net fibers.")


if __name__ == "__main__":
    main()
