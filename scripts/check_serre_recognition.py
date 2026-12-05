#!/usr/bin/env python3
"""Finite first-Serre test for the rank-18 nc-v5 incidence.

For a pair (R,S), compute the dual of the length-three Koszul bimodule
resolution of its 39-dimensional thread B.  Vanishing below the last term
is equivalent to nu_3^{-1}(B) being a module.  This is NECESSARY for the
infinite AS condition; this script does not turn one Serre step into all
steps, nor does it certify noetherianity.

The public function first_serre_test(R,S) accepts rational relation matrices
of sizes 15x5 and 15x10.  The command-line checks use the independently known
classical and Jordanian AS examples.  Ranks over QQ are certified by ranks
modulo 1000003 and the exact complex identities; if that certificate does
not prove exactness, the function falls back to rational row reduction.
The final finite count proves that no standard thread has a quadratic PBW
basis in any bases of its adjacent arrow spaces and any admissible path order.
"""
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_global_recognition import relation_pair
from check_tensor_obstruction import matrix_rank, pivot_columns


ARROWS = (5, 3, 5)
GRAM = s.Matrix([[1, 5, 10, 7], [0, 1, 3, 5],
                 [0, 0, 1, 5], [0, 0, 0, 1]])
CERTIFICATE_PRIME = 1000003


def quotient_coordinates(relations):
    """Projection to a monomial complement of a relation subspace."""
    ambient = relations.rows
    if relations.cols == 0:
        return s.eye(ambient), list(range(ambient))
    reduced, pivots = relations.T.rref()
    normal = [i for i in range(ambient) if i not in pivots]
    q = s.zeros(len(normal), ambient)
    for i, j in enumerate(normal):
        q[i, j] = 1
    for row, col in enumerate(pivots):
        for i, j in enumerate(normal):
            q[i, col] = -reduced[row, j]
    assert q * relations == s.zeros(len(normal), relations.cols)
    return q, normal


def coordinates(ambient_basis, vectors):
    rows = pivot_columns(ambient_basis.T)
    result = ambient_basis[rows, :].inv() * vectors[rows, :]
    assert ambient_basis * result == vectors
    return result


class Thread:
    def __init__(self, r, t):
        assert r.shape == (15, 5) and t.shape == (15, 10)
        assert matrix_rank(r) == 5 and matrix_rank(t) == 10
        left = s.kronecker_product(r, s.eye(5))
        right = s.kronecker_product(s.eye(5), t)
        common = left.row_join(-right)
        overlap = s.Matrix.hstack(*common.nullspace())
        assert overlap.cols == 7
        k = left * overlap[:25, :]
        assert matrix_rank(k) == 7

        # K_p is the degree-p Koszul syzygy space, in path order.
        self.k = {(i, i): s.ones(1, 1) for i in range(4)}
        self.k.update({(i, i + 1): s.eye(ARROWS[i]) for i in range(3)})
        self.k.update({(0, 2): r, (1, 3): t, (0, 3): k})
        self.words = {}
        self.q = {}
        self.normal = {}
        for i in range(4):
            for j in range(i, 4):
                self.words[i, j] = list(product(*(range(a) for a in ARROWS[i:j])))
                if j - i < 2:
                    rel = s.zeros(len(self.words[i, j]), 0)
                elif j - i == 2:
                    rel = self.k[i, j]
                else:
                    rel = common
                self.q[i, j], self.normal[i, j] = quotient_coordinates(rel)
                assert self.q[i, j].rows == GRAM[i, j]
        self.word_index = {key: {w: n for n, w in enumerate(words)}
                           for key, words in self.words.items()}

        # Coefficients in K_p -> V_i tensor K_{p-1}, and conversely.
        self.split_left = {}
        self.split_right = {}
        for (i, j), basis in self.k.items():
            if i == j:
                continue
            self.split_left[i, j] = coordinates(
                s.kronecker_product(s.eye(ARROWS[i]), self.k[i + 1, j]), basis)
            self.split_right[i, j] = coordinates(
                s.kronecker_product(self.k[i, j - 1], s.eye(ARROWS[j - 1])), basis)

    def multiply(self, i, j, k, x, y):
        wx = self.words[i, j][self.normal[i, j][x]]
        wy = self.words[j, k][self.normal[j, k][y]]
        return self.q[i, k][:, self.word_index[i, k][wx + wy]]

    def dual_basis(self, a, b, p):
        """Paths a -> j, reversed K_p(i,j), then i -> b."""
        return [(i, j, h, x, y)
                for (i, j), basis in self.k.items()
                if j - i == p and a <= j and i <= b
                for h in range(basis.cols)
                for x in range(int(GRAM[a, j]))
                for y in range(int(GRAM[i, b]))]

    def differential(self, a, b, p, source, target):
        """Dual Koszul differential C^{p-1} -> C^p."""
        positions = {v: n for n, v in enumerate(target)}
        entries = {}

        def add(row, col, value):
            if value:
                entries[row, col] = entries.get((row, col), 0) + value

        for col, (i, j, h, x, y) in enumerate(source):
            # Extending K on its initial end appends an arrow after its dual.
            if i > 0 and (i - 1, j) in self.k:
                coeff = self.split_left[i - 1, j]
                old_size = self.k[i, j].cols
                for arrow in range(ARROWS[i - 1]):
                    post = self.multiply(i - 1, i, b, arrow, y)
                    for new_h in range(self.k[i - 1, j].cols):
                        c = coeff[arrow * old_size + h, new_h]
                        if c:
                            for new_y, value in enumerate(post):
                                row = positions[i - 1, j, new_h, x, new_y]
                                add(row, col, c * value)
            # Extending K on its terminal end prepends an arrow to its dual.
            if j < 3 and (i, j + 1) in self.k:
                coeff = self.split_right[i, j + 1]
                for arrow in range(ARROWS[j]):
                    pre = self.multiply(a, j, j + 1, x, arrow)
                    for new_h in range(self.k[i, j + 1].cols):
                        c = (-1) ** p * coeff[h * ARROWS[j] + arrow, new_h]
                        if c:
                            for new_x, value in enumerate(pre):
                                row = positions[i, j + 1, new_h, new_x, y]
                                add(row, col, c * value)
        return s.SparseMatrix(len(target), len(source), entries)


def first_serre_test(r, t):
    """Return term dimensions, ranks, and all four cohomology matrices."""
    thread = Thread(r, t)
    dimensions = [0] * 4
    ranks = [0] * 3
    cohomology = [s.zeros(4) for _ in range(4)]
    for a in range(4):
        for b in range(4):
            bases = [thread.dual_basis(a, b, p) for p in range(4)]
            differentials = [thread.differential(a, b, p, bases[p - 1], bases[p])
                             for p in range(1, 4)]
            integer_maps = [DomainMatrix.from_Matrix(d).convert_to(s.QQ)
                            .clear_denoms(convert=True)[1] for d in differentials]
            for p in range(2):
                assert (integer_maps[p + 1] * integer_maps[p]).is_zero_matrix
            rr = [d.convert_to(s.GF(CERTIFICATE_PRIME)).rank() for d in integer_maps]
            if not (rr[0] == len(bases[0])
                    and rr[0] + rr[1] == len(bases[1])
                    and rr[1] + rr[2] == len(bases[2])):
                rr = [matrix_rank(d) for d in differentials]
            # In the other case each modular rank is a rational lower bound,
            # and the exact complex identities give the matching upper bound,
            # successively from C^0 onwards.  Thus these are exact QQ ranks.
            for p in range(4):
                dimensions[p] += len(bases[p])
                cohomology[p][a, b] = (len(bases[p])
                                      - (rr[p - 1] if p else 0)
                                      - (rr[p] if p < 3 else 0))
            for p in range(3):
                ranks[p] += rr[p]
    return dimensions, ranks, cohomology


def main():
    numerical_rank = s.Matrix([[1, 2, 3, 1]])
    serre = GRAM.inv() * GRAM.T
    inverse_three_serre = -GRAM.T.inv() * GRAM
    assert numerical_rank * inverse_three_serre == numerical_rank
    assert numerical_rank * serre == -numerical_rank
    assert all(value > 0 for value in numerical_rank)
    first_counts = [v for v in product(range(6), repeat=3) if sum(v) == 5]
    second_counts = [v for v in product(range(6), repeat=3) if sum(v) == 10]
    assert len(first_counts) == len(second_counts) == 21
    overlaps = {sum(a * b for a, b in zip(r, t))
                for r in first_counts for t in second_counts}
    assert overlaps == {0, 5, *range(8, 26)}
    assert 7 not in overlaps
    expected = -GRAM * GRAM.T.inv() * GRAM
    assert sum(expected) == 1097
    for parameter in (0, 1):
        r, t, _, _ = relation_pair(parameter)
        dimensions, ranks, cohomology = first_serre_test(r, t)
        assert dimensions == [179, 1608, 3230, 2898]
        assert ranks == [179, 1429, 1801]
        assert all(c == s.zeros(4) for c in cohomology[:3])
        assert cohomology[3] == expected
        print(f"t={parameter}: dual Koszul dimensions {dimensions}, ranks {ranks}", flush=True)
        print("  Ext_B^i(DB,B)=0 for i<3; Ext_B^3 corner dimensions:")
        print(cohomology[3], flush=True)
    print(f"QQ ranks certified using p={CERTIFICATE_PRIME} and exact complex identities.")
    print("One Serre step is a necessary, not sufficient, AS test.")
    print("Quadratic PBW obstruction: all 441 arrow-count pairs checked; overlap 7 impossible.")


if __name__ == "__main__":
    main()
