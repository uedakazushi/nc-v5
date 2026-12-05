#!/usr/bin/env python3
"""Exact finite representation candidates for classical-net completion.

The manuscript proves rigidity and the SL2 lift.  This script checks the
remaining Clebsch--Gordan enumeration and the two equivariant matrix ranks.
"""
from collections import Counter
import sympy as s


def tensor_f2(weights):
    result = Counter()
    for weight in weights:
        result.update(range(abs(2 - weight), 2 + weight + 1, 2))
    return result


def first_net():
    """The inclusion F4 -> F4 tensor F2 in the monomial bases."""
    matrices = [s.zeros(5) for _ in range(3)]
    for k in range(5):
        if k < 4:
            matrices[0][k + 1, k] = -s.Rational(4 - k, 4)
        matrices[1][k, k] = s.Rational(2 - k, 2)
        if k:
            matrices[2][k - 1, k] = s.Rational(k, 4)
    return matrices


def classical_quotient():
    """First transvectant F2 tensor F4 -> F4."""
    matrices = [s.zeros(5) for _ in range(3)]
    for k in range(5):
        if k:
            matrices[0][k - 1, k] = 2 * k
        matrices[1][k, k] = 2 * k - 4
        if k < 4:
            matrices[2][k + 1, k] = -2 * (4 - k)
    return matrices


def reducible_quotient():
    """Multiplication F2 tensor (F2 + 2F0) -> F4, zero on 2F0."""
    matrices = [s.zeros(5) for _ in range(3)]
    for j in range(3):
        for k in range(3):
            matrices[j][j + k, k] = 1
    return matrices


def sl2(weight):
    h, e, f = (s.zeros(weight + 1) for _ in range(3))
    for k in range(weight + 1):
        h[k, k] = weight - 2 * k
        if k:
            e[k - 1, k] = k
        if k < weight:
            f[k + 1, k] = weight - k
    return h, e, f


def check_equivariant(matrices, source_weights):
    quotient = s.Matrix.hstack(*matrices)
    for index in range(3):
        left = sl2(4)[index]
        source = s.diag(*(sl2(weight)[index] for weight in source_weights))
        action = s.kronecker_product(sl2(2)[index], s.eye(5))
        action += s.kronecker_product(s.eye(3), source)
        assert left * quotient == quotient * action
    assert quotient.rank() == 5


def main():
    types = [(4,), (2, 0, 0), (0, 0, 0, 0, 0)]
    assert all(sum(d + 1 for d in item) == 5 for item in types)
    possible = []
    for source in types:
        decomposition = tensor_f2(source)
        targets = [target for target in types
                   if all(decomposition[d] >= multiplicity
                          for d, multiplicity in Counter(target).items())]
        possible.extend((source, target) for target in targets)
        print("U =", source, "F2 tensor U =", dict(sorted(decomposition.items())),
              "possible W =", targets)
    assert possible == [((4,), (4,)), ((2, 0, 0), (4,))]
    first = first_net()
    for name, source, quotient, expected_rank in [
        ("classical", (4,), classical_quotient(), 18),
        ("reducible", (2, 0, 0), reducible_quotient(), 15),
    ]:
        check_equivariant(quotient, source)
        phi = sum((s.kronecker_product(first[j], quotient[j])
                   for j in range(3)), s.zeros(25))
        rank = phi.rank()
        assert rank == expected_rank
        print(name, "Phi rank =", rank, "kernel dimension =", 25 - rank)
    print("All finite candidate and rank checks passed over Q.")


if __name__ == "__main__":
    main()
