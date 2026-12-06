"""Check E21 transposition with u,w exchanged and count residual profile orbits."""

from collections import Counter

import sympy as s

from check_e21_coefficient_ranks import surviving_profiles
from check_e21_seven_weights import FIRST
from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET


def check_symmetry():
    u, v, w = s.symbols("u v w")
    coefficients = (u, v, w)
    net = s.Matrix(5, 5, lambda i, j: FIRST[i, j]
                   * coefficients[FIRST_TARGET[i]-FIRST_SOURCE[j]+1] if FIRST[i, j] else 0)
    left = s.Matrix([[1, 0, 0, 0, 0], [0, 0, -1, 0, 0], [0, 1, -1, 0, 0],
                     [0, 0, 0, 0, 1], [0, 0, 0, -1, 0]])
    right = s.Matrix([[1, 0, 0, 0, 0], [0, 0, 1, 0, 0], [0, -1, -1, 0, 0],
                      [0, 0, 0, 0, -1], [0, 0, 0, 1, 0]])
    assert left.det() == right.det() == 1
    assert left*net == net.T.xreplace({u: w, w: u})*right
    assert s.diag(*FIRST_SOURCE)*left == left*s.diag(*FIRST_TARGET)
    assert s.diag(*FIRST_TARGET)*right == right*s.diag(*FIRST_SOURCE)


if __name__ == "__main__":
    check_symmetry()
    profiles = surviving_profiles()
    paired = {(min(a, b), max(a, b), r) for a, b, r in profiles if (b, a, r) in profiles}
    dimensions = {(a, b) for a, b, _ in paired}
    counts = Counter(len(a) for a, _, _ in paired)
    unpaired = sum((b, a, r) not in profiles for a, b, r in profiles)
    assert len(profiles) == 728 and unpaired == 21
    assert len(dimensions) == 73 and len(paired) == 421
    assert counts == {3: 76, 4: 209, 5: 136}, counts
    print("Unpaired candidates:", unpaired)
    print("Representatives:", len(dimensions), len(paired), dict(sorted(counts.items())))
