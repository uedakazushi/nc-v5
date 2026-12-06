"""Reproduce the two three-weight assignments and the fixed-form tangent rank."""

from collections import defaultdict

import sympy as s

from check_e21_coefficient_ranks import check_profile
from check_e21_rank_stratum_bounds import endomorphism_capacity, surviving_representatives
from check_e21_seven_weights import FIRST
from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET


def check_assignments():
    expected = {
        ((0, 3, 2), (1, 2, 2), (0, 2, 4, 6, 5, 1)): {
            (((1, 0), 1), ((1, 1), 2), ((1, 2), 2), ((2, 1), 2), ((2, 2), 1)),
        },
        ((1, 3, 1), (2, 1, 2), (1, 2, 5, 5, 4, 1)): {
            (((0, 0), 1), ((0, 1), 1), ((1, 0), 2), ((1, 1), 1),
             ((1, 2), 2), ((2, 1), 1), ((2, 2), 1)),
        },
    }
    observed = defaultdict(set)
    for a, b, ranks in surviving_representatives():
        if len(a) != 3:
            continue

        def collect(source, target, assignment):
            if endomorphism_capacity(source, target, assignment):
                observed[source, target, ranks].add(assignment)
            return False

        check_profile(a, b, ranks, accept_assignment=collect)
    assert observed == expected, observed
    print("Two three-weight coefficient-rank assignments verified.")


def check_fixed_form():
    u, v, w = s.symbols("u v w")
    first = [
        s.Matrix(5, 5, lambda i, j: FIRST[i, j] if FIRST_TARGET[i]-FIRST_SOURCE[j] == d else 0)
        for d in (-1, 0, 1)
    ]
    net = s.Matrix([[v, u, 0, 0, 0], [0, 0, u, 0, 0], [w, -v, 0, 0, u],
                    [0, 0, 0, w, v], [0, w, 0, 0, 0]])
    second = [net.diff(z) for z in (u, v, w)]
    tensor = s.kronecker_product
    incidence = sum((tensor(m, n) for m, n in zip(first, second)), s.zeros(25))
    assert incidence.rank() == 18
    left = s.Matrix.hstack(*incidence.T.nullspace()).T
    right = s.Matrix.hstack(*incidence.nullspace())
    units = [s.eye(25)[:, i].reshape(5, 5) for i in range(25)]
    tangent = s.Matrix.hstack(*(s.Matrix(list(left*tensor(m, delta)*right))
                               for m in first for delta in units))
    assert tangent.rank() == 22
    print("Fixed form: incidence rank 18 and second tangent rank 22.")


if __name__ == "__main__":
    check_assignments()
    check_fixed_form()
