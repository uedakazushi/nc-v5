#!/usr/bin/env python3
"""Exact certificates for the first-net restrictions (2026-12-05 / v0.8).

The universal results are proved in first_net_stability.tex using the
hereditary Euler form and the Atkinson--Lloyd / Atkinson classification.
This script checks the small Euler table and concrete boundary examples.
It does not claim that any of the boundary nets has an AS completion.
"""
import json

import sympy as s

from analyze_candidate import analyze_first_net
from check_global_recognition import incidence
from check_jordanian_completion import net_schur_rank
from check_net_geometry import rank_drop_net
from check_relation_net import Z, polynomial_net


def cycle_net():
    """A skew brick with a base point in its quadratic primitive kernel."""
    matrices = [s.zeros(5) for _ in range(3)]
    for j, edges in enumerate((((0, 1),), ((1, 2), (3, 4)),
                               ((2, 3), (4, 0)))):
        for a, b in edges:
            matrices[j][a, b] = 1
            matrices[j][b, a] = -1
    return matrices


def check_euler_form():
    values = {(a, b): 5*a - 10*b - a*a - b*b + 3*a*b
              for a in range(1, 6) for b in range(a)}
    assert len(values) == 15 and min(values.values()) == 0
    assert [d for d, value in values.items() if value == 0] == [(3, 2), (5, 0)]
    # Zero Euler value is excluded by splitting, not by a strict inequality.
    for a in range(1, 6):
        assert values[a, 0] == a * (5-a)
        assert values[a, a-1] == (a-3)**2
    return {f"{a},{b}": value for (a, b), value in values.items()}


def check_rank_drop_block():
    z0, z1, z2 = Z
    matrix = rank_drop_net()
    data = analyze_first_net(matrix)
    assert data["schur_rank"] == 49
    assert data["primitive_kernel_degrees"] == [1, 2]
    assert data["rank_drop_divisor_degree"] == 1
    assert data["AS_necessary_exclusions"] == []
    e = s.eye(5)
    source = s.Matrix.hstack(-e[:, 3], e[:, 2], e[:, 0]-e[:, 1],
                             e[:, 1], e[:, 4])
    target = s.Matrix.hstack(e[:, 1], e[:, 2], e[:, 3], e[:, 0], e[:, 4])
    block = target.inv() * matrix * source
    assert block[3:, :3] == s.zeros(2, 3)
    assert block[3:, 3:].det() == -z2**2
    # The (3,3) proper subrepresentation gives strict semistability.
    assert net_schur_rank([matrix.diff(z) for z in Z]) == 49
    return {"kernel_degrees": [1, 2], "h": data["rank_drop_divisor"],
            "schur_rank": 49, "quotient_conic": str(block[3:, 3:].det()),
            "AS_completion": "unresolved"}


def check_basepoint_cycle():
    z0, z1, z2 = Z
    matrices = cycle_net()
    matrix = polynomial_net(matrices)
    vector = s.Matrix([z1**2, z2**2, z0*z1, z1*z2, z0*z2])
    assert matrix + matrix.T == s.zeros(5)
    assert (matrix * vector).applyfunc(s.expand) == s.zeros(5, 1)
    assert (matrix.adjugate() - vector * vector.T).applyfunc(s.expand) == s.zeros(5)
    data = analyze_first_net(matrix)
    assert data["schur_rank"] == 49
    assert data["primitive_kernel_degrees"] == [2, 2]
    assert data["rank_drop_divisor_degree"] == 0
    assert data["four_minor_coefficient_rank"] == 12
    assert data["AS_necessary_exclusions"] == []
    assert matrices[0].rank() == 2
    assert matrix.subs({z0: 1, z1: 1, z2: 1}).rank() == 4
    assert vector.subs({z0: 1, z1: 0, z2: 0}) == s.zeros(5, 1)
    return {"kernel": [str(x) for x in vector], "h": 1,
            "schur_rank": 49, "four_minor_coefficient_rank": 12,
            "rank_at_basepoint": 2, "AS_completion": "unresolved"}


def check_linear_kernel_completion_blocks():
    """Universal block identities, not a search for an actual completion."""
    a = s.Matrix(5, 5, s.symbols("a0:25"))
    b = s.Matrix(5, 5, s.symbols("b0:25"))
    identity, zero = s.eye(5), s.zeros(5)
    k = s.BlockMatrix([[zero, -b, a], [b, zero, -identity],
                       [-a, identity, zero]]).as_explicit()
    indices = list(range(5, 15)) + list(range(5))
    reordered = k.extract(indices, indices)
    d = s.BlockMatrix([[zero, -identity], [identity, zero]]).as_explicit()
    lower_left = s.Matrix.hstack(-b, a)
    upper_right = s.Matrix.vstack(b, -a)
    left = s.BlockMatrix([[s.eye(10), s.zeros(10, 5)],
                          [-lower_left*d.inv(), identity]]).as_explicit()
    right = s.BlockMatrix([[s.eye(10), -d.inv()*upper_right],
                           [s.zeros(5, 10), identity]]).as_explicit()
    expected = s.diag(d, a*b-b*a)
    assert (left*reordered*right-expected).applyfunc(s.expand) == s.zeros(15)
    # Both elementary multipliers have determinant one. Hence the rank is
    # 10 + rank([a,b]) over any field after every specialization.
    c = s.Matrix(5, 5, s.symbols("c0:25"))
    matrices = [rank_drop_net().diff(z) for z in Z]
    phi = incidence(matrices, [c, a, b])
    e = s.eye(5)
    source = s.Matrix.hstack(-e[:, 3], e[:, 2], e[:, 0]-e[:, 1],
                             e[:, 1], e[:, 4])
    target = s.Matrix.hstack(e[:, 1], e[:, 2], e[:, 3], e[:, 0], e[:, 4])
    block = s.kronecker_product(target.inv(), identity)*phi*s.kronecker_product(source, identity)
    assert block[15:, :15] == s.zeros(10, 15)
    assert block[15:, 15:] == s.diag(-b, b)
    return {"koszul_flattening_rank_identity": "10 + rank([A,B])",
            "M_drop_bottom_block": "diag(-N2,N2)",
            "general_completion_constraint": "rank(N2) in {2,3,4}",
            "nonzero_determinant_completion_constraint": "rank(N2) in {2,3}; determinant singular at [0:0:1]",
            "method": "universal polynomial identities; rank implications use the manuscript proof"}


def check_excluded_examples():
    z0, z1, z2 = Z
    skew3 = s.Matrix([[0, -z2, z1], [z2, 0, -z0], [-z1, z0, 0]])
    split = s.diag(skew3, s.Matrix([[z0, z1], [z2, z0+z2]]))
    data = analyze_first_net(split)
    assert data["primitive_kernel_degrees"] == [1, 1]
    assert data["schur_rank"] < 49
    assert any("kernel degrees" in x for x in data["AS_necessary_exclusions"])
    low = analyze_first_net(s.diag(z0, z1, z2, 0, 0))
    assert low["stratum"] == "generic_rank_at_most_three"
    assert any("rank at most three" in x for x in low["AS_necessary_exclusions"])
    return {"split_linear_kernels": data["AS_necessary_exclusions"],
            "generic_rank_three": low["AS_necessary_exclusions"]}


def check_arrow_group_obstruction():
    z0, z1, z2 = Z
    matrices = [s.eye(5), s.diag(0, 1, 2, 3, 4), s.zeros(5)]
    for i in range(4):
        matrices[2][i, i+1] = 1
    assert net_schur_rank(matrices) == 49
    assert s.Matrix.hstack(*[x.reshape(25, 1) for x in matrices]).rank() == 3
    t = s.Symbol("t", nonzero=True)
    weights = (6, 3, 0, -3, -6)
    arrow_weights = (1, 1, -2)
    assert sum(weights) == sum(arrow_weights) == 0
    left = s.diag(*(t**a for a in weights))
    right = s.diag(*(t**(-a) for a in weights))
    for matrix, weight in zip(matrices, arrow_weights):
        assert (t**weight * left * matrix * right - t*matrix).applyfunc(s.expand) == s.zeros(5)
    determinant = s.prod(z0+i*z1 for i in range(5))
    assert s.expand(polynomial_net(matrices).det()-determinant) == 0
    return {"schur_rank": 49, "left_weights": weights,
            "right_weights": tuple(-a for a in weights),
            "arrow_weights": arrow_weights, "tensor_weight": 1,
            "determinant": str(determinant), "AS_completion": "unresolved"}


def main():
    results = {
        "field": "QQ",
        "euler_nonnegative_table": check_euler_form(),
        "linear_kernel_boundary": check_rank_drop_block(),
        "quadratic_kernel_basepoint": check_basepoint_cycle(),
        "linear_kernel_completion_blocks": check_linear_kernel_completion_blocks(),
        "excluded_examples": check_excluded_examples(),
        "arrow_SL3_semistability_obstruction": check_arrow_group_obstruction(),
        "scope": "Universal exclusions use the manuscript proofs; boundary AS completions are not asserted",
    }
    print(json.dumps(results, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
