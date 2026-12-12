#!/usr/bin/env python3
"""Exact certificates for the first-net restrictions (2026-12-05 / v0.10).

The universal results are proved in first_net_stability.tex using the
hereditary Euler form and the Atkinson--Lloyd / Atkinson classification.
This script checks the small Euler table and concrete boundary examples.
The cycle net and both scalar-quotient orbits have no AS completion by
the exhaustive proofs in boundary_completions.tex. The corresponding
completion entries certify the separate exhaustive finite calculations.
"""
import json

import sympy as s

from analyze_candidate import analyze_first_net
from check_global_recognition import incidence
from check_jordanian_completion import net_schur_rank
from check_net_geometry import cycle_net, rank_drop_net
from check_relation_net import Z, polynomial_net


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
    assert "linear primitive kernel" in data["AS_necessary_exclusions"][0]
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
            "AS_completion": "excluded_by_thm_mdrop_no_rigid_completion"}


def check_scalar_quotient_orbits():
    """Verify both normal forms and the extension quotient of dimension three."""
    z0, z1, z2 = Z
    k = s.Matrix([[0, -z2, z1], [z2, 0, -z0], [-z1, z0, 0]])
    # C -> z^t C modulo z2*P_1 identifies Ext^1(P_z2,K) with binary quadrics.
    c = s.Matrix(3, 1, lambda i, j: sum(s.Symbol(f"c{i}{a}")*Z[a]
                                       for a in range(3)))
    variables = sorted(c.free_symbols - set(Z), key=str)
    f = (s.Matrix(Z).T*c)[0].expand().subs(z2, 0)
    extension_map = s.Matrix([s.Poly(f, z0, z1).coeff_monomial(m)
                             for m in (z0**2, z0*z1, z1**2)]).jacobian(variables)
    assert extension_map.rank() == 3
    gauges = [k[:, j] for j in range(3)] + [z2*s.eye(3)[:, j] for j in range(3)]
    gauge_matrix = s.Matrix.hstack(*[s.Matrix([g[i].diff(z) for i in range(3)
                                               for z in Z]) for g in gauges])
    assert gauge_matrix.rank() == 6
    assert extension_map*gauge_matrix == s.zeros(3, 6)
    forms = {
        "basepoint_free": s.Matrix([[z0, 0], [0, z1], [0, 0]]),
        "common_root": s.Matrix([[z0, z1], [0, 0], [0, 0]]),
    }
    results = {}
    for name, block in forms.items():
        matrix = k.row_join(block).col_join(s.zeros(2, 3).row_join(z2*s.eye(2)))
        report = analyze_first_net(matrix)
        assert report["schur_rank"] == 49
        assert report["primitive_kernel_degrees"] == [1, 2]
        assert report["rank_drop_divisor_degree"] == 1
        assert "linear primitive kernel" in report["AS_necessary_exclusions"][0]
        binary = list(s.Matrix(Z).T*block)
        assert s.gcd_list(binary) == (1 if name == "basepoint_free" else z0)
        if name == "common_root":
            assert matrix.subs({z0: 0, z1: 1, z2: 0}).rank() == 2
        results[name] = {"extension_pencil": [str(x) for x in binary],
                         "kernel_degrees": [1, 2], "schur_rank": 49,
                         "AS_completion": "excluded_by_thm_scalar_quotient_no_rigid_completion"}
    return {"extension_dimension": 3, "normal_forms": results,
            "scope": "All complex Schur nets with scalar quotient Q=ell*I2; not all double-line quotients"}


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
            "rank_at_basepoint": 2, "AS_completion": "excluded_by_thm_cycle_no_rigid_completion"}


def check_cycle_rigid_determinant():
    """Certify the infinitesimal identities used to exclude det(N) != 0."""
    matrices = cycle_net()
    def unit(n, a, b):
        result = s.zeros(n)
        result[a, b] = 1
        return result
    e = lambda a, b: unit(5, a, b)
    triples = [
        (e(0, 2)+e(3, 4), e(2, 0)+e(4, 3), unit(3, 1, 0)),
        (e(1, 4)+e(3, 2), e(2, 3)+e(4, 1), unit(3, 2, 0)),
        (s.diag(-1, -1, -2, -1, -2), s.diag(1, 1, 0, 1, 0), s.diag(0, 1, 1)),
    ]
    for left, right, arrow in triples:
        for q in range(3):
            assert (left*matrices[q] + matrices[q]*right
                    + sum((arrow[q, p]*matrices[p] for p in range(3)), s.zeros(5))) == s.zeros(5)
    return {"stabilizer_identities": 3,
            "rigid_Schur_completion_requires": "det(N)=0 and generic rank(N)=4",
            "method": "exact identities plus the manuscript's rigidity and common top/socle proof",
            "all_AS_completions": "excluded_by_the_exhaustive_manuscript_proof_and_check_cycle_completion"}


def check_rank_drop_rigid_stabilizer():
    """Exact Lie and group identities; the completion theorem is in the text."""
    def unit(n, a, b):
        result = s.zeros(n)
        result[a, b] = 1
        return result
    def cocharacter(operator, weights, parameter):
        result, identity = s.zeros(operator.rows), s.eye(operator.rows)
        for weight in weights:
            projector = identity
            for other in weights:
                if other != weight:
                    projector = projector*(operator-other*identity)/(weight-other)
            result += parameter**weight*projector
        return result.applyfunc(s.expand)
    e = lambda a, b: unit(5, a, b)
    x0, y0 = 2*e(1, 4)+e(2, 0)+e(3, 1), -e(2, 4)+e(3, 0)
    x1, y1 = e(1, 0)-2*e(2, 4)+e(3, 2), e(2, 1)+e(3, 4)
    rotation = s.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 0]])
    xr = 4*e(0, 4)-e(1, 2)+e(2, 1)-e(4, 0)
    yr = -2*e(0, 4)-2*e(1, 4)-e(2, 3)+e(3, 2)+e(4, 0)+e(4, 1)
    diagonal = s.diag(-1, -1, 0)
    xd, yd = s.diag(0, 1, 1, 2, 0), s.diag(0, 0, 1, 1, 0)
    matrices = [rank_drop_net().diff(z) for z in Z]
    triples = [(x0, unit(3, 2, 0), y0), (x1, unit(3, 2, 1), y1),
               (xr, rotation, yr), (xd, diagonal, yd),
               (-s.eye(5), s.eye(3), s.zeros(5))]
    for left, arrow, right in triples:
        for j in range(3):
            assert (left*matrices[j] + sum((arrow[j, k]*matrices[k] for k in range(3)),
                                            s.zeros(5)) - matrices[j]*right) == s.zeros(5)
    assert x0*x1 == x1*x0 and y0*y1 == y1*y0
    u, v, t = s.symbols('u v t', nonzero=True)
    left, right = u*x0+v*x1, u*y0+v*y1
    assert left**3 == s.zeros(5) and right**2 == s.zeros(5)
    arrow = s.eye(3)+u*unit(3, 2, 0)+v*unit(3, 2, 1)
    for j in range(3):
        transformed = sum((arrow[j, k]*matrices[k] for k in range(3)), s.zeros(5))
        assert ((s.eye(5)+left+left**2/2)*transformed
                - matrices[j]*(s.eye(5)+right)).applyfunc(s.expand) == s.zeros(5)
    left = cocharacter(xr/s.I, range(-2, 3), t)
    arrow = cocharacter(rotation/s.I, range(-1, 2), t)
    right = cocharacter(yr/s.I, range(-2, 3), t)
    for j in range(3):
        transformed = sum((arrow[j, k]*matrices[k] for k in range(3)), s.zeros(5))
        assert (left*transformed-matrices[j]*right).applyfunc(s.expand) == s.zeros(5)
    z0, z1, z2 = Z
    for a in range(6):
        f = s.expand((z0+s.I*z1)**a*(z0-s.I*z1)**(5-a))
        derivative = z1*s.diff(f, z0)-z0*s.diff(f, z1)
        assert s.expand(derivative-s.I*(5-2*a)*f) == 0
    endpoint = s.eye(3)+diagonal/2+s.I*rotation/2
    change = s.Matrix([[1, s.I, 0], [1, -s.I, 0], [0, 0, 1]])
    assert change*endpoint*change.inv() == s.diag(0, 1, 1)
    return {"field": "QQ(i)", "stabilizer_identities": 5,
            "Ga2_and_rotation_group_identities": True,
            "nonzero_rigid_determinants": "c*(z0+i*z1)^a*(z0-i*z1)^(5-a), a=1,2,3,4",
            "nilpotent_N2_Jordan_types": [[3, 1, 1], [2, 2, 1], [4, 1], [3, 2]],
            "AS_completion": "excluded_by_thm_mdrop_no_rigid_completion"}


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
        "field": "QQ; QQ(i) for rotation identities",
        "euler_nonnegative_table": check_euler_form(),
        "linear_kernel_boundary": check_rank_drop_block(),
        "scalar_quotient_two_orbits": check_scalar_quotient_orbits(),
        "quadratic_kernel_basepoint": check_basepoint_cycle(),
        "cycle_rigid_completion": check_cycle_rigid_determinant(),
        "rank_drop_rigid_completion": check_rank_drop_rigid_stabilizer(),
        "linear_kernel_completion_blocks": check_linear_kernel_completion_blocks(),
        "excluded_examples": check_excluded_examples(),
        "arrow_SL3_semistability_obstruction": check_arrow_group_obstruction(),
        "scope": "Universal exclusions use manuscript proofs; the cycle net and both scalar-quotient orbits have no rigid Schur or AS completion; separate completion entries certify the exhaustive calculations",
    }
    print(json.dumps(results, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
