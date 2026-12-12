#!/usr/bin/env python3
"""Exact finite screening of rational V5 relation pairs (2026-12-05 / v0.9).

Input JSON has keys R (15 by 5) and S (15 by 10), both in path order.
Entries are integers or rational strings, never floating point numbers.
The finite tests reject candidates; passing them is not a general AS proof.
The classical-first-net theorem is the only automatic positive recognition.
Use --first-serre for the larger necessary test; it is still only one step.
"""
import argparse
import json
from pathlib import Path

import sympy as s

from check_classical_tensor import DIMS, flattening
from check_global_recognition import basis, incidence, relation_pair
from check_jordanian_completion import net_schur_rank
from check_net_geometry import rank_drop_net, recognize_classical_net
from check_quadratic_boundary import quadratic_boundary_pair
from check_relation_net import Z, polynomial_net
from check_serre_corners import bilateral_gate_ranks
from check_serre_obstruction import boundary_point
from check_serre_recognition import first_serre_test
from check_tensor_obstruction import matrix_rank


def rational_matrix(data, shape):
    if not isinstance(data, list) or len(data) != shape[0]:
        raise ValueError(f"Expected {shape[0]} rows")
    rows = []
    for row in data:
        if not isinstance(row, list) or len(row) != shape[1]:
            raise ValueError(f"Expected {shape[1]} columns")
        if any(type(x) not in (int, str) for x in row):
            raise ValueError("Use integer entries or rational strings, not floats")
        rows.append([s.Rational(x) for x in row])
    return s.Matrix(rows)


def quadratic_dimensions(relations):
    """Dual quadratic-quotient dimensions via exact cyclic intersections.

The manuscript's finite test is equality in degrees 3, 4 and vanishing in 5.
Stop at the first failing degree; no uncomputed degree is reported as passed.
"""
    previous = relations
    checked = {}
    for degree in (3, 4, 5):
        current = []
        for i in range(4):
            left = s.kronecker_product(previous[i],
                                       s.eye(DIMS[(i + degree - 1) % 4]))
            right = s.kronecker_product(s.eye(DIMS[i]), previous[(i + 1) % 4])
            kernel = left.row_join(-right).nullspace()
            intersection = (left * s.Matrix.hstack(*kernel)[:left.cols, :]
                            if kernel else s.zeros(left.rows, 0))
            current.append(intersection)
        dims = [x.cols for x in current]
        checked[str(degree)] = dims
        expected = ([DIMS[(i + 3) % 4] for i in range(4)] if degree == 3
                    else [1] * 4 if degree == 4 else [0] * 4)
        if dims != expected:
            return False, checked
        previous = current
    return True, checked


def analyze_first_net(matrix):
    """Exact determinantal stratum and, in generic rank four, kernel degrees."""
    result = recognize_classical_net(matrix)
    result = {k: bool(v) if isinstance(v, bool) else int(v)
              for k, v in result.items()}
    matrices = [matrix.diff(z) for z in Z]
    result["schur_rank"] = net_schur_rank(matrices)
    result["endomorphism_dimension"] = 50 - result["schur_rank"]
    result["kronecker_semistable_by_brick_theorem"] = result["schur_rank"] == 49
    # A false value means this theorem gives no answer about semistability.
    result["AS_necessary_exclusions"] = []
    if result["schur_rank"] != 49:
        result["AS_necessary_exclusions"].append("The first net is not a Kronecker brick")
    if not result["determinant_zero"]:
        result["stratum"] = "nonzero_determinant_acyclic_pure_sheaf"
        return result
    if result["four_minor_coefficient_rank"] == 0:
        result["stratum"] = "generic_rank_at_most_three"
        result["AS_necessary_exclusions"].append("Generic rank at most three is excluded by the primitive-core theorem")
        return result
    adj = matrix.adjugate().applyfunc(s.expand)
    col = next(j for j in range(5) if any(adj[:, j]))
    u = adj[:, col]
    divisor = s.polys.polytools.terms_gcd(s.gcd_list(list(u)))
    u = u.applyfunc(lambda x: s.cancel(x / divisor))
    row = next(i for i in range(5) if u[i])
    w = s.Matrix([s.cancel(adj[row, j] / u[row]) for j in range(5)])
    h = s.gcd_list(list(w))
    v = w.applyfunc(lambda x: s.cancel(x / h))
    assert (adj - h * u * v.T).applyfunc(s.expand) == s.zeros(5)
    assert (matrix * u).applyfunc(s.expand) == s.zeros(5, 1)
    assert (v.T * matrix).applyfunc(s.expand) == s.zeros(1, 5)
    degrees = [max(s.Poly(x, *Z).total_degree() for x in vector if x)
               for vector in (u, v)]
    c = s.Poly(h, *Z).total_degree()
    assert sum(degrees) + c == 4
    result.update(stratum="generic_rank_four", primitive_kernel_degrees=degrees,
                  rank_drop_divisor_degree=c, rank_drop_divisor=str(h),
                  right_kernel=[str(x) for x in u], left_kernel=[str(x) for x in v])
    if tuple(degrees) not in ((1, 2), (2, 1), (1, 3), (3, 1), (2, 2)):
        result["AS_necessary_exclusions"].append("The primitive kernel degrees are excluded by the Schur-net theorem")
    elif 1 in degrees:
        result["AS_necessary_exclusions"].append(
            "A linear primitive kernel excludes a rigid Schur completion (thm:linear-kernel-complete-exclusion)")
    return result


def analyze(first, second, with_first_serre=False):
    if first.shape != (15, 5) or second.shape != (15, 10):
        raise ValueError("R and S must have shapes 15x5 and 15x10")
    result = {"field": "QQ", "status": "excluded", "reasons": []}
    ranks = [matrix_rank(first), matrix_rank(second)]
    result["relation_ranks"] = ranks
    if ranks != [5, 10]:
        result["reasons"].append("Wrong relation-space dimensions")
        return result
    quotient = s.Matrix.hstack(*second.T.nullspace()).T
    m = [first[list(range(j, 15, 3)), :] for j in range(3)]
    n = [quotient[:, 5*j:5*j+5] for j in range(3)]
    phi = incidence(m, n)
    result["incidence_rank"] = matrix_rank(phi)
    if result["incidence_rank"] != 18:
        result["reasons"].append("The required overlap dimension is not seven")
        return result
    kernel = s.Matrix.hstack(*phi.nullspace())
    overlap = s.kronecker_product(first, s.eye(5)) * kernel
    entries = {(i, j, k, l): overlap[(i*3+j)*5+k, l]
               for i in range(5) for j in range(3)
               for k in range(5) for l in range(7)
               if overlap[(i*3+j)*5+k, l]}
    result["one_factor_ranks"] = [matrix_rank(flattening(entries, (i,)))
                                  for i in range(4)]
    relations = [basis(flattening(entries, (i, (i+1) % 4))) for i in range(4)]
    result["adjacent_ranks"] = [x.cols for x in relations]
    if (result["one_factor_ranks"] != list(DIMS)
            or result["adjacent_ranks"] != [5, 10, 5, 10]):
        result["reasons"].append("The incidence support conditions fail")
        return result
    # Equal dimensions and the defining containment identify both input spaces.
    assert matrix_rank(relations[0].row_join(first)) == 5
    assert matrix_rank(relations[1].row_join(second)) == 10
    gates = {key: list(value) for key, value in bilateral_gate_ranks(first, second).items()}
    result["bilateral_schur_rigidity_ranks"] = gates
    result["schur_rigidity_ranks"] = gates["second"]
    for side, gate in gates.items():
        if gate != [49, 26]:
            result["reasons"].append(f"The {side}-net Schur or relative-rigidity condition fails")
    quadratic, dims = quadratic_dimensions(relations)
    result["dual_quadratic_dimensions"] = dims
    result["dual_is_quadratic"] = quadratic
    if not quadratic:
        result["reasons"].append("The finite Frobenius algebra is not quadratic")
    first_type = analyze_first_net(polynomial_net(m))
    result["first_net"] = first_type
    result["reasons"].extend(first_type["AS_necessary_exclusions"])
    if with_first_serre:
        dimensions, serre_ranks, cohomology = first_serre_test(first, second)
        result["first_serre"] = {
            "term_dimensions": dimensions, "ranks": serre_ranks,
            "cohomology_dimensions": [int(sum(x)) for x in cohomology]}
        if serre_ranks != [179, 1429, 1801]:
            result["reasons"].append("The first inverse-Serre test fails")
    if not result["reasons"]:
        if first_type["classical"]:
            result["status"] = "classical_AS_noetherian_by_theorem"
            result["theorem"] = "cor:classical-net-finite-recognition; prop:classical-rigid-schur-completion"
        else:
            result["status"] = "finite_conditions_passed_AS_and_noetherianity_unresolved"
    result["scope"] = "No assertion about higher inverse-Serre iterates for a general first net"
    return result


def demo_pair(name):
    if name in ("classical", "jordanian"):
        return relation_pair(0 if name == "classical" else 1)[:2]
    if name == "quadratic-boundary":
        return quadratic_boundary_pair()
    if name == "boundary":
        return boundary_point()[2][:2]
    raise ValueError(f"Unknown demo: {name}")


def self_check():
    reports = {name: analyze(*demo_pair(name))
               for name in ("classical", "jordanian", "boundary", "quadratic-boundary")}
    assert reports["classical"]["status"] == "classical_AS_noetherian_by_theorem"
    assert reports["jordanian"]["status"].startswith("finite_conditions_passed")
    assert reports["boundary"]["status"] == "excluded"
    assert reports["boundary"]["dual_quadratic_dimensions"]["3"] == [7, 6, 3, 5]
    quadratic = reports["quadratic-boundary"]
    assert quadratic["status"] == "excluded" and quadratic["dual_is_quadratic"]
    assert quadratic["dual_quadratic_dimensions"] == {
        "3": [7, 5, 3, 5], "4": [1, 1, 1, 1], "5": [0, 0, 0, 0]}
    assert quadratic["bilateral_schur_rigidity_ranks"] == {
        "first": [49, 15], "second": [49, 20]}
    # Independently change all three arrow bases, including nonintegral entries.
    first, second = demo_pair("classical")
    g0, g1, g2 = s.eye(5), s.eye(3), s.eye(5)
    g0[0, 4] = s.Rational(2, 3)
    g1[0, 2] = -2
    g2[4, 1] = s.Rational(5, 7)
    changed = analyze(s.kronecker_product(g0, g1) * first,
                      s.kronecker_product(g1, g2) * second)
    # Kernel coordinates vary with the chosen bases; all classification gates do not.
    for key in ("status", "schur_rigidity_ranks", "bilateral_schur_rigidity_ranks", "dual_quadratic_dimensions",
                "one_factor_ranks", "adjacent_ranks"):
        assert changed[key] == reports["classical"][key]
    assert changed["first_net"]["primitive_kernel_degrees"] == [2, 2]
    malformed = s.Matrix(first)
    malformed[:, 0] = s.zeros(15, 1)
    assert analyze(malformed, second)["status"] == "excluded"
    z0, z1, z2 = Z
    report_drop = analyze_first_net(rank_drop_net())
    assert report_drop["primitive_kernel_degrees"] == [1, 2]
    assert report_drop["rank_drop_divisor_degree"] == 1
    assert report_drop["schur_rank"] == 49
    assert "linear primitive kernel" in report_drop["AS_necessary_exclusions"][0]
    repeated = s.diag(z0, z0, z1, z2, z0+z1+z2)
    assert analyze_first_net(repeated)["stratum"] == "nonzero_determinant_acyclic_pure_sheaf"
    reports["rank_drop_net"] = report_drop
    reports["verification"] = "Known positive and negative examples, independent rational basis changes, and invalid ranks checked exactly"
    return reports


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--input", type=Path)
    group.add_argument("--demo", choices=("classical", "jordanian", "boundary", "quadratic-boundary"))
    group.add_argument("--self-check", action="store_true")
    parser.add_argument("--first-serre", action="store_true")
    args = parser.parse_args()
    if args.self_check:
        if args.first_serre:
            parser.error("Use --first-serre with --demo or --input")
        result = self_check()
    else:
        if args.input:
            data = json.loads(args.input.read_text(encoding="utf-8"))
            pair = (rational_matrix(data["R"], (15, 5)),
                    rational_matrix(data["S"], (15, 10)))
        else:
            pair = demo_pair(args.demo)
        result = analyze(*pair, with_first_serre=args.first_serre)
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
