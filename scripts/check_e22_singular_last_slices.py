"""Full determinantal ideals on the last singular E22 lift slices."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

import sympy as s
from flint import fmpq, fmpq_mpoly_ctx

from check_e21_rank_chart_codimension import leading_support
from check_e22_singular_difference_ranks import remaining_profiles
from check_e22_singular_lift_chains import lift_space
from check_e22_singular_lift_codimension import blocks, has_hitting_set
from check_e22_singular_lift_endomorphisms import endomorphisms, schur_profiles
from check_e22_singular_lift_pencil_minors import pencil_blocks
from check_e22_singular_rank_charts import determinant_coefficients


LAST_SLICES = ((((1, 1, 1, 2), (1, 1, 1, 2), (1, 3, 4, 5, 4, 1)),
  (1, 1, 1),
  ((0, 2), (3, 3), (3, 3)),
  ((0, 3), (3, 3)),
  2),
 (((1, 1, 1, 2), (1, 1, 1, 2), (1, 3, 4, 6, 3, 1)),
  (1, 1, 1),
  ((0, 2), (3, 3), (3, 3)),
  ((0, 3), (3, 3)),
  2),
 (((1, 1, 2, 1), (1, 1, 2, 1), (1, 2, 5, 6, 3, 1)),
  (1, 1, 1),
  ((0, 1), (2, 2), (2, 3)),
  ((0, 2), (2, 3)),
  3),
 (((1, 1, 2, 1), (1, 1, 2, 1), (1, 2, 5, 6, 3, 1)),
  (1, 1, 1),
  ((0, 2), (2, 3)),
  ((0, 3), (2, 2)),
  2),
 (((1, 1, 2, 1), (1, 1, 2, 1), (1, 2, 5, 6, 3, 1)),
  (1, 1, 1),
  ((0, 3), (2, 2)),
  ((0, 0), (1, 3), (2, 2)),
  2),
 (((1, 1, 2, 1), (1, 1, 2, 1), (1, 2, 5, 6, 3, 1)),
  (1, 1, 1),
  ((0, 3), (2, 2)),
  ((0, 3), (2, 2)),
  3),
 (((1, 3, 1), (1, 2, 2), (1, 4, 7, 5, 1)),
  (1, 1),
  ((0, 1), (1, 1), (1, 2)),
  ((0, 1), (1, 2), (2, 2)),
  2),
 (((1, 3, 1), (1, 2, 2), (1, 4, 7, 5, 1)),
  (1, 1),
  ((0, 1), (1, 1), (1, 2)),
  ((0, 2), (1, 1), (2, 2)),
  2),
 (((1, 3, 1), (1, 2, 2), (1, 4, 7, 5, 1)),
  (1, 2),
  ((0, 1), (1, 1), (1, 2)),
  ((0, 1), (1, 2), (2, 2)),
  2),
 (((1, 3, 1), (1, 2, 2), (1, 4, 7, 5, 1)),
  (1, 2),
  ((0, 1), (1, 1), (1, 2)),
  ((0, 2), (1, 1), (2, 2)),
  2),
 (((1, 3, 1), (1, 2, 2), (1, 4, 8, 4, 1)),
  (1, 1),
  ((0, 1), (1, 1), (1, 2)),
  ((0, 1), (1, 2), (2, 2)),
  2),
 (((1, 3, 1), (1, 2, 2), (1, 4, 8, 4, 1)),
  (1, 1),
  ((0, 1), (1, 1), (1, 2)),
  ((0, 2), (1, 1), (2, 2)),
  2))

def minors(matrix, size, variables):
    """Exact minors via sparse expansion with cached subdeterminants."""
    context = fmpq_mpoly_ctx.get(tuple(map(str, variables)), ordering="degrevlex")
    zero = context.constant(0)
    entries = {}
    for i, j in product(range(matrix.rows), range(matrix.cols)):
        value = matrix[i, j]
        if value:
            polynomial = s.Poly(value, *variables, domain=s.QQ)
            entries[i, j] = context.from_dict(
                {monomial: fmpq(int(coefficient.p), int(coefficient.q)) for monomial, coefficient in polynomial.terms()},
            )

    @lru_cache(maxsize=None)
    def determinant(rows, cols):
        if not rows:
            return context.constant(1)
        # Expand in the sparsest row, retaining the sign of its position.
        row_position, row = min(enumerate(rows), key=lambda item: sum((item[1], c) in entries for c in cols))
        rest = rows[:row_position]+rows[row_position+1:]
        result = zero
        for j, col in enumerate(cols):
            if (row, col) in entries:
                term = entries[row, col]*determinant(rest, cols[:j]+cols[j+1:])
                result = result-term if (row_position+j) % 2 else result+term
        return result

    for rows, cols in product(combinations(range(matrix.rows), size),
                              combinations(range(matrix.cols), size)):
        result = determinant(rows, cols)
        if result:
            yield s.Poly.from_dict(
                {monomial: s.Rational(str(coefficient)) for monomial, coefficient in result.to_dict().items()},
                *variables, domain=s.QQ,
            )


def slice_constraints(profile, w, y, x):
    source, target, incidence = profile
    a, b, coefficients, variables = lift_space(y, x)
    constraints = list(zip(blocks((a, b), coefficients), incidence))
    for i, rank in enumerate(w):
        rows = [j for j, k in enumerate(b) if k == i+1]
        cols = [j for j, k in enumerate(a) if k == i]
        constraints.append((coefficients[2].extract(rows, cols), rank))
    equations = {f.monic().as_expr() for matrix, rank in constraints
                 for f in minors(matrix, rank+1, variables)}
    equations.update(s.Poly(f, *variables).monic().as_expr()
                     for f in determinant_coefficients(coefficients, source, target) if f)
    return variables, constraints, equations


def schur_obstruction(y, x, basis):
    a, b, coefficients, variables = lift_space(y, x)
    width = max(a+b)-min(a+b)+1
    for shift in range(1-width, width):
        source, target = endomorphisms(y, shift), endomorphisms(x, shift)
        columns = [tuple(-n*f for n in coefficients) for f in source]
        columns += [tuple(g*n for n in coefficients) for g in target]
        required = len(columns)-int(shift == 0)
        if required <= 0:
            continue
        matrix = s.Matrix(75, len(columns), lambda i, j: columns[j][i//25][i % 25])
        if shift == 0:
            identity = s.eye(5)
            system = s.Matrix(25, len(source), lambda i, j: source[j][i])
            coordinates = system.gauss_jordan_solve(s.Matrix(25, 1, list(identity)))[0]
            matrix.col_del(next(i for i, c in enumerate(coordinates) if c))
        # Constant linear row relations are preserved by specialization.
        rows = s.Matrix.hstack(*(matrix.diff(v) for v in variables)).T.rref()[1]
        matrix = matrix.extract(rows, range(matrix.cols))
        if not any(basis.reduce(f.as_expr())[1] for f in minors(matrix, required, variables)):
            return shift
    return None


def rank_impossible(constraints, variables, basis):
    return any(not any(basis.reduce(f.as_expr())[1] for f in minors(matrix, rank, variables))
               for matrix, rank in constraints)


def basis_for(equations, variables):
    return s.groebner(sorted(equations, key=str), *variables, order="grevlex", method="f5b")


def localized_basis(equations, constraints, variables):
    factors = set()
    for matrix, rank in constraints:
        if rank:
            common = s.gcd_list([f.as_expr() for f in minors(matrix, rank, variables)])
            if common not in (0, 1, -1):
                factors.update(factor for factor, _ in s.factor_list(common)[1])
    if not factors:
        return basis_for(equations, variables)
    inverse = s.Symbol("inverse")
    nonzero = s.prod(sorted(factors, key=str))
    extended = s.groebner(sorted(equations, key=str)+[inverse*nonzero-1],
                          inverse, *variables, order="lex")
    return basis_for({polynomial for polynomial in extended if not polynomial.has(inverse)}, variables)


def obstruction(profile, w, y, x, spare, assignments):
    variables, constraints, equations = slice_constraints(profile, w, y, x)
    basis = basis_for(equations, variables)
    supports = frozenset(leading_support(poly) for poly in basis.polys)
    if frozenset() in supports or not has_hitting_set(supports, spare):
        return "codimension"
    if rank_impossible(constraints, variables, basis):
        return "rank"
    shift = schur_obstruction(y, x, basis)
    if shift is not None:
        return f"Schur {shift}"

    a, b, coefficients, _ = lift_space(y, x)
    levels = tuple(pencil_blocks(a, b, coefficients, len(profile[0])))
    localized = False
    for pencils, edge_ranks in sorted(assignments):
        if edge_ranks != w:
            continue
        tests = [(m, r) for matrices, ranks in zip(levels, pencils) for m, r in zip(matrices, ranks)]
        pencil_equations = {f.monic().as_expr() for matrix, rank in tests
                            for f in minors(matrix, rank+1, variables)}
        joint = constraints+tests
        joint_equations = equations | pencil_equations
        if rank_impossible(joint, variables, basis_for(joint_equations, variables)):
            continue
        basis = localized_basis(joint_equations, joint, variables)
        if not rank_impossible(joint, variables, basis) and schur_obstruction(y, x, basis) is None:
            return "remaining"
        localized = True
    return "pencil localization" if localized else "pencil ranks"


def last_slices(verify_cover=True):
    if verify_cover:
        actual = {(profile, w, y, x, spare) for profile, slices in schur_profiles()[1].items()
                  for w, y, x, spare in slices}
        assert actual == set(LAST_SLICES), actual
    assignments = remaining_profiles()[1]
    counts = Counter()
    for profile, w, y, x, spare in LAST_SLICES:
        result = obstruction(profile, w, y, x, spare, assignments[profile])
        counts[len(profile[0]), result] += 1
    return counts


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--last-only", action="store_true", help="use the recorded list of twelve slices")
    counts = last_slices(verify_cover=not parser.parse_args().last_only)
    assert counts == {(3, "codimension"): 2, (3, "rank"): 1,
                      (3, "Schur -1"): 1, (3, "Schur 0"): 1, (3, "pencil localization"): 1,
                      (4, "codimension"): 2, (4, "rank"): 4}, counts
    print(dict(sorted(counts.items())))
