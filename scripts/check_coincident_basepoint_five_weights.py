"""Five-weight interval slices for a generic additive lift at coincident basepoints."""

from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_coincident_basepoint_edge_ranks import edge_profiles
from check_coincident_basepoint_singular_profiles import FIRST_SOURCE, FIRST_TARGET, first_nets
from check_e21_rank_chart_codimension import leading_support
from check_e22_singular_last_slices import minors, rank_impossible
from check_e22_singular_lift_chains import chain_hom, chain_matrix, interval_types, lift_space, space_dimension
from check_e22_singular_lift_codimension import has_hitting_set
from check_jordanian_completion import net_schur_rank


@lru_cache(maxsize=None)
def commuting_lift(intervals, label):
    weights, operator = chain_matrix(intervals)
    entries = [(i, j) for i, j in product(range(5), repeat=2) if weights[i]-weights[j] == 1]
    unit = [s.zeros(5) for _ in entries]
    for matrix, (i, j) in zip(unit, entries):
        matrix[i, j] = 1
    images = [operator*m-m*operator for m in unit]
    kernel = s.Matrix(25, len(entries), lambda i, j: images[j][i]).nullspace()
    variables = s.symbols(f"{label}:{len(kernel)}")
    solution = sum((z*sum((c*m for c, m in zip(vector, unit)), s.zeros(5))
                    for z, vector in zip(variables, kernel)), s.zeros(5))
    return solution, variables


def edge_blocks(matrix, a, b, degree):
    for i in range(len(a)):
        cols = list(range(sum(a[:i]), sum(a[:i+1])))
        k = i+degree
        rows = list(range(sum(b[:k]), sum(b[:k+1])))
        yield matrix.extract(rows, cols)


def candidate_chains(a, b, assignments):
    for y, x in product(interval_types(a), interval_types(b)):
        if any(not any(s0 <= i < t0 for s0,t0 in (*y,*x)) for i in range(len(a)-1)):
            continue
        dimension = space_dimension(y, x, 2)+sum(
            chain_hom(p, q, 1, 1) for side in (x, y) for p, q in product(side, repeat=2)
        )
        orbit = space_dimension(y, y, 1)+space_dimension(x, x, 1)-1
        if dimension < orbit:
            continue
        _, _, (u, _, bridge), _ = lift_space(y, x)
        upper = [tuple(DomainMatrix.from_Matrix(m).rank() for m in pair)
                 for pair in zip(edge_blocks(u, a, b, 0), edge_blocks(bridge, a, b, 1))]
        ranks = tuple(row for row in assignments
                      if all(u <= r and max(p, q) <= s0 for (u,p,q),(r,s0) in zip(row,upper)))
        if ranks:
            yield y, x, dimension-orbit, ranks


def equations_for(profile, y, x, first, arrows, t, ranks):
    a, b, incidence = profile
    source, target, (u, _, bridge), u_vars = lift_space(y, x)
    u_vars = tuple(z for z in u_vars if z in u.free_symbols)
    # Each nonzero extreme bridge forces its single parameter to be nonzero.
    extreme = []
    for block in (tuple(edge_blocks(bridge, a, b, 1))[0], tuple(edge_blocks(bridge, a, b, 1))[3]):
        symbols = set(block.free_symbols)
        assert len(symbols) == 1, block
        extreme.append(next(iter(symbols)))
    assert len(set(extreme)) == 2
    # The two parameters lie on different source intervals; diagonal
    # interval scalings can set both to one simultaneously.
    source_chains = [chain for _, chain in sorted((weight, i) for i, (lo, hi) in enumerate(y)
                                                  for weight in range(lo, hi+1))]
    sources = [{source_chains[j] for j in range(5) if any(u[i, j].has(var) for i in range(5))}
               for var in extreme]
    assert all(len(side) == 1 for side in sources) and sources[0].isdisjoint(sources[1])
    normalization = {var: 1 for var in extreme}
    u, bridge = (matrix.xreplace(normalization) for matrix in (u, bridge))
    u_vars = tuple(var for var in u_vars if var not in normalization)
    xc, x_vars = commuting_lift(x, "x")
    yc, y_vars = commuting_lift(y, "y")
    _, x0 = chain_matrix(x)
    _, y0 = chain_matrix(y)
    c = xc*u-u*yc
    lam = s.Symbol("lambda")
    variables = (*u_vars, *x_vars, *y_vars, lam)
    if t in first.free_symbols:
        variables += (t,)
    equations = set()
    floors = []

    def add(entries):
        for f in entries:
            if isinstance(f, s.Poly):
                f = f.as_expr()
            if f:
                equations.add(s.Poly(f, *variables).monic().as_expr())

    add(x0*c-c*y0)
    add(xc*c-c*yc)
    mu, mv, mw = (first.diff(z) for z in arrows)
    phi = s.kronecker_product(mu, u)+s.kronecker_product(mv, bridge)+s.kronecker_product(mw-lam*mv, c)
    for grade, required in zip(range(-2, len(a)), incidence):
        cols = [5*j+i for j, i in product(range(5),repeat=2) if source[i]-FIRST_SOURCE[j] == grade]
        rows = [5*j+i for j, i in product(range(5),repeat=2) if target[i]-FIRST_TARGET[j] == grade]
        block = phi.extract(rows, cols)
        add(minors(block, required+1, variables))
        floors.append((block, required))
    for degree, coeff, bound in (
        (0, u, [max(row[i][0] for row in ranks) for i in range(len(a))]),
        (1, bridge-lam*c, [max(row[i][1] for row in ranks) for i in range(len(a))]),
        (1, c, [max(row[i][2] for row in ranks) for i in range(len(a))]),
    ):
        for block, required in zip(edge_blocks(coeff, a, b, degree),bound):
            add(minors(block, required+1, variables))
    floors.extend((block, 1) for block in tuple(edge_blocks(bridge,a,b,1))[:-1])
    floors.extend((block, min(row[i][0] for row in ranks))
                  for i, block in enumerate(edge_blocks(u,a,b,0)))
    return variables, equations, floors, (u, bridge-lam*c, c)


def chain_results():
    (u, v, w, t), (diagonal, jordan) = first_nets()
    counts, survivors = Counter(), []
    for i, (table, first) in enumerate(zip(edge_profiles(), (diagonal, jordan, diagonal.subs(t, -1)))):
        for profile, assignments in table.items():
            if len(profile[0]) != 5:
                continue
            chains = tuple(candidate_chains(*profile[:2], assignments))
            assert len(chains) == 1, (profile, chains)
            for y, x, spare, ranks in chains:
                variables, equations, floors, coefficients = equations_for(profile, y, x, first, (u, v, w), t, ranks)
                budget = spare+int(t in first.free_symbols)
                support = frozenset(leading_support(s.Poly(f, *variables)) for f in equations)
                result = "minors"
                if has_hitting_set(support, budget):
                    basis = s.groebner(sorted(equations, key=str), *variables,order="grevlex",method="f5b")
                    support = frozenset(leading_support(poly) for poly in basis.polys)
                    result = "basis" if not has_hitting_set(support, budget) else "remaining"
                    if result == "remaining":
                        if rank_impossible(floors, variables, basis):
                            result = "rank"
                        else:
                            reduced = [m.applyfunc(lambda f: basis.reduce(s.expand(f))[1]) for m in coefficients]
                            if net_schur_rank(reduced) < 49:
                                result = "Schur"

                counts[i, result] += 1
                if result == "remaining":
                    survivors.append((i, profile, y, x, spare))
    return counts,survivors


if __name__ == "__main__":
    counts, survivors = chain_results()
    assert counts == {(0, "Schur"): 3, (1, "Schur"): 3, (1, "basis"): 7,
                      (1, "minors"): 3, (2, "Schur"): 3}, counts
    assert not survivors, survivors
    print(dict(sorted(counts.items())))
