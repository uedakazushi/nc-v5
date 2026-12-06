"""Use the chain types of the additive lift to bound singular E22 completions."""

from collections import Counter
from functools import lru_cache
from itertools import product

import sympy as s

from sympy.polys.matrices import DomainMatrix
from check_e22_singular_difference_ranks import remaining_profiles
from check_e22_singular_profiles import FIRST_SOURCE, FIRST_TARGET


@lru_cache(maxsize=None)
def interval_types(dimensions):
    if not any(dimensions):
        return ((),)
    start = next(i for i, n in enumerate(dimensions) if n)
    types = set()
    for end in range(start, len(dimensions)):
        if not dimensions[end]:
            break
        residual = tuple(n-int(start <= i <= end) for i, n in enumerate(dimensions))
        types.update(tuple(sorted(((start, end), *tail))) for tail in interval_types(residual))
    return tuple(sorted(types))


@lru_cache(maxsize=None)
def chain_hom(source, target, shift, order):
    """Dimension of degree-shift maps killed by the order-th iterated commutator."""
    # The source and target are single intervals.
    a, b = source
    c, d = target
    variables = [i for i in range(a, b+1) if c <= i+shift <= d]
    if not variables:
        return 0
    rows = []
    for i in range(a, b+1):
        if not c <= i+shift+order <= d:
            continue
        rows.append([
            ((1 if j == i else 0)-(1 if j == i+1 else 0)) if order == 1
            else ((1 if j == i else 0)-(2 if j == i+1 else 0)+(1 if j == i+2 else 0))
            for j in variables
        ])
    return len(variables)-s.Matrix(len(rows), len(variables), lambda i, j: rows[i][j]).rank()


def space_dimension(source, target, order):
    return sum(chain_hom(a, b, 0, order) for a, b in product(source, target))


def lift_types(source, target, w_ranks):
    for y, x in product(interval_types(source), interval_types(target)):
        # B_i factors as the sum X_i U_i-U_{i+1}Y_i.
        if any(r > sum(a <= i < b for a, b in (*x, *y)) for i, r in enumerate(w_ranks)):
            continue
        orbit = space_dimension(y, y, 1)+space_dimension(x, x, 1)-1
        hom = space_dimension(y, x, 1)
        second = space_dimension(y, x, 2)
        yield y, x, hom+second-orbit


def chain_matrix(intervals):
    vectors = sorted((weight, i) for i, (a, b) in enumerate(intervals) for weight in range(a, b+1))
    index = {vector: i for i, vector in enumerate(vectors)}
    operator = s.zeros(len(vectors))
    for i, (weight, chain) in enumerate(vectors):
        if (weight+1, chain) in index:
            operator[index[weight+1, chain], i] = 1
    return tuple(w for w, _ in vectors), operator


@lru_cache(maxsize=512)
def lift_space(y_type, x_type):
    source, y = chain_matrix(y_type)
    target, x = chain_matrix(x_type)
    entries = [(i, j) for i, j in product(range(5), repeat=2) if target[i] == source[j]]
    unit_matrices = [s.zeros(5) for _ in entries]
    for unit, (i, j) in zip(unit_matrices, entries):
        unit[i, j] = 1

    def solutions(order, prefix):
        commutators = [x*u-u*y for u in unit_matrices]
        if order == 2:
            commutators = [x*u-u*y for u in commutators]
        matrix = s.Matrix(25, len(entries), lambda i, j: commutators[j][i])
        basis = matrix.nullspace()
        parameters = s.symbols(f"{prefix}:{len(basis)}")
        solution = s.zeros(5)
        for p, vector in zip(parameters, basis):
            for (i, j), coefficient in zip(entries, vector):
                solution[i, j] += p*coefficient
        return solution, parameters

    u, u_vars = solutions(2, "u")
    d, d_vars = solutions(1, "d")
    return source, target, (u, u-d, x*u-u*y), (*u_vars, *d_vars)


def chain_obstruction(profile, w, y, x, spare):
    source, target, incidence = profile
    a, b, coefficients, variables = lift_space(y, x)
    assert len(variables) == spare+space_dimension(y, y, 1)+space_dimension(x, x, 1)-1
    bridge = coefficients[2]
    if spare != 0:
        return "remaining"
    witness = {symbol: (13*i+5)**3 % 97 + 1 for i, symbol in enumerate(variables)}
    u, v, bridge = (matrix.xreplace(witness) for matrix in coefficients)
    for i, required in enumerate(w):
        rows = [j for j, k in enumerate(b) if k == i+1]
        cols = [j for j, k in enumerate(a) if k == i]
        if DomainMatrix.from_Matrix(bridge.extract(rows, cols)).rank() > required:
            return "bridge"
    if DomainMatrix.from_Matrix(u+v).rank() == 5:
        return "determinant"
    phi = s.BlockMatrix([
        [-v, u, s.zeros(5), s.zeros(5), s.zeros(5)],
        [-bridge, s.zeros(5), s.zeros(5), u, s.zeros(5)],
        [s.zeros(5), s.zeros(5), -bridge, s.zeros(5), u],
        [s.zeros(5), s.zeros(5), s.zeros(5), -bridge, v],
        [-bridge, -bridge, v, v, s.zeros(5)],
    ]).as_explicit()
    for grade, required in zip(range(-2, len(source)), incidence):
        cols = [5*c+i for c, i in product(range(5), repeat=2) if a[i]-FIRST_SOURCE[c] == grade]
        rows = [5*r+k for r, k in product(range(5), repeat=2) if b[k]-FIRST_TARGET[r] == grade]
        if DomainMatrix.from_Matrix(phi.extract(rows, cols)).rank() > required:
            return "incidence"
    return "remaining"


def projected_profiles():
    counts, remaining = Counter(), {}
    for profile, assignments in remaining_profiles()[1].items():
        source, target, _ = profile
        width = len(source)
        for w in sorted({w for _, w in assignments}):
            survivors = set()
            for y, x, spare in lift_types(source, target, w):
                if spare < 0:
                    continue
                outcome = chain_obstruction(profile, w, y, x, spare)
                counts[width, outcome] += 1
                if outcome == "remaining":
                    survivors.add((y, x, spare))
            if survivors:
                remaining.setdefault(profile, {})[w] = survivors
    return counts, remaining


if __name__ == "__main__":
    counts, remaining = projected_profiles()
    assert counts == {
        (3, "bridge"): 218, (3, "incidence"): 280, (3, "remaining"): 285,
        (4, "bridge"): 10, (4, "incidence"): 177, (4, "remaining"): 246,
    }, counts
    representatives = Counter(len(a) for a, _, _ in remaining)
    assert representatives == {3: 47, 4: 29}, representatives
    print(dict(sorted(counts.items())))
    print(dict(sorted(representatives.items())))
