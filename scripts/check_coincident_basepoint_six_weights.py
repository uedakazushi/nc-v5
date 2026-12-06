"""Exclude the last six-weight coincident-basepoint profiles."""

from collections import Counter
from itertools import product

from sympy import Matrix, diag, kronecker_product, zeros
from sympy.polys.matrices import DomainMatrix

from check_coincident_basepoint_edge_ranks import edge_profiles
from check_coincident_basepoint_singular_profiles import first_nets


def connected_support(source, target, assignment):
    vertices = {(side, i) for side, dimensions in enumerate((source, target))
                for i, size in enumerate(dimensions) if size}
    edges = [((0, i), (1, i)) for i, (u, _, _) in enumerate(assignment) if u]
    edges += [((0, i), (1, i+1)) for i, (_, v, w) in enumerate(assignment) if v or w]
    reached = {min(vertices)}
    while True:
        expanded = reached | {q for edge in edges for p, q in (edge, edge[::-1]) if p in reached}
        if expanded == reached:
            return reached == vertices
        reached = expanded


def thin_lift_options(assignment):
    """Necessary support patterns for the lift on the two staggered thin chains."""
    u = [row[0] for row in assignment]
    for middle in product((0, 1), repeat=2):
        # y_0 must be nonzero because b_0 is nonzero; y_3 must be
        # nonzero because b_4 is nonzero and y_4 is zero.
        y = (1, *middle, 1, 0)
        x = (0, *y[:-1])
        if any(not (u[i]*x[i] or u[i+1]*y[i]) for i in range(5)):
            continue
        if any(y[i] and assignment[i][1:] != assignment[i+1][1:] for i in range(4)):
            continue
        yield y


def six_weight_check():
    profiles = tuple(edge_profiles())
    six = [{row: assignments for row, assignments in table.items() if len(row[0]) == 6}
           for table in profiles]
    assert [len(table) for table in six] == [0, 2, 0]
    residual = []
    for profile, assignments in six[1].items():
        a, b, _ = profile
        assert a == (1, 1, 1, 1, 1, 0) and b == (0, 1, 1, 1, 1, 1), profile
        for assignment in assignments:
            if connected_support(a, b, assignment) and tuple(thin_lift_options(assignment)):
                residual.append((profile, assignment))
    assert len(residual) == 1, residual
    profile, assignment = residual[0]
    assert assignment == ((0, 1, 0), (1, 1, 0), (1, 1, 0),
                          (1, 0, 1), (1, 0, 1), (0, 0, 0)), assignment
    # The nine nonzero coefficients lie on a tree, so can be set to one.
    u = Matrix(5, 5, lambda i, j: int(j == i+1))
    v = diag(1, 1, 1, 0, 0)
    w = diag(0, 0, 0, 1, 1)
    variables, (_, first) = first_nets()
    incidence = sum((kronecker_product(first.diff(z), coefficient)
                     for z, coefficient in zip(variables, (u, v, w))), zeros(25))
    rank = DomainMatrix.from_Matrix(incidence).rank()
    assert rank == 21 and sum(profile[2]) == 18
    counts = [Counter(len(a) for (a, b, r), assignments in table.items()
                      if len(a) < 6 and any(connected_support(a, b, rank) for rank in assignments))
              for table in profiles]
    return rank, counts


if __name__ == "__main__":
    rank, counts = six_weight_check()
    assert counts == [{3: 13, 4: 23, 5: 3}, {3: 15, 4: 34, 5: 13}, {3: 13, 4: 21, 5: 3}], counts
    print(rank)
    print([dict(sorted(table.items())) for table in counts])
