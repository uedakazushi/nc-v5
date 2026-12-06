"""Weighted incidence profiles for singular completions at a coincident basepoint."""

from collections import Counter
from itertools import product

from sympy import Matrix, symbols

from check_e22_singular_profiles import surviving_profiles


FIRST_SOURCE = (0, 1, 0, 1, 1)
FIRST_TARGET = (1, 1, 1, 2, 2)
ARROW_DEGREES = (0, 1, 1)


def first_nets():
    u, v, w, t = symbols("u v w t")
    rows = Matrix([[-v, u, 0, 0, 0], [-w, 0, v, 0, 0], [-w, 0, 0, u, 0],
                   [0, -w, 0, v, 0], [0, 0, -w, 0, u], [0, 0, 0, -w, v]])
    r0, r1, r2, r3, r4, r5 = (rows.row(i) for i in range(6))
    return (u, v, w, t), (
        Matrix.vstack(r0, r1-(1+t)*r2, r4, r3, r5),
        Matrix.vstack(r0+r2, r1-2*r2, r4, r3, r5),
    )


def profiles_by_type():
    variables, nets = first_nets()
    u, v, w, t = variables
    supports = []
    for first_rank, net in zip((3, 3, 2), (*nets, nets[0].subs(t, -1))):
        assert net.diff(u).rank() == first_rank
        arrows = {(r, c) for r, c in product(range(5), repeat=2) if net[r, c]}
        assert all(FIRST_TARGET[r]-FIRST_SOURCE[c] == d
                   for r, c in arrows for z, d in zip((u, v, w), ARROW_DEGREES)
                   if net[r, c].diff(z))
        supports.append(arrows)
    for arrows in supports:
        yield surviving_profiles(FIRST_SOURCE, FIRST_TARGET, arrows, ARROW_DEGREES)


def degree_zero_ranks(source, target, incidence, first_rank):
    for ranks in product(*(range(min(a, b)+1) for a, b in zip(source, target))):
        if not 0 < sum(ranks) <= 4 or ranks[0] != target[0] or ranks[-1] != source[-1]:
            continue
        if any(first_rank*rank > incidence[i+1] for i, rank in enumerate(ranks)):
            continue
        if any(source[i]-rank > 2*next_rank or target[i+1]-next_rank > 2*rank
               for i, (rank, next_rank) in enumerate(zip(ranks, ranks[1:]))):
            continue
        yield ranks


if __name__ == "__main__":
    expected = ({3: 21, 4: 49, 5: 19, 6: 3}, {3: 21, 4: 49, 5: 19, 6: 3},
                {3: 17, 4: 41, 5: 21, 6: 3})
    for i, (first_rank, profiles) in enumerate(zip((3, 3, 2), profiles_by_type())):
        assert len(profiles) == (161, 161, 143)[i]
        residual = {row for row in profiles if next(degree_zero_ranks(*row, first_rank), None) is not None}
        counts = Counter(len(a) for a, _, _ in residual)
        assert counts == expected[i], counts
        print(dict(sorted(counts.items())))
