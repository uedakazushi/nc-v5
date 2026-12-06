"""Bound the two degree-one coefficients at coincident basepoints."""

from collections import Counter
from functools import lru_cache
from itertools import product

from check_coincident_basepoint_singular_profiles import (
    FIRST_SOURCE, FIRST_TARGET, degree_zero_ranks, first_nets, profiles_by_type,
)
from check_e21_coefficient_ranks import flow_bound, triangular_matchings
from check_e22_singular_joint_dimensions import restricted_rank_dimension
from check_e22_singular_pencil_ranks import graded_schur_capacity, pencil_ranks


@lru_cache(maxsize=None)
def edge_options(a, b, rank, next_rank):
    options = {}
    for p, q, h, j in pencil_ranks(a, b):
        if max(p, q) > rank+next_rank or not max(p, q):
            continue
        if j < a-rank or h < b-next_rank:
            continue
        # Restricting both maps to ker U_i lands in im U_{i+1}.
        if j > rank+2*next_rank or h > 2*rank+next_rank:
            continue
        dim_p = restricted_rank_dimension(a, b, p, a-rank, next_rank)
        dim_q = restricted_rank_dimension(a, b, q, a-rank, next_rank)
        if min(dim_p, dim_q) < 0:
            continue
        joint = h*(b-h)+j*(a-j)+p*(h+j-p)+q*(h+j-q)
        options[p, q] = max(options.get((p, q), -1), min(joint, dim_p+dim_q))
    return tuple((p, q, dimension) for (p, q), dimension in sorted(options.items()))


def incidence_patterns(source, target, incidence, net, variables):
    labels = {(r, c): tuple(d for d, z in enumerate(variables) if net[r, c].diff(z))
              for r, c in product(range(5), repeat=2) if net[r, c]}
    for grade, required in zip(range(-2, len(source)), incidence):
        a = tuple(source[i+grade] if 0 <= i+grade < len(source) else 0 for i in FIRST_SOURCE)
        b = tuple(target[k+grade] if 0 <= k+grade < len(target) else 0 for k in FIRST_TARGET)
        edges = {(c, r): (FIRST_SOURCE[c]+grade, arrows)
                 for (r, c), arrows in labels.items() if a[c] and b[r]}
        diagonals = [diagonal for diagonal in triangular_matchings(edges)
                     if all(len(arrows) == 1 for _, arrows in diagonal)]
        yield a, b, edges, diagonals, required


@lru_cache(maxsize=8192)
def schur_capacity(source, target, ranks):
    coefficients = {(i, int(d != 0), d): rank
                    for i, row in enumerate(ranks) for d, rank in enumerate(row)}
    return graded_schur_capacity(source, target, coefficients)


def admissible_edge_ranks(profile, first_rank, net, variables):
    source, target, incidence = profile
    patterns = tuple(incidence_patterns(*profile, net, variables))
    orbit = sum(n*n for n in (*source, *target))-1
    for middle in degree_zero_ranks(*profile, first_rank):
        base = sum(rank*(a+b-rank) for a, b, rank in zip(source, target, middle))
        options = [edge_options(a, b, r, s)
                   for a, b, r, s in zip(source, target[1:], middle, middle[1:])]
        for pairs in product(*options):
            if base+sum(dim for _, _, dim in pairs) < orbit:
                continue
            ranks = tuple((r, p, q) for r, (p, q, _) in zip(middle, (*pairs, (0, 0, 0))))
            if any(sum(ranks[i][d] for i in range(len(source))) > 4 for d in (1, 2)):
                continue
            for a, b, edges, diagonals, required in patterns:
                caps = {key: sum(ranks[key[0]][d] for d in key[1]) for key in edges.values()}
                if flow_bound(a, b, edges, caps) < required:
                    break
                if any(sum(caps[key] for key in diagonal) > required for diagonal in diagonals):
                    break
            else:
                if schur_capacity(source, target, ranks):
                    yield ranks


def edge_profiles():
    (u, v, w, t), (diagonal, jordan) = first_nets()
    for first_rank, net, profiles in zip(
        (3, 3, 2), (diagonal, jordan, diagonal.subs(t, -1)), profiles_by_type()
    ):
        yield {row: assignments for row in sorted(profiles)
               if (assignments := tuple(admissible_edge_ranks(row, first_rank, net, (u, v, w))))}


if __name__ == "__main__":
    expected = ({3: 13, 4: 23, 5: 3}, {3: 15, 4: 34, 5: 13, 6: 2},
                {3: 13, 4: 21, 5: 3})
    for i, profiles in enumerate(edge_profiles()):
        counts = Counter(len(a) for a, _, _ in profiles)
        assignments = sum(map(len, profiles.values()))
        assert counts == expected[i], counts
        assert assignments == (811, 1121, 769)[i], assignments
        print(dict(sorted(counts.items())))
        print(assignments)
