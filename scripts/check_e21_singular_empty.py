"""Exclude all singular E21 completions by transpose symmetry and codimension."""

from collections import Counter

from check_e21_coefficient_ranks import check_profile
from check_e21_rank_chart_codimension import codimension_test
from check_e21_rank_stratum_bounds import endomorphism_capacity
from check_e21_rank_stratum_schur import schur_possible
from check_e21_singular_profiles import surviving_profiles


def exclusion_counts(profiles):
    symmetric = {(a, b, ranks) for a, b, ranks in profiles if (b, a, ranks) in profiles}
    first, second = (1, 1, 2, 1), (1, 2, 1, 1)
    assert symmetric == {
        (first, first, (1, 1, 4, 4, 4, 3, 1)),
        (first, first, (1, 1, 4, 5, 3, 3, 1)),
        (second, second, (1, 1, 4, 5, 4, 2, 1)),
        (second, second, (1, 2, 4, 4, 4, 2, 1)),
    }, symmetric
    counts = Counter()
    for source, target, incidence_ranks in sorted(symmetric):
        def check_assignment(a, b, assignments):
            if endomorphism_capacity(a, b, assignments):
                if schur_possible(a, b, assignments):
                    counts[codimension_test(a, b, incidence_ranks, assignments)] += 1
                else:
                    counts["Schur"] += 1
            return False

        check_profile(source, target, incidence_ranks, check_assignment, singular=True)
    assert counts == {"minors": 4}, counts
    return counts


if __name__ == "__main__":
    print(dict(exclusion_counts(surviving_profiles())))
