"""Exclude the three- and six-weight E21 profiles with singular second determinant."""

from collections import Counter

from check_e21_coefficient_ranks import check_profile
from check_e21_rank_chart_codimension import codimension_test
from check_e21_rank_stratum_bounds import endomorphism_capacity
from check_e21_rank_stratum_schur import schur_possible
from check_e21_weighted_profiles import enumerate_profiles


def exclusion_counts():
    counts = Counter()

    def check(source, target, incidence_ranks):
        width = len(source)
        if width not in (3, 6):
            return

        def check_assignment(source, target, assignments):
            if endomorphism_capacity(source, target, assignments):
                if schur_possible(source, target, assignments):
                    outcome = codimension_test(source, target, incidence_ranks, assignments)
                    counts[width, outcome] += 1
                else:
                    counts[width, "Schur"] += 1
            return False

        check_profile(source, target, incidence_ranks, check_assignment, singular=True)

    enumerate_profiles(check, singular=True)
    return counts


if __name__ == "__main__":
    counts = exclusion_counts()
    assert counts == {(3, "Schur"): 4, (3, "minors"): 1,
                      (6, "minors"): 3, (6, "basis"): 3}, counts
    print(dict(counts))
