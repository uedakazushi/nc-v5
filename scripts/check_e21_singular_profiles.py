"""Enumerate necessary weighted profiles when the second E21 net is singular."""

from collections import Counter

from check_e21_coefficient_ranks import check_profile
from check_e21_rank_stratum_bounds import endomorphism_capacity
from check_e21_weighted_profiles import enumerate_profiles


def surviving_profiles():
    remaining = set()

    def check(source, target, ranks):
        if check_profile(
            source, target, ranks, accept_assignment=endomorphism_capacity, singular=True
        ):
            remaining.add((source, target, ranks))

    counts, by_width = enumerate_profiles(check, singular=True)
    assert (counts["support profiles"], counts["support ranks"]) == (428, 4619), counts
    assert sum(by_width.values()) == counts["support ranks"], by_width
    return remaining


if __name__ == "__main__":
    remaining = surviving_profiles()
    counts = Counter(len(source) for source, _, _ in remaining)
    dimensions = {(source, target) for source, target, _ in remaining}
    assert counts == {3: 5, 4: 51, 5: 44, 6: 5}, counts
    assert len(dimensions) == 32, len(dimensions)
    print(dict(sorted(counts.items())))
    print(f"{len(remaining)} rank profiles, {len(dimensions)} dimension profiles")
