"""Interval covers for three- and four-weight coincident-basepoint completions."""

from collections import Counter

from check_coincident_basepoint_edge_ranks import edge_profiles
from check_coincident_basepoint_five_weights import candidate_chains


def lower_profiles():
    counts, survivors = Counter(), {}
    for kind, table in enumerate(edge_profiles()):
        for profile, assignments in table.items():
            width = len(profile[0])
            if width not in (3, 4):
                continue
            chains = tuple(candidate_chains(*profile[:2], assignments))
            if chains:
                survivors[kind, profile] = chains
                counts[kind, width, "profiles"] += 1
                counts[kind, width, "chains"] += len(chains)
            else:
                counts[kind, width, "excluded"] += 1
    return counts, survivors


if __name__ == "__main__":
    counts, _ = lower_profiles()
    assert counts == {
        (0, 3, "profiles"): 13, (0, 3, "chains"): 20,
        (0, 4, "profiles"): 19, (0, 4, "chains"): 70, (0, 4, "excluded"): 4,
        (1, 3, "profiles"): 15, (1, 3, "chains"): 25,
        (1, 4, "profiles"): 23, (1, 4, "chains"): 85, (1, 4, "excluded"): 11,
        (2, 3, "profiles"): 13, (2, 3, "chains"): 20,
        (2, 4, "profiles"): 17, (2, 4, "chains"): 60, (2, 4, "excluded"): 4,
    }, counts
    print(dict(sorted(counts.items())))
