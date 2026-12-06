"""Bounds on graded endomorphism equations from fixed coefficient ranks."""

from collections import Counter
from functools import lru_cache
from itertools import product

from check_e21_coefficient_ranks import check_profile, surviving_profiles


@lru_cache(maxsize=4096)
def endomorphism_capacity(source, target, assignments):
    ranks = dict(assignments)
    width = len(source)
    for shift in range(1-width, width):
        variables = sum(source[i]*source[i+shift]+target[i]*target[i+shift]
                        for i in range(width) if 0 <= i+shift < width)
        required = variables-int(shift == 0)
        if required <= 0:
            continue
        upper = 0
        for i, k in product(range(width), repeat=2):
            if abs(k-i) > 1 or not 0 <= k+shift < width:
                continue
            first = ranks.get((i, k), 0)
            second = ranks.get((i+shift, k+shift), 0)
            upper += target[k+shift]*first + source[i]*second-first*second
        if upper < required:
            return False
    return True


if __name__ == "__main__":
    profiles = surviving_profiles()
    representatives = {(a, b, r) for a, b, r in profiles if a <= b and (b, a, r) in profiles}
    assert len(representatives) == 421
    remaining = set()
    counts = Counter()
    for a, b, ranks in sorted(representatives):
        if check_profile(a, b, ranks, accept_assignment=endomorphism_capacity):
            remaining.add((a, b))
            counts[len(a)] += 1
    assert len(remaining) == 44
    assert counts == {3: 37, 4: 152, 5: 59}, counts
    print("Remaining dimension representatives:", len(remaining))
    print("Remaining rank representatives:", dict(sorted(counts.items())))
