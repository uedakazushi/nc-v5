"""Bounds on graded endomorphism equations from fixed coefficient ranks."""

from collections import Counter
from functools import lru_cache
from itertools import product

from check_e21_coefficient_ranks import check_profile, flow_bound, surviving_profiles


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
        # X_i groups precede Y_k groups.
        source_sizes = [source[i]*source[i+shift] if 0 <= i+shift < width else 0
                        for i in range(width)]
        source_sizes += [target[k]*target[k+shift] if 0 <= k+shift < width else 0
                         for k in range(width)]
        target_sizes = []
        capacities = {}
        for i, k in product(range(width), repeat=2):
            if abs(k-i) > 1 or not 0 <= k+shift < width:
                continue
            first = ranks.get((i, k), 0)
            second = ranks.get((i+shift, k+shift), 0)
            from_y = target[k+shift]*first
            from_x = source[i]*second
            if not from_x and not from_y:
                continue
            equation = len(target_sizes)
            target_sizes.append(from_x+from_y-first*second)
            if from_x:
                capacities[i, equation] = from_x
            if from_y:
                capacities[width+k, equation] = from_y
        if sum(target_sizes) < required:
            return False
        if flow_bound(source_sizes, target_sizes, {edge: edge for edge in capacities}, capacities) < required:
            return False
    return True


def surviving_representatives():
    profiles = surviving_profiles()
    representatives = {(a, b, r) for a, b, r in profiles if a <= b and (b, a, r) in profiles}
    assert len(representatives) == 421
    return {(a, b, r) for a, b, r in representatives
            if check_profile(a, b, r, accept_assignment=endomorphism_capacity)}


if __name__ == "__main__":
    remaining = surviving_representatives()
    dimensions = {(a, b) for a, b, _ in remaining}
    counts = Counter(len(a) for a, _, _ in remaining)
    assert len(dimensions) == 20
    assert counts == {3: 2, 4: 45, 5: 32}, counts
    print("Remaining dimension representatives:", len(dimensions))
    print("Remaining rank representatives:", dict(sorted(counts.items())))
