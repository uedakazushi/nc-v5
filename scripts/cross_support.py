"""Necessary zero-pattern constraints for a Schur rank stratum."""

from functools import lru_cache


def support_mask(powers):
    return sum(1 << index for index, power in enumerate(powers) if power)


def minimal_supports(polynomials):
    """Possible witnesses of nonvanishing among the given polynomials."""
    masks = sorted({support_mask(monomial) for polynomial in polynomials for monomial in polynomial},
                   key=lambda mask: (mask.bit_count(), mask))
    minimal = []
    for mask in masks:
        if not any(mask & known == known for known in minimal):
            minimal.append(mask)
    return tuple(minimal)


def compatible_support(positions, nonzero_groups, equations, budget=10000, fixed_support=None,
                       constant_edges=()):
    """Return false only if all scalar support patterns contradict a necessary condition."""
    equations = tuple(sorted({
        tuple(sorted(support_mask(monomial) for monomial in polynomial))
        for polynomial in equations if polynomial
    }))
    edge_masks = tuple((1 << index, (1 << row) | (1 << (5+col)))
                       for index, (row, col) in enumerate(positions))
    nodes = (1 << 10) - 1
    constant_masks = tuple((1 << row) | (1 << (5+col)) for row, col in constant_edges)
    visits = 0

    def connected_component(ones):
        component = 1
        while True:
            expanded = component
            for endpoints in constant_masks:
                if component & endpoints:
                    expanded |= endpoints
            for edge, endpoints in edge_masks:
                if ones & edge and component & endpoints:
                    expanded |= endpoints
            if expanded == component:
                return component
            component = expanded

    all_edges = (1 << len(positions)) - 1

    @lru_cache(maxsize=None)
    def search(zeros):
        nonlocal visits
        visits += 1
        if visits > budget:
            return None
        if any(not any(not term & zeros for term in group) for group in nonzero_groups):
            return False
        if connected_component(all_edges ^ zeros) != nodes:
            return False

        singleton_terms = []
        for equation in equations:
            possible = [term for term in equation if not term & zeros]
            if len(possible) == 1:
                singleton_terms.append(possible[0])
        if not singleton_terms:
            result = True if fixed_support is None else fixed_support(zeros)
            if result is not False:
                return result
            term = all_edges ^ zeros
        else:
            # A valid subset must kill the sole surviving term of this equation.
            term = min(singleton_terms, key=lambda mask: (mask.bit_count(), mask))
        deferred = False
        while term:
            bit = term & -term
            result = search(zeros | bit)
            if result is True:
                return True
            deferred |= result is None
            term ^= bit
        return None if deferred else False

    return search(0)
