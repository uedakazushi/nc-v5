#!/usr/bin/env python3
"""Necessary rank-stratum tests after normalizing the w arrow in degrees three through five."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_coupled_cross_incidence import normal_forms
from check_coupled_cross_weight_supports import groebner
from check_cross_vw_u_square_w_graded import matching_bound, required_ranks
from check_cross_vw_u_square_w_ideals import (
    block_minors, generic_rank_test, projected_kernel_generators, rank_equations, small_ideal,
)
from check_cross_vw_u_w_square_degree_two import (
    ARROW_WEIGHTS, arrow_matrix, first_coefficients, graded_layouts, rank_charts,
)

# Matrix positions and arrow indices of a0, a2, b0, b1, a1 in the extension.
EXTENSIONS = ((1, 3, 1), (2, 3, 2), (0, 4, 0), (0, 4, 2), (1, 3, 2))
FIRST_SOURCE = (1, 1, 0, 1, 2)
FIRST_TARGET = (1, 1, 2, 2, 3)


def extension_positions(source, target, degrees, arrows):
    indices = {degree: i for i, degree in enumerate(degrees)}
    return tuple(
        tuple(
            (indices[FIRST_SOURCE[j]-source[c]], 5*j+c,
             indices[FIRST_TARGET[i]-target[r]], 5*i+r, arrows[arrow][r, c])
            for r, c in product(range(5), repeat=2) if arrows[arrow][r, c]
        )
        for i, j, arrow in EXTENSIONS
    )


def reduced_support(blocks, ranks, directions, ring, reduce):
    @lru_cache(None)
    def projected(block, coordinate, side):
        order = ranks[block]
        if not order:
            return True
        entries = {key: value for key, value in blocks[block].items() if key[side] != coordinate}
        return next(block_minors(entries, order, ring, reduce), None) is not None

    return all(any(projected(k, c, 1) and projected(l, r, 0) for k, c, l, r, _ in arrow)
               for arrow in directions)



def nonzero_extension_pairings(blocks, ranks, directions, columns, rows, ring, reduce):
    transposes = tuple({(col, row): value for (row, col), value in block.items()}
                       for block in blocks)

    @lru_cache(None)
    def projected(index, slots, transpose):
        entries = transposes[index] if transpose else blocks[index]
        coordinates = rows[index] if transpose else columns[index]
        return projected_kernel_generators(entries, coordinates, ranks[index], slots, ring, reduce)

    for arrow in directions:
        pieces = defaultdict(dict)
        for k, c, l, r, value in arrow:
            coefficient = reduce(ring.from_expr(value))
            if coefficient:
                pieces[k, l][r, c] = coefficient
        for (k, l), entries in pieces.items():
            right = projected(k, frozenset(c for _, c in entries), False)
            left = projected(l, frozenset(r for r, _ in entries), True)
            if any(reduce(sum(
                (L[r]*value*R[c] for (r, c), value in entries.items() if r in L and c in R),
                ring.zero,
            )) for L, R in product(left, right)):
                break
        else:
            return False
    return True



def independent_extension_pair(blocks, ranks, directions, columns, rows, ring, reduce):
    """Return None when the cofactor or polynomial calculations exceed the bounds."""
    pieces = defaultdict(dict)
    # The a0 and b1 directions both lower the composite weight by one.
    for side, arrow in enumerate((directions[0], directions[3])):
        for k, c, l, r, value in arrow:
            if (coefficient := reduce(ring.from_expr(value))):
                pieces[k, l][side, r, c] = coefficient

    evaluations = {}
    for (k, l), entries in pieces.items():
        if ranks[k] == len(columns[k]) or ranks[l] == len(rows[l]):
            continue
        transpose = {(col, row): value for (row, col), value in blocks[l].items()}
        right_choices = comb(len(columns[k]), ranks[k]+1)*comb(
            len({r for r, _ in blocks[k]}), ranks[k],
        )
        left_choices = comb(len(rows[l]), ranks[l]+1)*comb(
            len({r for r, _ in transpose}), ranks[l],
        )
        if max(right_choices, left_choices) > 1200:
            return None
        right = projected_kernel_generators(
            blocks[k], columns[k], ranks[k], {c for _, _, c in entries}, ring, reduce,
        )
        left = projected_kernel_generators(
            transpose, rows[l], ranks[l], {r for _, r, _ in entries}, ring, reduce,
        )
        if len(left)*len(right) > 1200:
            return None
        for left_vector, right_vector in product(left, right):
            terms = [[], []]
            for (side, r, c), coefficient in entries.items():
                if r in left_vector and c in right_vector:
                    terms[side].append((left_vector[r], coefficient, right_vector[c]))
            if sum(len(a)*len(b)*len(c) for part in terms for a, b, c in part) > 3000:
                return None
            f, g = (reduce(sum((a*b*c for a, b, c in part), ring.zero)) for part in terms)
            if not (f or g) or (f, g) in evaluations:
                continue
            for a, b in evaluations:
                if len(a)*len(g) + len(b)*len(f) > 5000:
                    return None
                if reduce(a*g-b*f):
                    return True
            evaluations[f, g] = None
            if len(evaluations) > 80:
                return None
    return False



def second_variations(source, target, degrees):
    """Group the second-net derivative columns by variation weight."""
    indices = {degree: i for i, degree in enumerate(degrees)}
    groups = defaultdict(list)
    first = first_coefficients()
    for arrow, row, col in product(range(3), range(5), range(5)):
        degree = target[row] - source[col] - ARROW_WEIGHTS[arrow]
        groups[degree].append(tuple(
            (indices[FIRST_SOURCE[j]-source[col]], 5*j+col,
             indices[FIRST_TARGET[i]-target[row]], 5*i+row, value)
            for i, j, value in first[arrow]
        ))
    return [
        (rank, groups[degree])
        for degree, rank in required_ranks(source, target, ARROW_WEIGHTS).items() if rank > 0
    ]


def second_support_possible(blocks, ranks, variations, columns, rows, ring, reduce):
    """Bound the derivative rank before and after restricting each weight pair."""
    @lru_cache(None)
    def projected(block, slot, side):
        rank = ranks[block]
        if rank == (len(rows[block]) if side == 0 else len(columns[block])):
            return False
        if not rank:
            return True
        entries = {key: value for key, value in blocks[block].items() if key[side] != slot}
        return next(block_minors(entries, rank, ring, reduce), None) is not None

    for required, directions in variations:
        entries = {}
        pieces = defaultdict(dict)
        for index, direction in enumerate(directions):
            for k, c, l, r, coefficient in direction:
                if projected(k, c, 1) and projected(l, r, 0):
                    key = (25*r+c, index)
                    entries[key] = pieces[k, l][key] = coefficient
        if matching_bound(entries) < required:
            return False

        def rank_of(entries):
            row_indices = {row: i for i, row in enumerate(sorted({row for row, _ in entries}))}
            data = {(row_indices[row], col): s.QQ(value) for (row, col), value in entries.items()}
            return DomainMatrix.from_dok(data, (len(row_indices), len(directions)), s.QQ).rank()

        if rank_of(entries) < required:
            return False
        capacity = {}
        offset = 0
        for (k, l), local in pieces.items():
            dimension = (len(columns[k])-ranks[k])*(len(rows[l])-ranks[l])
            size = min(dimension, rank_of(local))
            active_columns = {column for _, column in local}
            capacity.update({(i, j): 1 for i in range(offset, offset+size) for j in active_columns})
            offset += size
        if matching_bound(capacity) < required:
            return False
    return True


def second_pairings_possible(blocks, ranks, variations, columns, rows, ring, reduce):
    """Check rank bounds of the cofactor evaluations in each variation weight."""
    transposes = tuple({(c, r): f for (r, c), f in entries.items()} for entries in blocks)

    @lru_cache(None)
    def projected(index, slots, transpose):
        entries = transposes[index] if transpose else blocks[index]
        positions = rows[index] if transpose else columns[index]
        return projected_kernel_generators(entries, positions, ranks[index], slots, ring, reduce)

    def evaluation_rows(directions):
        pieces = defaultdict(list)
        for index, direction in enumerate(directions):
            for k, c, l, r, value in direction:
                pieces[k, l].append((r, c, index, value))
        for (k, l), entries in pieces.items():
            if ranks[k] == len(columns[k]) or ranks[l] == len(rows[l]):
                continue
            right_count = comb(len(columns[k]), ranks[k]+1)*comb(len(rows[k]), ranks[k])
            left_count = comb(len(rows[l]), ranks[l]+1)*comb(len(columns[l]), ranks[l])
            if right_count + left_count > 350:
                yield None
                return
            right = projected(k, frozenset(c for _, c, _, _ in entries), False)
            left = projected(l, frozenset(r for r, _, _, _ in entries), True)
            for left_vector, right_vector in product(left, right):
                terms = [(index, coefficient, left_vector[r], right_vector[c])
                         for r, c, index, coefficient in entries
                         if r in left_vector and c in right_vector]
                if sum(len(a)*len(b) for _, _, a, b in terms) > 1500:
                    yield None
                    return
                values = [ring.zero for _ in directions]
                for index, coefficient, a, b in terms:
                    values[index] += coefficient*a*b
                yield tuple(map(reduce, values))

    deferred = False
    for required, directions in sorted(variations, key=lambda item: item[0]):
        status = generic_rank_test(evaluation_rows(directions), required, ring, compress=True)
        if status is False:
            return False
        deferred |= status is None
    return None if deferred else True


def chart_statuses(blocks, distributions, determinant, directions, columns, rows, variations):
    bounds = tuple(matching_bound(block) for block in blocks)
    variables = sorted(set().union(*(value.free_symbols for b in blocks for value in b.values())),
                       key=str)
    zero = groebner([], variables)
    ring, identity = normal_forms(zero)

    @lru_cache(None)
    def deleted_bound(block, coordinate, side):
        return matching_bound({
            key: value for key, value in blocks[block].items() if key[side] != coordinate
        })

    @lru_cache(None)
    def small_equations(index, rank):
        if rank == bounds[index]:
            return ()
        return tuple({
            minor.as_expr()
            for minor in block_minors(blocks[index], rank+1, ring, identity)
            if len(minor) == 1 or sum(minor.LM) == 1
        })

    for ranks in distributions:
        if any(rank > bound for rank, bound in zip(ranks, bounds)):
            yield "incidence support"
            continue
        if not all(any(ranks[k] <= deleted_bound(k, c, 1) and ranks[l] <= deleted_bound(l, r, 0)
                       for k, c, l, r, _ in arrow) for arrow in directions):
            yield "extension support"
            continue
        equations = {f for i, rank in enumerate(ranks) for f in small_equations(i, rank)}
        base = small_ideal(equations, zero)
        polynomial_ring, reduce = normal_forms(base)
        if not any(reduce(polynomial_ring.from_expr(f)) for f in determinant):
            yield "determinant"
        elif any(rank and next(block_minors(block, rank, polynomial_ring, reduce), None) is None
                 for block, rank in zip(blocks, ranks)):
            yield "lower rank"
        elif not reduced_support(blocks, ranks, directions, polynomial_ring, reduce):
            yield "reduced extension support"
        elif not nonzero_extension_pairings(
            blocks, ranks, directions, columns, rows, polynomial_ring, reduce,
        ):
            yield "cofactor pairings"
        else:
            independent = independent_extension_pair(
                blocks, ranks, directions, columns, rows, polynomial_ring, reduce,
            )
            if independent is False:
                yield "dependent extensions"
            elif not second_support_possible(
                blocks, ranks, variations, columns, rows, polynomial_ring, reduce,
            ):
                yield "second support"
            else:
                second = second_pairings_possible(
                    blocks, ranks, variations, columns, rows, polynomial_ring, reduce,
                )
                if second is False:
                    yield "second pairings"
                else:
                    statuses = {
                        (True, True): "remaining",
                        (None, None): "both deferred",
                        (None, True): "independence deferred",
                        (True, None): "second pairings deferred",
                    }
                    yield statuses[independent, second]



def connected_coordinates(arrows):
    """Check whether the permitted entries can connect all ten basis vectors."""
    neighbors = [set() for _ in range(10)]
    for arrow in arrows:
        for row, col in arrow.todok():
            neighbors[col].add(5+row)
            neighbors[5+row].add(col)
    seen = {0}
    pending = [0]
    while pending:
        for vertex in neighbors[pending.pop()] - seen:
            seen.add(vertex)
            pending.append(vertex)
    return len(seen) == 10



def quintic_ideal_obstruction(blocks, ranks, determinant):
    """Test the determinant and rank lower bounds against all upper-rank minors."""
    variables = sorted(set().union(*(value.free_symbols for b in blocks for value in b.values())),
                       key=str)
    zero = groebner([], variables)
    ring, identity = normal_forms(zero)
    equations = rank_equations(dict(enumerate(blocks)), ranks, ring, identity)
    if len(equations) > 80:
        return None
    ideal = groebner(equations, variables)
    ring, reduce = normal_forms(ideal)

    def vanishes_up_to_fourth_power(polynomial):
        power = polynomial
        for _ in range(3):
            if not power:
                return True
            if len(power)*len(polynomial) > 5000:
                return False
            power = reduce(power*polynomial)
        return not power

    if all(vanishes_up_to_fourth_power(reduce(ring.from_expr(f))) for f in determinant):
        return True
    return any(rank and next(block_minors(block, rank, ring, reduce), None) is None
               for block, rank in zip(blocks, ranks))


def census(determinant_degree):
    statuses = Counter()
    charts = Counter()
    disconnected_charts = 0
    quintic_deferred = 0
    live_charts = Counter()
    live_layouts = set()
    for source, target, blocks, distributions in graded_layouts(determinant_degree):
        columns = tuple(tuple(5*i+j for i, j in product(range(5), repeat=2)
                              if FIRST_SOURCE[i]-source[j] == degree) for degree in blocks)
        rows = tuple(tuple(5*i+j for i, j in product(range(5), repeat=2)
                           if FIRST_TARGET[i]-target[j] == degree) for degree in blocks)
        variations = second_variations(source, target, blocks)
        arrows = [arrow_matrix(source, target, i) for i in range(3)]
        for ranks, _, normal, det in rank_charts(source, target, arrows, determinant_degree):
            charts[sum(ranks)] += 1
            if not connected_coordinates((*arrows[:2], normal)):
                disconnected_charts += 1
                statuses["disconnected support"] += len(distributions)
                continue
            subs = {value: normal[i, j]
                    for (i, j), value in s.SparseMatrix(arrows[2]).todok().items()}
            entries = tuple({key: f for key, value in block.items() if (f := value.xreplace(subs))}
                            for block in blocks.values())
            directions = extension_positions(source, target, blocks, (*arrows[:2], normal))
            outcomes = Counter()
            results = chart_statuses(entries, distributions, det, directions, columns, rows, variations)
            for profile, status in zip(distributions, results):
                if determinant_degree == 5 and status in (
                    "remaining", "independence deferred", "second pairings deferred", "both deferred",
                ):
                    obstruction = quintic_ideal_obstruction(entries, profile, det)
                    if obstruction is None:
                        quintic_deferred += 1
                    elif obstruction:
                        status = "quintic ideal"
                outcomes[status] += 1
            statuses.update(outcomes)
            if any(outcomes[status] for status in (
                "remaining", "independence deferred", "second pairings deferred", "both deferred",
            )):
                live_charts[sum(ranks)] += 1
                live_layouts.add((source, target))
    return (dict(charts), dict(statuses), dict(live_charts), len(live_layouts),
            disconnected_charts, quintic_deferred)


def main():
    expected = {
        3: ({2: 27, 3: 29, 4: 7}, {
            "disconnected support": 100, "incidence support": 24,
            "extension support": 45, "determinant": 20,
            "lower rank": 10, "reduced extension support": 13,
            "cofactor pairings": 7, "second support": 8,
            "second pairings deferred": 22, "both deferred": 68,
            "remaining": 6,
        }, {2: 8, 3: 16, 4: 7}, 22, 23, 0),
        4: ({1: 26, 2: 48, 3: 30, 4: 5}, {
            "disconnected support": 986, "incidence support": 85,
            "extension support": 131, "determinant": 111,
            "lower rank": 2, "reduced extension support": 15,
            "cofactor pairings": 17, "second support": 14,
            "second pairings": 1, "second pairings deferred": 61,
            "both deferred": 112, "remaining": 25,
        }, {1: 3, 2: 15, 3: 18, 4: 5}, 26, 68, 0),
        5: ({0: 8, 1: 22, 2: 22, 3: 9, 4: 1}, {
            "disconnected support": 439, "determinant": 28,
            "reduced extension support": 1, "cofactor pairings": 1,
            "quintic ideal": 6, "independence deferred": 1,
            "second pairings deferred": 3, "both deferred": 3,
            "remaining": 6,
        }, {2: 1, 3: 5}, 5, 53, 3),
    }
    for determinant_degree, reference in sorted(expected.items()):
        result = census(determinant_degree)
        assert result == reference, (determinant_degree, result)
        print(determinant_degree, result, flush=True)


if __name__ == "__main__":
    main()
