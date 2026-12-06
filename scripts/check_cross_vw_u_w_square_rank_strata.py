#!/usr/bin/env python3
"""Necessary rank-stratum tests after normalizing the w arrow in degrees three through five."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, islice, product
from math import comb, prod

import sympy as s
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.matrices import DomainMatrix

from check_coupled_cross_incidence import minor_evaluator, normal_forms
from cross_support import compatible_support, minimal_supports
from cross_torus_support import torus_test
from check_jordanian_completion import net_schur_rank
from check_coupled_cross_weight_supports import groebner
from check_diagonal_thin_completions import second_rigidity_rank
from check_cross_vw_u_square_w_graded import matching_bound, required_ranks
from check_cross_vw_u_square_w_ideals import (
    binomial_normal_forms, binomial_rules, block_minors, generic_rank_test, projected_kernel_generators, rank_equations, rule_reducer, small_ideal,
)
from check_cross_vw_u_w_square_degree_two import (
    ARROW_WEIGHTS, arrow_matrix, first_coefficients, graded_layouts, rank_charts,
)

# Matrix positions and arrow indices of a0, a2, b0, b1, a1 in the extension.
EXTENSIONS = ((1, 3, 1), (2, 3, 2), (0, 4, 0), (0, 4, 2), (1, 3, 2))
FIRST_SOURCE = (1, 1, 0, 1, 2)
FIRST_TARGET = (1, 1, 2, 2, 3)

NONRIGID_SCHUR_PROFILE = ((0, 0, 0, 1, 2), (0, 1, 1, 2, 3), (1, 1, 1), (1, 3, 6, 6, 2, 0))
NON_SCHUR_COMPANION_PROFILE = (*NONRIGID_SCHUR_PROFILE[:3], (1, 3, 5, 6, 3, 0))
MOVING_QUARTIC_PROFILE = ((0, 1, 2, 2, 3), (1, 2, 3, 3, 3), (1, 1, 1), (0, 4, 7, 5, 2, 0))
NON_SCHUR_QUARTIC_PROFILE = ((0, 0, 1, 2, 3), (1, 1, 2, 3, 3), (1, 1, 1), (0, 3, 4, 5, 4, 2))
MOVING_PENCIL_QUARTIC_PROFILE = ((0, 0, 1, 1, 2), (0, 1, 2, 2, 3), (1, 1, 1), (1, 4, 6, 5, 2, 0))
MOVING_PENCIL_COMPANION_PROFILE = (*MOVING_PENCIL_QUARTIC_PROFILE[:3], (1, 5, 5, 5, 2, 0))
MOVING_CUBIC_PROFILE = ((0, 1, 1, 2, 3), (1, 2, 2, 2, 3), (1, 1, 1), (0, 2, 5, 7, 3, 1))
PARALLEL_TAIL_CUBIC_PROFILE = ((0, 1, 2, 2, 3), (1, 2, 2, 3, 3), (1, 2, 1), (0, 3, 6, 5, 3, 1))
DOUBLE_RANK_TWO_CUBIC_PROFILE = ((0, 1, 1, 2, 2), (1, 1, 2, 2, 3), (2, 2), (1, 5, 7, 4, 1))
MIXED_RANK_CUBIC_PROFILE = (*DOUBLE_RANK_TWO_CUBIC_PROFILE[:2], (1, 2), (1, 5, 7, 4, 1))
REVERSE_MIXED_CUBIC_PROFILES = tuple(
    (*DOUBLE_RANK_TWO_CUBIC_PROFILE[:2], (2, 1), ranks)
    for ranks in ((1, 4, 8, 4, 1), (1, 5, 7, 4, 1))
)
SINGLE_RANK_CUBIC_PROFILE = (*DOUBLE_RANK_TWO_CUBIC_PROFILE[:2], (1, 1), (1, 5, 7, 4, 1))
PROPORTIONAL_QUARTIC_PROFILE = ((0, 1, 1, 2, 3), (1, 2, 2, 3, 3), (1, 1, 1), (0, 3, 5, 6, 4, 0))
PROPORTIONAL_COMPANION_PROFILE = (*PROPORTIONAL_QUARTIC_PROFILE[:3], (0, 3, 5, 6, 3, 1))
RANK_ONE_PENCIL_QUARTIC_PROFILE = ((0, 1, 1, 2, 2), (1, 2, 2, 2, 3), (1, 2), (1, 6, 8, 3, 0))
RANK_ONE_COMPANION_PROFILE = (*RANK_ONE_PENCIL_QUARTIC_PROFILE[:3], (1, 7, 7, 3, 0))
TAIL_NORMAL_FORM_QUARTIC_PROFILE = (*RANK_ONE_PENCIL_QUARTIC_PROFILE[:3], (1, 6, 7, 4, 0))
ZERO_COLUMN_QUARTIC_PROFILE = (*RANK_ONE_PENCIL_QUARTIC_PROFILE[:3], (1, 7, 7, 2, 1))
HEAD_BOUNDARY_QUARTIC_PROFILE = (*RANK_ONE_PENCIL_QUARTIC_PROFILE[:3], (1, 6, 7, 3, 1))
LOWER_INCIDENCE_QUARTIC_PROFILE = (*RANK_ONE_PENCIL_QUARTIC_PROFILE[:3], (1, 6, 6, 4, 1))
INDEPENDENT_ROWS_QUARTIC_PROFILE = (*RANK_ONE_PENCIL_QUARTIC_PROFILE[:3], (1, 7, 6, 3, 1))
RANK_ONE_W_QUARTIC_PROFILE = (*HEAD_BOUNDARY_QUARTIC_PROFILE[:2], (1, 1), (1, 6, 7, 3, 1))
TWO_QUADRATICS_QUARTIC_PROFILE = ((0, 1, 1, 2, 2), (1, 1, 2, 3, 3), (2, 1), (2, 5, 6, 4, 1))
CUBIC_FACTOR_QUARTIC_PROFILE = ((0, 0, 1, 1, 1), (0, 1, 2, 2, 2), (1, 1), (3, 7, 6, 2, 0))
INVARIANT_LINE_QUARTIC_PROFILE = ((0, 0, 0, 1, 2), (1, 1, 1, 2, 2), (1, 1), (0, 3, 6, 6, 3))
RECTANGULAR_QUARTIC_PROFILE = ((0, 1, 1, 1, 2), (1, 2, 2, 2, 2), (1, 1), (0, 5, 8, 4, 1))
COMPLEMENT_QUADRATIC_CUBIC_PROFILE = ((0, 1, 1, 1, 2), (0, 1, 2, 2, 3), (1, 1, 1), (1, 5, 6, 5, 1, 0))
TWO_COLUMN_COMPLEMENT_CUBIC_PROFILE = ((0, 0, 0, 0, 1), (0, 0, 1, 1, 2), (2, 1), (1, 5, 8, 4, 0))
BORDERED_COMPLEMENT_CUBIC_PROFILE = ((0, 0, 0, 1, 1), (0, 1, 1, 1, 2), (1, 1), (2, 6, 8, 2, 0))
FULL_W_CUBIC_PROFILE = ((0, 1, 1, 1, 1), (1, 1, 1, 2, 2), (3,), (3, 9, 5, 1))
DUAL_FULL_W_CUBIC_PROFILE = ((0, 0, 1, 1, 1), (1, 1, 1, 1, 2), (3,), (1, 8, 7, 2))
JORDAN_COMPLEMENT_CUBIC_PROFILE = ((0, 1, 1, 1, 1), (0, 1, 2, 2, 2), (1, 1), (4, 7, 6, 1, 0))
MIDDLE_RANK_TWO_CUBIC_PROFILE = ((0, 0, 1, 1, 1), (0, 1, 1, 2, 2), (1, 2), (3, 7, 7, 1, 0))
MIDDLE_RANK_TWO_COMPANION_PROFILE = (*MIDDLE_RANK_TWO_CUBIC_PROFILE[:3], (3, 7, 6, 2, 0))
RANK_ONE_MIDDLE_MOVING_CUBIC_PROFILE = ((0, 0, 1, 1, 1), (0, 1, 1, 2, 2), (1, 1), (2, 7, 7, 2, 0))
RANK_ONE_MIDDLE_COMPANION_CUBIC_PROFILE = (*RANK_ONE_MIDDLE_MOVING_CUBIC_PROFILE[:3], (3, 7, 6, 2, 0))
RANK_ONE_MIDDLE_FINAL_CUBIC_PROFILE = (*RANK_ONE_MIDDLE_MOVING_CUBIC_PROFILE[:3], (3, 6, 7, 2, 0))
BOTH_BORDERED_CUBIC_PROFILE = ((0, 1, 1, 1, 2), (1, 1, 2, 2, 2), (1, 1), (0, 4, 8, 5, 1))
BOTH_BORDERED_COMPANION_CUBIC_PROFILE = (*BOTH_BORDERED_CUBIC_PROFILE[:3], (0, 5, 8, 4, 1))
BOTH_BORDERED_RANK_TWO_CUBIC_PROFILE = (*BOTH_BORDERED_CUBIC_PROFILE[:2], (2, 1), (0, 4, 9, 4, 1))
BOTH_BORDERED_RANK_TWO_FINAL_CUBIC_PROFILE = (*BOTH_BORDERED_CUBIC_PROFILE[:2], (2, 1), (0, 4, 8, 5, 1))
LAST_CUBIC_SINGULAR_SECOND_PROFILE = ((0, 0, 1, 1, 2), (1, 1, 1, 2, 2), (1, 1), (0, 4, 7, 6, 1))
LAST_CUBIC_FIRST_PROFILE = (*LAST_CUBIC_SINGULAR_SECOND_PROFILE[:3], (0, 3, 7, 6, 2))
LAST_CUBIC_RANK_TWO_PROPORTIONAL_PROFILE = (*LAST_CUBIC_FIRST_PROFILE[:2], (2, 1), (0, 3, 8, 6, 1))
LAST_CUBIC_RANK_TWO_RANK_SEVEN_PROFILE = (*LAST_CUBIC_RANK_TWO_PROPORTIONAL_PROFILE[:3], (0, 3, 7, 6, 2))
LAST_CUBIC_RANK_TWO_RANK_EIGHT_PROFILE = (*LAST_CUBIC_RANK_TWO_PROPORTIONAL_PROFILE[:3], (0, 3, 8, 5, 2))
LAST_CUBIC_FINAL_PROFILE = (*LAST_CUBIC_RANK_TWO_PROPORTIONAL_PROFILE[:3], (0, 4, 8, 5, 1))
QUARTIC_RANK_TWO_QUOTIENT_COMPANION_PROFILE = ((0, 0, 0, 1, 1), (1, 1, 1, 1, 2), (2,), (1, 7, 8, 2))
QUARTIC_RANK_TWO_QUOTIENT_FINAL_PROFILE = (*QUARTIC_RANK_TWO_QUOTIENT_COMPANION_PROFILE[:3], (1, 7, 7, 3))
QUARTIC_TWO_PENCIL_RANK_TWO_PROFILE = ((0, 0, 0, 1, 1), (0, 1, 1, 2, 2), (1, 2), (2, 6, 7, 3, 0))
QUARTIC_TWO_PENCIL_RANK_ONE_PROFILE = (*QUARTIC_TWO_PENCIL_RANK_TWO_PROFILE[:2], (1, 1), (2, 6, 7, 3, 0))
QUARTIC_THREE_BY_FOUR_RANK_ONE_PROFILE = ((0, 1, 1, 1, 1), (1, 1, 2, 2, 2), (1,), (3, 8, 6, 1))
QUARTIC_THREE_BY_FOUR_RANK_TWO_PROFILES = tuple(
    (*QUARTIC_THREE_BY_FOUR_RANK_ONE_PROFILE[:2], (2,), ranks)
    for ranks in ((3, 8, 6, 1), (3, 9, 5, 1))
)
QUARTIC_THREE_ROWS_TERMINAL_SCALAR_PROFILES = tuple(
    ((0, 0, 0, 0, 1), (0, 1, 1, 1, 2), (1, 1), ranks)
    for ranks in ((1, 5, 8, 4, 0), (1, 6, 7, 4, 0), (1, 6, 8, 3, 0))
)
QUARTIC_BORDERED_TERMINAL_SCALAR_PROFILE = ((0, 0, 1, 1, 2), (1, 1, 1, 2, 3), (2, 1), (1, 3, 7, 6, 1))
QUARTIC_BORDERED_TERMINAL_COMPANION_PROFILE = (*QUARTIC_BORDERED_TERMINAL_SCALAR_PROFILE[:3], (1, 4, 7, 5, 1))
QUARTIC_BORDERED_TERMINAL_RANK_ONE_PROFILE = (*QUARTIC_BORDERED_TERMINAL_SCALAR_PROFILE[:2], (1, 1), (1, 4, 6, 5, 2))
QUARTIC_TWO_LINEAR_TAIL_PROFILE = ((0, 0, 1, 2, 2), (1, 1, 2, 2, 3), (1, 1), (1, 5, 6, 4, 2))
QUARTIC_PROPORTIONAL_TAIL_RANK_TWO_PROFILE = (QUARTIC_TWO_LINEAR_TAIL_PROFILE[0], QUARTIC_TWO_LINEAR_TAIL_PROFILE[1], (1, 2), (1, 6, 6, 4, 1))
QUARTIC_PROPORTIONAL_TAIL_INVERTIBLE_PROFILE = (*QUARTIC_PROPORTIONAL_TAIL_RANK_TWO_PROFILE[:3], (1, 5, 6, 4, 2))
QUARTIC_PROPORTIONAL_TAIL_FINAL_PROFILE = (*QUARTIC_PROPORTIONAL_TAIL_INVERTIBLE_PROFILE[:3], (1, 5, 6, 5, 1))
QUARTIC_DOUBLE_PENCIL_MINIMAL_THIRD_PROFILE = ((0, 0, 1, 1, 2), (1, 1, 2, 2, 2), (2, 1), (0, 4, 7, 5, 2))
QUARTIC_DOUBLE_PENCIL_FOURTH_TWO_PROFILE = (*QUARTIC_DOUBLE_PENCIL_MINIMAL_THIRD_PROFILE[:3], (0, 4, 8, 4, 2))
QUARTIC_DOUBLE_PENCIL_LAST_PROFILE = (*QUARTIC_DOUBLE_PENCIL_FOURTH_TWO_PROFILE[:3], (0, 4, 8, 5, 1))
QUARTIC_DOUBLE_PENCIL_ONE_ONE_FOURTH_THREE_PROFILE = (*QUARTIC_DOUBLE_PENCIL_LAST_PROFILE[:2], (1, 1), (0, 4, 8, 4, 2))
QUARTIC_DOUBLE_PENCIL_ONE_ONE_THIRD_FOUR_PROFILE = (*QUARTIC_DOUBLE_PENCIL_ONE_ONE_FOURTH_THREE_PROFILE[:3], (0, 4, 7, 5, 2))
QUARTIC_DOUBLE_PENCIL_ONE_ONE_FINAL_PROFILE = (*QUARTIC_DOUBLE_PENCIL_ONE_ONE_THIRD_FOUR_PROFILE[:3], (0, 4, 8, 5, 1))
QUARTIC_TWO_LINEAR_HEAD_PROFILE = ((0, 1, 2, 2, 2), (1, 2, 2, 3, 3), (1, 1), (2, 6, 6, 3, 1))
QUARTIC_TWO_LINEAR_HEAD_COMPANION_PROFILE = (*QUARTIC_TWO_LINEAR_HEAD_PROFILE[:3], (3, 6, 6, 3, 0))
QUARTIC_TWO_LINEAR_HEAD_THIRD_ONE_FIXED_PROFILE = (*QUARTIC_TWO_LINEAR_HEAD_COMPANION_PROFILE[:2], (1, 2), (3, 7, 5, 3, 0))
QUARTIC_TWO_LINEAR_HEAD_THIRD_ONE_FINAL_PROFILE = (*QUARTIC_TWO_LINEAR_HEAD_THIRD_ONE_FIXED_PROFILE[:3], (2, 7, 5, 3, 1))
QUARTIC_TWO_LINEAR_HEAD_SECOND_TWO_PROFILE = (*QUARTIC_TWO_LINEAR_HEAD_THIRD_ONE_FINAL_PROFILE[:3], (2, 6, 6, 3, 1))
QUARTIC_TWO_LINEAR_HEAD_FINAL_A_PROFILE = (*QUARTIC_TWO_LINEAR_HEAD_SECOND_TWO_PROFILE[:3], (2, 7, 6, 2, 1))
QUARTIC_TWO_LINEAR_HEAD_FINAL_B_PROFILE = (*QUARTIC_TWO_LINEAR_HEAD_SECOND_TWO_PROFILE[:3], (2, 7, 6, 3, 0))
QUARTIC_BORDERED_TWO_THIRD_THREE_PROFILE = ((0, 1, 1, 1, 2), (1, 1, 2, 2, 3), (1, 1), (1, 5, 6, 5, 1))
QUARTIC_BORDERED_TWO_ZERO_HEAD_PROFILE = (*QUARTIC_BORDERED_TWO_THIRD_THREE_PROFILE[:3], (1, 5, 7, 5, 0))
QUARTIC_BORDERED_TWO_ONE_ONE_FINAL_A_PROFILE = (*QUARTIC_BORDERED_TWO_ZERO_HEAD_PROFILE[:3], (1, 4, 7, 5, 1))
QUARTIC_BORDERED_TWO_FOURTH_ONE_PROFILE = (*QUARTIC_BORDERED_TWO_ONE_ONE_FINAL_A_PROFILE[:2], (2, 1), (1, 5, 8, 3, 1))
QUARTIC_BORDERED_TWO_ZERO_D_PROFILE = (*QUARTIC_BORDERED_TWO_FOURTH_ONE_PROFILE[:3], (1, 5, 8, 4, 0))
QUARTIC_BORDERED_TWO_SECOND_THIRD_TWO_PROFILE = (*QUARTIC_BORDERED_TWO_ZERO_D_PROFILE[:3], (1, 4, 7, 5, 1))
QUARTIC_BORDERED_TWO_SECOND_THREE_THIRD_TWO_PROFILE = (*QUARTIC_BORDERED_TWO_SECOND_THIRD_TWO_PROFILE[:3], (1, 5, 7, 4, 1))
QUARTIC_BORDERED_TWO_FINAL_PROFILE = (*QUARTIC_BORDERED_TWO_SECOND_THREE_THIRD_TWO_PROFILE[:3], (1, 4, 8, 4, 1))
QUARTIC_FINAL_LAYOUT_RANK_ONE_PROFILE = ((0, 0, 1, 1, 1), (1, 1, 1, 2, 2), (1,), (2, 7, 7, 2))
QUARTIC_FINAL_LAYOUT_SECOND_TWO_A_PROFILE = (*QUARTIC_FINAL_LAYOUT_RANK_ONE_PROFILE[:2], (3,), (2, 8, 6, 2))
QUARTIC_FINAL_LAYOUT_SECOND_TWO_B_PROFILE = (*QUARTIC_FINAL_LAYOUT_SECOND_TWO_A_PROFILE[:3], (2, 8, 7, 1))
QUARTIC_FINAL_LAYOUT_RANK_THREE_FINAL_A_PROFILE = (*QUARTIC_FINAL_LAYOUT_SECOND_TWO_B_PROFILE[:3], (2, 9, 5, 2))
QUARTIC_FINAL_LAYOUT_RANK_THREE_FINAL_B_PROFILE = (*QUARTIC_FINAL_LAYOUT_SECOND_TWO_B_PROFILE[:3], (2, 9, 6, 1))
QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_THREE_PROFILE = (*QUARTIC_FINAL_LAYOUT_RANK_THREE_FINAL_B_PROFILE[:2], (2,), (2, 9, 5, 2))
QUARTIC_FINAL_LAYOUT_RANK_TWO_FOURTH_ONE_PROFILE = (*QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_THREE_PROFILE[:3], (2, 9, 6, 1))
QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_FIVE_FOURTH_ONE_PROFILE = (*QUARTIC_FINAL_LAYOUT_RANK_TWO_FOURTH_ONE_PROFILE[:3], (2, 8, 7, 1))
QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_FOUR_FOURTH_TWO_PROFILE = (*QUARTIC_FINAL_LAYOUT_RANK_TWO_FOURTH_ONE_PROFILE[:3], (2, 8, 6, 2))
QUARTIC_FINAL_LAYOUT_LAST_PROFILE = (*QUARTIC_FINAL_LAYOUT_RANK_TWO_FOURTH_ONE_PROFILE[:3], (2, 7, 7, 2))
QUARTIC_BORDERED_TWO_ONE_ONE_FINAL_B_PROFILE = (*QUARTIC_BORDERED_TWO_ZERO_HEAD_PROFILE[:3], (1, 5, 7, 4, 1))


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



def nonzero_extension_pairings(blocks, ranks, directions, columns, rows, ring, reduce, bounded=False):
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
            if bounded:
                if ranks[k] == len(columns[k]) or ranks[l] == len(rows[l]):
                    continue
                count = comb(len(columns[k]), ranks[k]+1)*comb(len(rows[k]), ranks[k])
                count += comb(len(rows[l]), ranks[l]+1)*comb(len(columns[l]), ranks[l])
                if count > 350:
                    break
            right = projected(k, frozenset(c for _, c in entries), False)
            left = projected(l, frozenset(r for r, _ in entries), True)
            if bounded and len(right)*len(left) > 500:
                break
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


def second_pairings_possible(
    blocks, ranks, variations, columns, rows, ring, reduce, *,
    compress=True, cofactor_budget=350, max_cofactor_rank=None,
):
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
            if max_cofactor_rank is not None and max(ranks[k], ranks[l]) > max_cofactor_rank:
                yield None
                return
            right_count = comb(len(columns[k]), ranks[k]+1)*comb(len(rows[k]), ranks[k])
            left_count = comb(len(rows[l]), ranks[l]+1)*comb(len(columns[l]), ranks[l])
            if right_count + left_count > cofactor_budget:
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
        status = generic_rank_test(evaluation_rows(directions), required, ring, compress=compress)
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



def quintic_ideal_status(source, target, blocks, ranks, determinant,
                         directions, columns, rows, variations):
    """Test the remaining degree-five candidates using all upper-rank minors."""
    variables = sorted(set().union(*(value.free_symbols for b in blocks for value in b.values())),
                       key=str)
    zero = groebner([], variables)
    ring, identity = normal_forms(zero)
    equations = rank_equations(dict(enumerate(blocks)), ranks, ring, identity)
    if len(equations) > 80:
        p0, q0 = s.symbols("n0_0 n1_0")
        if (min(source) != 0 or min(target) != 1 or source.count(0) != 1
                or target.count(1) != 1 or q0 not in equations and -q0 not in equations):
            return None
        # With q0 zero, a nonzero determinant forces p0 nonzero. Column zero
        # can be rescaled freely because its w coefficient vanishes.
        normalization = {p0: s.S.One, q0: s.S.Zero}
        equations = {f for term in equations if (f := term.xreplace(normalization))}
        variables = [z for z in variables if z not in normalization]
        if len(equations) > 80:
            return None
        blocks = tuple({key: f for key, term in block.items()
                        if (f := term.xreplace(normalization))} for block in blocks)
        determinant = [f.xreplace(normalization) for f in determinant]
        directions = tuple(tuple((k, c, l, r, f.xreplace(normalization)) for k, c, l, r, f in direction)
                           for direction in directions)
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
        return "quintic ideal"
    if any(rank and next(block_minors(block, rank, ring, reduce), None) is None
           for block, rank in zip(blocks, ranks)):
        return "quintic ideal"
    if not nonzero_extension_pairings(blocks, ranks, directions, columns, rows, ring, reduce):
        return "quintic first pairing"
    if independent_extension_pair(blocks, ranks, directions, columns, rows, ring, reduce) is False:
        return "quintic dependent extensions"
    if (not second_support_possible(blocks, ranks, variations, columns, rows, ring, reduce)
            or second_pairings_possible(blocks, ranks, variations, columns, rows, ring, reduce) is False):
        return "quintic second rigidity"
    return "survives full ideal"



def middle_quintic_obstruction(source, target, ranks, normal, chart, ideal):
    case = ((0, 1, 1, 2, 3), (1, 2, 2, 3, 4), (1, 4, 5, 5, 3, 0), (0, 0, 0))
    if (source, target, ranks, chart) != case:
        return False
    assert normal == s.SparseMatrix(5, 5, {(0, 1): 1, (1, 3): 1, (3, 4): 1})
    a, b, c, d, e, f, g, h, l, m, q0 = s.symbols(
        "n0_6 n0_7 n0_11 n0_12 n1_6 n1_7 n1_11 n1_12 n1_18 n1_24 n1_0"
    )
    det_u = a*d-b*c
    mixed = a*h+d*e-b*g-c*f
    z = s.Symbol("inverse")
    variables = (z, *ideal.gens)
    inverse_u = z*det_u-1
    assert groebner([*ideal, inverse_u], variables) == groebner(
        [m*f, d, q0, g, h, l, inverse_u], variables,
    )
    inverse_mixed = z*mixed-1
    assert groebner([*ideal, det_u, inverse_mixed], variables) == groebner(
        [c*g*(l-1), c*h*(l-1), c*b, b*l, c*m, l*m, e*h-f*g, d, q0, inverse_mixed],
        variables,
    )
    u = s.diag(1, 0, 0, 1, 1)
    u[2, 1] = 1
    schur_ranks = []
    for epsilon in (0, 1):
        v = s.diag(0, 0, epsilon, 1, 0)
        v[1, 2] = 1
        schur_ranks.append(net_schur_rank((u, v, normal)))
    assert schur_ranks == [46, 48], schur_ranks
    return True



def initial_quintic_obstruction(source, target, ranks, normal, chart, ideal):
    case = ((0, 0, 1, 2, 3), (1, 1, 2, 3, 4), (1, 3, 4, 5, 4, 1), (0, 0, 0))
    if (source, target, ranks, chart) != case:
        return False
    assert normal == s.SparseMatrix(5, 5, {(0, 2): 1, (2, 3): 1, (3, 4): 1})
    a, b, c, d, e, f, g, h, l, m, n = s.symbols(
        "n0_0 n0_1 n0_5 n0_6 n1_0 n1_1 n1_5 n1_6 n1_12 n1_18 n1_24"
    )
    det_u = a*d-b*c
    mixed = a*h+d*e-b*g-c*f
    z = s.Symbol("inverse")
    variables = (z, *ideal.gens)
    inverse_u = z*det_u-1
    assert groebner([*ideal, inverse_u], variables) == groebner(
        [n*(c*f-d*e), h*(c*f-d*e), n**2, c*h-d*g, e*h-f*g, l, m-n, inverse_u],
        variables,
    )
    inverse_mixed = z*mixed-1
    assert groebner([*ideal, det_u, inverse_mixed], variables) == groebner(
        [c*g*(l-1), d*g*(l-1), c*h*(l-1), d*h*(l-1), det_u,
         c*n, d*n, l*n, n**2, e*h-f*g, m-n, inverse_mixed],
        variables,
    )
    u = s.diag(0, 0, 1, 1, 1)
    u[1, 0] = 1
    v = s.diag(0, 1, 1, 0, 0)
    v[0, 1] = 1
    assert net_schur_rank((u, v, normal)) == 48
    return True


def scalar_quintic_charts(source, target, blocks, ranks, determinant, columns, rows, arrows, normal):
    """Check the finite normalized charts of a degree-five rank stratum."""
    pairs = [
        tuple(arrow[target.index(weight+1), source.index(weight)] for arrow in arrows[:2])
        for weight in sorted(set(source)) if source.count(weight) == 1
    ]
    variables = sorted(arrows[0].free_symbols | arrows[1].free_symbols, key=str)
    ring, identity = normal_forms(groebner([], variables))
    equations = rank_equations(dict(enumerate(blocks)), ranks, ring, identity)
    degrees = sorted({a-b for a, b in product(FIRST_SOURCE, source)}
                     | {a-b for a, b in product(FIRST_TARGET, target)})
    variations = second_variations(source, target, degrees)
    for chart in product((0, 1), repeat=len(pairs)):
        subs = {}
        for choice, (p, q) in zip(chart, pairs):
            subs.update({p: s.S.One} if choice == 0 else {p: s.S.Zero, q: s.S.One})
        ideal = groebner({f.xreplace(subs) for f in equations}, [z for z in variables if z not in subs])
        ring, reduce = normal_forms(ideal)
        coefficients = [reduce(ring.from_expr(f.xreplace(subs))) for f in determinant]
        if all(not reduce(f**4) for f in coefficients):
            yield "determinant"
            continue
        entries = tuple({key: f for key, value in block.items() if (f := value.xreplace(subs))}
                        for block in blocks)
        if any(rank and next(block_minors(block, rank, ring, reduce), None) is None
               for block, rank in zip(entries, ranks)):
            yield "rank"
            continue
        directions = extension_positions(
            source, target, degrees, (*(arrow.xreplace(subs) for arrow in arrows[:2]), normal),
        )
        if (not nonzero_extension_pairings(entries, ranks, directions, columns, rows, ring, reduce)
                or independent_extension_pair(entries, ranks, directions, columns, rows, ring, reduce)
                is False):
            yield "first rigidity"
        elif (not second_support_possible(entries, ranks, variations, columns, rows, ring, reduce)
              or second_pairings_possible(entries, ranks, variations, columns, rows, ring, reduce)
              is False):
            yield "second rigidity"
        elif (middle_quintic_obstruction(source, target, ranks, normal, chart, ideal)
              or initial_quintic_obstruction(source, target, ranks, normal, chart, ideal)):
            yield "last case"
        else:
            yield "remaining"



def remove_constant_pivots(block, rank, ring):
    """Split off unit pivots over the polynomial ring."""
    entries = {key: ring.from_expr(value) for key, value in block.items()}
    while rank:
        pivot = next((key for key, value in entries.items() if value.is_ground), None)
        if pivot is None:
            break
        i, j = pivot
        unit = entries[i, j]
        column = {row: value for (row, col), value in entries.items() if col == j and row != i}
        row = {col: value for (r, col), value in entries.items() if r == i and col != j}
        entries = {key: value for key, value in entries.items() if key[0] != i and key[1] != j}
        for r, c in product(column, row):
            key = (r, c)
            value = entries.get(key, ring.zero) - (column[r]*row[c]).exquo(unit)
            if value:
                entries[key] = value
            else:
                entries.pop(key, None)
        rank -= 1
    return {key: value.as_expr() for key, value in entries.items()}, rank


def low_degree_ideal_obstruction(determinant_degree, blocks, ranks, determinant, directions):
    """Test small upper-rank minors after splitting off constant pivots."""
    variables = sorted(set().union(*(value.free_symbols for b in blocks for value in b.values())),
                       key=str)
    ring, identity = normal_forms(groebner([], variables))
    reduced = [remove_constant_pivots(block, rank, ring) for block, rank in zip(blocks, ranks)]
    equations = {
        minor.as_expr()
        for block, rank in reduced if rank < matching_bound(block)
        for minor in block_minors(block, rank+1, ring, identity)
        if sum(minor.LM) <= 3 and len(minor) <= 8
    }
    generators = sorted(equations, key=lambda f: (s.total_degree(f), len(ring.from_expr(f)), str(f)))
    if determinant_degree == 3:
        ring, reduce = normal_forms(groebner(generators[:22], variables))
    else:
        reduce = binomial_normal_forms(generators, ring, identity, complete=True)

    def power_vanishes(polynomial):
        value = reduce(ring.from_expr(polynomial))
        return not value or len(value) <= 100 and not reduce(value**2)

    if any(rank and next(block_minors(block, rank, ring, reduce), None) is None
           for block, rank in reduced):
        return "low-degree rank"
    if all(power_vanishes(f) for f in determinant):
        return "low-degree determinant"
    if not reduced_support(blocks, ranks, directions, ring, reduce):
        return "low-degree extension support"
    return None



def expanded_binomial_obstruction(blocks, ranks, determinant, directions, columns, rows):
    """Use compressed rank minors and factors forced to be nonzero."""
    variables = sorted(set().union(*(f.free_symbols for block in blocks for f in block.values())),
                       key=str)
    ring, identity = normal_forms(groebner([], variables))
    reduced = [remove_constant_pivots(block, rank, ring) for block, rank in zip(blocks, ranks)]
    equations = {
        minor.as_expr()
        for block, rank in reduced if rank < matching_bound(block)
        for minor in block_minors(block, rank+1, ring, identity)
        if len(minor) <= 2
    }
    rules = binomial_rules((ring.from_expr(f) for f in equations), ring, squarefree=True)
    base = rule_reducer(rules, ring, identity)
    reduce = binomial_normal_forms(equations, ring, base, complete=True)
    if any(rank and next(block_minors(block, rank, ring, reduce), None) is None
           for block, rank in reduced):
        return "expanded rank"

    def power_vanishes(f):
        v = reduce(ring.from_expr(f))
        return not v or len(v) <= 100 and not reduce(v**2)
    if all(power_vanishes(f) for f in determinant):
        return "expanded determinant"
    if not reduced_support(blocks, ranks, directions, ring, reduce):
        return "expanded extension support"
    coefficients = [reduce(ring.from_expr(f)) for f in determinant]
    known = ring.from_expr(s.gcd_list([f.as_expr() for f in coefficients]))
    for block, rank in reduced:
        if rank == 0:
            continue
        common = ring.zero
        for index, minor in enumerate(block_minors(block, rank, ring, reduce)):
            if index == 48:
                break
            common = common.gcd(minor)
            if common.is_ground:
                break
        else:
            if common:
                known *= common
    if known.is_ground:
        if not nonzero_extension_pairings(
            blocks, ranks, directions, columns, rows, ring, reduce, bounded=True,
        ):
            return "expanded first rigidity"
        return None
    normalized = []
    for f in equations:
        polynomial = ring.from_expr(f)
        while (factor := polynomial.gcd(known)) and not factor.is_ground:
            polynomial = polynomial.exquo(factor)
        normalized.append(polynomial)
    extra = binomial_rules(normalized, ring, squarefree=True)
    old = reduce
    reduce = rule_reducer(extra, ring, old)
    if any(rank and next(block_minors(block, rank, ring, reduce), None) is None
           for block, rank in reduced):
        return "factor localization rank"
    if all(power_vanishes(f) for f in determinant):
        return "factor localization determinant"
    if not reduced_support(blocks, ranks, directions, ring, reduce):
        return "factor localization extension support"
    if not nonzero_extension_pairings(
        blocks, ranks, directions, columns, rows, ring, reduce, bounded=True,
    ):
        return "factor localization first rigidity"
    return None



def joint_support_obstruction(blocks, ranks, determinant, normal, directions, laurent=False):
    """Use one support pattern for exact rank, determinant, and first rigidity."""
    variables = sorted(set().union(*(f.free_symbols for block in blocks for f in block.values())),
                       key=str)
    ring, identity = normal_forms(groebner([], variables))
    reduced = [remove_constant_pivots(block, rank, ring) for block, rank in zip(blocks, ranks)]
    equations = {
        minor
        for block, rank in reduced if rank < matching_bound(block)
        for minor in block_minors(block, rank+1, ring, identity)
        if len(minor) <= 8
    }
    sparse = sorted(equations, key=lambda f: (len(f), sum(f.LM), str(f)))[:200]
    binomials = [f for f in sparse if len(f) <= 2]
    base = rule_reducer(binomial_rules(binomials, ring, squarefree=True), ring, identity)
    reduce = binomial_normal_forms([f.as_expr() for f in binomials], ring, base, complete=True)
    open_polynomials = [[reduce(ring.from_expr(f)) for f in determinant]]
    for block, rank in reduced:
        if rank == 0:
            continue
        minors = list(islice(block_minors(block, rank, ring, reduce), 97))
        if len(minors) <= 96:
            open_polynomials.append(minors)

    nonzero_groups = [minimal_supports(group) for group in open_polynomials]

    @lru_cache(None)
    def coordinate_support(index, coordinate, side):
        rank = ranks[index]
        if rank == 0:
            return (0,)
        entries = {key: f for key, f in blocks[index].items() if key[side] != coordinate}
        minors = list(islice(block_minors(entries, rank, ring, reduce), 97))
        return (0,) if len(minors) > 96 else minimal_supports(minors)

    for direction in directions:
        possible = set()
        for k, c, l, r, value in direction:
            coefficient = minimal_supports([reduce(ring.from_expr(value))])
            if coefficient:
                possible.update(a | b | d for a, b, d in product(
                    coefficient, coordinate_support(k, c, 1), coordinate_support(l, r, 0),
                ))
        nonzero_groups.append(tuple(sorted(possible)))

    positions = tuple(divmod(int(str(z).split("_")[1]), 5) for z in variables)
    constraints = (*sparse, *(reduce(f) for f in sparse))
    check = None
    if laurent:
        def terms(polynomial):
            return tuple((powers, Fraction(int(coefficient.numerator), int(coefficient.denominator)))
                         for powers, coefficient in polynomial.items())

        check = torus_test(
            positions, [terms(f) for f in constraints],
            [[terms(f) for f in group] for group in open_polynomials],
            normalize=False, saturate=True,
        )
    return compatible_support(
        positions, nonzero_groups, constraints, budget=400 if laurent else 10000,
        fixed_support=check, constant_edges=tuple(normal.todok()),
    ) is False


def bounded_ideal_obstruction(blocks, ranks, determinant, directions, columns, rows, variations,
                              open_products=False, split_factors=False, graded_arrows=None, schur_products=False,
                              determinant_tangent=False):
    """Use a bounded list of ideal consequences over the rationals."""
    variables = sorted(set().union(*(f.free_symbols for block in blocks for f in block.values())),
                       key=str)
    ring, identity = normal_forms(groebner([], variables))
    compressed = [remove_constant_pivots(block, rank, ring) for block, rank in zip(blocks, ranks)]
    equations = {
        minor
        for block, rank in compressed if rank < matching_bound(block)
        for minor in block_minors(block, rank+1, ring, identity)
        if len(minor) <= 12
    }
    basis = []

    def reduce(polynomial):
        return polynomial.rem(basis) if basis else polynomial

    def add(polynomial):
        value = reduce(polynomial)
        if value and len(value) <= 40:
            basis.append(value.monic())

    def add_pair(f, g, minimum, maximum, add_remainder):
        if not any(a and b for a, b in zip(f.LM, g.LM)):
            return
        common = tuple(max(a, b) for a, b in zip(f.LM, g.LM))
        if minimum <= sum(common) <= maximum:
            add_remainder(f.mul_monom(tuple(a-b for a, b in zip(common, f.LM)))
                          - g.mul_monom(tuple(a-b for a, b in zip(common, g.LM))))

    for f in sorted(equations, key=lambda f: (sum(f.LM), len(f), str(f)))[:100]:
        add(f)

    for index in range(100):
        if index >= len(basis) or len(basis) >= 120:
            break
        f = basis[index]
        for g in basis[:index]:
            add_pair(f, g, 0, 5, add)

    if any(f.is_ground for f in basis):
        return "bounded ideal"
    coefficients = [reduce(ring.from_expr(f)) for f in determinant]
    if not any(coefficients):
        return "bounded ideal"
    families = [list(filter(None, coefficients))]
    for block, rank in compressed:
        if not rank:
            continue
        minors = list(islice(block_minors(block, rank, ring, reduce), 49))
        if not minors:
            return "bounded ideal"
        if len(minors) <= 48:
            families.append(minors)
    for index, family in enumerate(families):
        for other in families[:index]:
            if len(family)*len(other) <= 24 and all(
                not reduce(f*g) for f, g in product(family, other)
            ):
                return "bounded ideal"
    if not nonzero_extension_pairings(
        blocks, ranks, directions, columns, rows, ring, reduce, bounded=True,
    ):
        return "bounded ideal"
    class ReductionLimit(Exception):
        pass

    steps = 0

    def bounded_reduce(polynomial):
        nonlocal steps
        remainder = ring.zero
        while polynomial:
            steps += 1
            if steps > 4000 or len(polynomial) > 96:
                raise ReductionLimit
            for divisor in basis:
                powers = ring.monomial_div(polynomial.LM, divisor.LM)
                if powers is not None:
                    polynomial = polynomial - divisor.mul_term((powers, polynomial.LC))
                    break
            else:
                lead = ring.from_dict({polynomial.LM: polynomial.LC})
                polynomial = polynomial - lead
                remainder += lead
        return remainder

    try:
        if not second_support_possible(blocks, ranks, variations, columns, rows, ring, bounded_reduce):
            return "bounded second support"
        if second_pairings_possible(blocks, ranks, variations, columns, rows, ring, bounded_reduce) is False:
            return "bounded second pairings"
    except ReductionLimit:
        pass
    steps = 0
    try:
        if independent_extension_pair(blocks, ranks, directions, columns, rows, ring, bounded_reduce) is False:
            return "bounded first independence"
    except ReductionLimit:
        pass
    candidates = sorted(equations, key=lambda f: (sum(f.LM), len(f), str(f)))[100:160]
    original_size = len(basis)
    steps = 0

    def add_bounded(polynomial):
        value = bounded_reduce(polynomial)
        if value and len(value) <= 32:
            basis.append(value.monic())

    try:
        for f in candidates:
            add_bounded(f)
        for index in range(min(140, len(basis))):
            if len(basis) >= original_size + 48:
                break
            f = basis[index]
            for j, g in enumerate(basis[:index]):
                if index < original_size and j < original_size:
                    minimum_degree = 6
                else:
                    minimum_degree = 0
                add_pair(f, g, minimum_degree, 6, add_bounded)
    except ReductionLimit:
        pass

    steps = 0
    try:
        if any(all(not bounded_reduce(f) for f in group) for group in families):
            return "extended incidence basis"
        if not nonzero_extension_pairings(
            blocks, ranks, directions, columns, rows, ring, bounded_reduce, bounded=True,
        ):
            return "extended incidence basis"
    except ReductionLimit:
        pass
    def localize_at_common_factor(group):
        common = group[0]
        for f in group[1:]:
            common = common.gcd(f)
            if common.is_ground:
                return
        if common.is_ground:
            return
        for f in tuple(basis):
            quotient = f
            while not (factor := quotient.gcd(common)).is_ground:
                quotient = quotient.exquo(factor)
            if quotient != f:
                add_bounded(quotient)

    before_a1 = len(basis)
    steps = 0
    try:
        tests = list(islice(extension_evaluations(
            blocks, ranks, directions[-1], columns, rows, ring, bounded_reduce,
        ), 65))
        if len(tests) <= 64 and all(value is not None for value in tests):
            a1 = sorted(set(filter(None, tests)), key=lambda f: (len(f), str(f)))
            if not a1:
                return "a1 open condition"
            localize_at_common_factor(a1)
            for group in families:
                if len(group)*len(a1) <= 48 and all(
                    len(f)*len(g) <= 400 and not bounded_reduce(f*g)
                    for f, g in product(group, a1)
                ):
                    return "a1 open condition"
                if all(not bounded_reduce(f) for f in group):
                    return "a1 open condition"
            if all(not bounded_reduce(f) for f in a1):
                return "a1 open condition"
    except ReductionLimit:
        pass

    derivative_families = []
    for direction in directions[:-1]:
        steps = 0
        try:
            values = list(islice(extension_evaluations(
                blocks, ranks, direction, columns, rows, ring, bounded_reduce,
            ), 65))
            if len(values) > 64 or any(value is None for value in values):
                continue
            group = sorted(set(filter(None, values)), key=lambda f: (len(f), str(f)))
            if not group:
                return "first direction open conditions"
            derivative_families.append(group)
            localize_at_common_factor(group)
        except ReductionLimit:
            continue

    steps = 0
    try:
        open_families = [*families, *derivative_families]
        for index, group in enumerate(open_families):
            if all(not bounded_reduce(f) for f in group):
                return "first direction open conditions"
            if index < len(families):
                continue
            for other in open_families[:index]:
                if len(group)*len(other) <= 48 and all(
                    len(f)*len(g) <= 400 and not bounded_reduce(f*g)
                    for f, g in product(group, other)
                ):
                    return "first direction open conditions"
    except ReductionLimit:
        pass
    evaluations = compressed_extension_rows(blocks, ranks, columns, rows, ring, bounded_reduce)

    differential_families = []

    def deficient(group, required):
        result = list(islice(evaluations(group), 65))
        if len(result) > 64 or any(row is None for row in result):
            return False
        if generic_rank_test(iter(result), required, ring, compress=True) is False:
            return True
        if required > 3:
            return False
        unique = tuple(dict.fromkeys(result))
        live = tuple(i for i in range(len(group)) if any(row[i] for row in unique))
        if comb(len(unique), required)*comb(len(live), required) > 600:
            return False
        matrix = {i: {j: row[j] for j in live} for i, row in enumerate(unique)}
        determinant = minor_evaluator(matrix, ring.zero, bounded_reduce)
        minors = []
        for I, J in product(combinations(range(len(unique)), required), combinations(live, required)):
            if value := determinant(I, J):
                minors.append(value)
                if len(minors) > 48:
                    return False
        if minors:
            differential_families.append(sorted(set(minors), key=lambda f: (len(f), str(f))))
        return not minors

    for required, group in sorted(variations, key=lambda item: item[0]):
        steps = 0
        try:
            if deficient(group, required):
                return "compressed second rigidity"
        except ReductionLimit:
            continue
    steps = 0
    try:
        if deficient((directions[0], directions[3]), 2):
            return "compressed first independence"
    except ReductionLimit:
        pass
    before_differential_localization = len(basis)
    steps = 0
    try:
        for group in differential_families:
            localize_at_common_factor(group)
        combined_families = [*families, *derivative_families, *differential_families]
        for index, group in enumerate(combined_families):
            reduced_group = [value for f in group if (value := bounded_reduce(f))]
            if not reduced_group:
                return "joint differential open conditions"
            if index < len(families) + len(derivative_families):
                continue
            for other in combined_families[:index]:
                if len(reduced_group)*len(other) <= 48 and all(
                    len(f)*len(g) <= 400 and not bounded_reduce(f*g)
                    for f, g in product(reduced_group, other)
                ):
                    return "joint differential open conditions"
    except ReductionLimit:
        pass
    if len(basis) > before_differential_localization:
        steps = 0
        try:
            for index in range(before_differential_localization, len(basis)):
                f = basis[index]
                for g in basis[:index]:
                    add_pair(f, g, 0, 6, add_bounded)
        except ReductionLimit:
            pass
        for required, group in sorted(variations, key=lambda item: item[0]):
            steps = 0
            try:
                if deficient(group, required):
                    return "localized differential rank"
            except ReductionLimit:
                continue
        steps = 0
        try:
            if deficient((directions[0], directions[3]), 2):
                return "localized differential rank"
        except ReductionLimit:
            pass
    schur_open_families = []
    before_schur = len(basis)
    if graded_arrows is not None:
        source, target, normal = graded_arrows
        for required, equations in graded_endomorphism_equations(source, target, normal):
            steps = 0
            try:
                matrix = tuple(tuple(bounded_reduce(ring.from_expr(f)) for f in row)
                               for row in equations)
                if generic_rank_test(iter(matrix), required, ring, compress=True) is False:
                    return "localized graded Schur"
                rows_of_matrix = tuple(dict.fromkeys(row for row in matrix if any(row)))
                live = tuple(i for i in range(len(matrix[0])) if any(row[i] for row in rows_of_matrix))
                if required <= 4 and comb(len(rows_of_matrix), required)*comb(len(live), required) <= 420:
                    entries = {i: {j: row[j] for j in live} for i, row in enumerate(rows_of_matrix)}
                    determinant_of = minor_evaluator(entries, ring.zero, bounded_reduce)
                    if all(not determinant_of(I, J)
                           for I in combinations(range(len(rows_of_matrix)), required)
                           for J in combinations(live, required)):
                        return "localized graded Schur"
                local_groups, upper = schur_support_bounds(rows_of_matrix, ring, bounded_reduce)
                if upper < required:
                    return "graded Schur support blocks"
                if upper == required:
                    schur_open_families.extend(local_groups)
                    previous_size = len(basis)
                    for group in local_groups:
                        localize_at_common_factor(group)
                    if len(basis) > previous_size and any(
                        all(not bounded_reduce(f) for f in group)
                        for group in (*families, *derivative_families, *differential_families, *local_groups)
                    ):
                        return "graded Schur support blocks"
            except ReductionLimit:
                continue
    if len(basis) > before_schur:
        steps = 0
        try:
            for index in range(before_schur, len(basis)):
                for g in basis[:index]:
                    add_pair(basis[index], g, 0, 6, add_bounded)
            if any(all(not bounded_reduce(f) for f in group)
                   for group in (*families, *derivative_families, *differential_families)):
                return "Schur localized incidence"
            if not nonzero_extension_pairings(
                blocks, ranks, directions, columns, rows, ring, bounded_reduce, bounded=True,
            ):
                return "Schur localized incidence"
        except ReductionLimit:
            pass
        for required, group in sorted(variations, key=lambda item: item[0]):
            steps = 0
            try:
                if deficient(group, required):
                    return "Schur localized incidence"
            except ReductionLimit:
                continue
        steps = 0
        try:
            if deficient((directions[0], directions[3]), 2):
                return "Schur localized incidence"
        except ReductionLimit:
            pass
    def schur_open_product_vanishes(f, g):
        if len(f)*len(g) > 400:
            return False
        value = bounded_reduce(f*g)
        return not value or len(value) <= 20 and not bounded_reduce(value**2)

    nonzero_families = [*families, *derivative_families, *differential_families]
    for index, group in enumerate(schur_open_families if schur_products else ()):
        steps = 0
        try:
            for other in (*nonzero_families, *schur_open_families[:index]):
                if len(group)*len(other) <= 48 and all(
                    schur_open_product_vanishes(f, g) for f, g in product(group, other)
                ):
                    return "Schur joint open products"
        except ReductionLimit:
            continue
    if determinant_tangent and graded_arrows is not None:
        source, target, _ = graded_arrows
        column_blocks = {slot: k for k, slots in enumerate(columns) for slot in slots}
        row_blocks = {slot: k for k, slots in enumerate(rows) for slot in slots}
        directions_by_symbol = {
            s.Symbol(f"n{arrow}_{5*r+c}"): tuple(
                (column_blocks[5*j+c], 5*j+c, row_blocks[5*i+r], 5*i+r, value)
                for i, j, value in coefficients
            )
            for arrow, coefficients in enumerate(first_coefficients()[:2])
            for r, c in product(range(5), repeat=2) if target[r]-source[c] == ARROW_WEIGHTS[arrow]
        }
        start = len(basis)
        determinant_polynomials = [ring.from_expr(f) for f in determinant]
        for symbol in variables:
            direction = directions_by_symbol.get(symbol)
            if direction is None:
                continue
            derivatives = [f.diff(ring.from_expr(symbol)) for f in determinant_polynomials]
            if not any(derivatives):
                continue
            steps = 0
            try:
                evaluation = next(extension_evaluations(
                    blocks, ranks, direction, columns, rows, ring, bounded_reduce,
                ), ring.zero)
                if evaluation is None or evaluation:
                    continue
                for i, j in combinations(range(len(determinant_polynomials)), 2):
                    a, b = determinant_polynomials[i], determinant_polynomials[j]
                    da, db = derivatives[i], derivatives[j]
                    if len(a)*len(db) + len(b)*len(da) <= 400:
                        add_bounded(a*db - b*da)
            except ReductionLimit:
                continue
        if len(basis) > start:
            steps = 0
            try:
                if any(all(not bounded_reduce(f) for f in group)
                       for group in (*families, *derivative_families, *differential_families,
                                     *schur_open_families)):
                    return "determinant tangent obstruction"
            except ReductionLimit:
                pass
    if determinant_tangent and graded_arrows is not None:
        _, _, w_matrix = graded_arrows
        endomorphism_dimension = next(
            (required for required, _ in graded_endomorphism_equations(
                source, target, w_matrix, weight_only=0,
            )), 0,
        )
        max_rank = len(directions_by_symbol) - endomorphism_dimension
        if 0 <= max_rank <= 6 and len(directions_by_symbol) == len(variables):
            steps = 0
            position = len(basis)
            try:
                entries = list(islice(compressed_extension_rows(
                    blocks, ranks, columns, rows, ring, bounded_reduce,
                )(tuple(directions_by_symbol[z] for z in variables)), 65))
                if len(entries) <= 64 and all(row is not None for row in entries):
                    entries = tuple(dict.fromkeys(entries))
                    gradients = [tuple(f.diff(z) for z in ring.gens) for f in determinant_polynomials]
                    wedge_rows = []
                    for i, j in combinations(range(len(determinant_polynomials)), 2):
                        f, g = determinant_polynomials[i], determinant_polynomials[j]
                        row = tuple(bounded_reduce(f*dg-g*df)
                                    for df, dg in zip(gradients[i], gradients[j]))
                        if any(row):
                            wedge_rows.append(row)
                    for f in representative_augmented_minors(entries, wedge_rows, max_rank, ring, bounded_reduce):
                        add_bounded(f)
            except ReductionLimit:
                pass
            if len(basis) > position:
                steps = 0
                try:
                    if any(all(not bounded_reduce(f) for f in group)
                           for group in (*families, *derivative_families, *differential_families,
                                         *schur_open_families)):
                        return "augmented determinant tangent"
                except ReductionLimit:
                    pass
    del basis[before_a1:]

    def split_monomial(depth, units):
        nonlocal steps
        steps = 0
        if any(all(not bounded_reduce(f) for f in group) for group in families):
            return True
        if not depth:
            return False
        forced_zero = set()
        choices = Counter()
        for f in basis:
            if len(f) != 1:
                continue
            support = {i for i, power in enumerate(f.LM) if power}
            if len(support) == 1:
                forced_zero.update(support)
            elif len(support) > 1:
                choices.update(support)
        for index in forced_zero | units:
            choices.pop(index, None)
        if not choices:
            return False
        index = min(choices, key=lambda i: (-choices[i], i))
        variable = ring.gens[index]
        saved = basis[:]
        try:
            # The zero branch uses an actual linear equation, even if a power
            # of a different variable already belongs to the ideal.
            basis.insert(0, variable)
            if not split_monomial(depth-1, units):
                return False
            basis[:] = saved
            steps = 0
            for f in saved:
                power = min(term[index] for term in f)
                if power:
                    add_bounded(f.exquo(variable**power))
            return split_monomial(depth-1, units | {index})
        finally:
            basis[:] = saved

    if split_factors:
        try:
            if split_monomial(3, set()):
                return "split incidence factors"
        except ReductionLimit:
            pass
    if not open_products:
        return None
    del basis[original_size:]
    steps = 0

    def vanishing_open_product(selection):
        value = ring.one
        for factor in selection:
            if len(value)*len(factor) > 400:
                return False
            value = bounded_reduce(value*factor)
            if not value:
                return True
        return len(value) <= 20 and not bounded_reduce(value**2)

    try:
        ordered = sorted(families, key=len)
        for size in range(1, min(4, len(ordered))+1):
            for groups in combinations(ordered, size):
                if prod(map(len, groups)) <= 32 and all(
                    vanishing_open_product(selection) for selection in product(*groups)
                ):
                    return "bounded open products"
    except ReductionLimit:
        pass
    return None


def compressed_extension_rows(blocks, ranks, columns, rows, ring, reduce):
    """Transport differential columns to the compressed kernels."""
    @lru_cache(None)
    def compress(index, transpose):
        block = blocks[index]
        if transpose:
            block = {(c, r): value for (r, c), value in block.items()}
        active = list(rows[index] if transpose else columns[index])
        other = list(columns[index] if transpose else rows[index])
        lifted = {slot: {slot: ring.one} for slot in active}
        matrix = {key: ring.from_expr(f) for key, f in block.items()}
        rank = ranks[index]
        while rank:
            pivot = next((key for key, f in matrix.items() if f.is_ground), None)
            if pivot is None:
                break
            i, j = pivot
            unit = matrix[i, j]
            active.remove(j)
            other.remove(i)
            relation = {c: -matrix[i, c].exquo(unit) for c in active if (i, c) in matrix}
            for vector in lifted.values():
                coefficient = vector.pop(j, None)
                if coefficient:
                    for c, value in relation.items():
                        vector[c] = vector.get(c, ring.zero) + coefficient*value
            result = {}
            for row, col in product(other, active):
                term = matrix.get((row, col), ring.zero)
                if (row, j) in matrix and col in relation:
                    term += matrix[row, j]*relation[col]
                if term:
                    result[row, col] = term
            matrix = result
            rank -= 1
        return ({key: f.as_expr() for key, f in matrix.items()}, active, other, rank, lifted)

    def evaluation_rows(directions):
        pieces = defaultdict(dict)
        for index, direction in enumerate(directions):
            for k, c, l, r, value in direction:
                coefficient = reduce(ring.from_expr(value))
                if coefficient:
                    pieces[k, l][r, c, index] = coefficient
        for (k, l), entries in pieces.items():
            kb, kc, kr, rk, right_lift = compress(k, False)
            lb, lc, lr, rl, left_lift = compress(l, True)
            if rk == len(kc) or rl == len(lc):
                continue
            projected = defaultdict(lambda: ring.zero)
            for (r, c, index), value in entries.items():
                for (i, a), (j, b) in product(left_lift[r].items(), right_lift[c].items()):
                    projected[i, j, index] += a*value*b
            entries = {key: value for key, f in projected.items() if (value := reduce(f))}
            count = comb(len(kc), rk+1)*comb(len(kr), rk)
            count += comb(len(lc), rl+1)*comb(len(lr), rl)
            if count > 350:
                yield None
                return
            right = projected_kernel_generators(kb, kc, rk, {c for _, c, _ in entries}, ring, reduce)
            left = projected_kernel_generators(lb, lc, rl, {r for r, _, _ in entries}, ring, reduce)
            if len(left)*len(right) > 500:
                yield None
                return
            for left_vector, right_vector in product(left, right):
                terms = [(index, left_vector[r], value, right_vector[c])
                         for (r, c, index), value in entries.items()
                         if r in left_vector and c in right_vector]
                if sum(len(a)*len(b)*len(c) for _, a, b, c in terms) > 2000:
                    yield None
                    return
                values = [ring.zero for _ in directions]
                for index, a, b, c in terms:
                    values[index] += a*b*c
                values = tuple(map(reduce, values))
                if any(values):
                    yield values

    return evaluation_rows


def extension_evaluations(blocks, ranks, direction, columns, rows, ring, reduce):
    rows_of = compressed_extension_rows(blocks, ranks, columns, rows, ring, reduce)
    for row in rows_of((direction,)):
        yield None if row is None else row[0]


def graded_endomorphism_equations(source, target, normal, weight_only=None, *, arrows=None):
    """Use the normalized arrow to parametrize each weight space."""
    by_weight = defaultdict(list)
    for side, weights in enumerate((source, target)):
        for i, j in product(range(5), repeat=2):
            pair = [s.zeros(5), s.zeros(5)]
            pair[side][i, j] = 1
            by_weight[weights[i]-weights[j]].append(pair)

    def commutator(pair, arrow):
        left, right = pair
        return right*arrow - arrow*left

    if arrows is None:
        arrows = [arrow_matrix(source, target, index) for index in (0, 1)]
    for weight, endomorphisms in sorted(by_weight.items()):
        if weight_only is not None and weight != weight_only:
            continue
        constraints = s.Matrix.hstack(*(
            s.Matrix(25, 1, list(commutator(pair, normal))) for pair in endomorphisms
        ))
        vectors = constraints.nullspace()
        required = len(vectors) - int(weight == 0)
        if required <= 0:
            continue
        allowed = [tuple(sum((coefficient*pair[side] for coefficient, pair in
                              zip(vector, endomorphisms) if coefficient), s.zeros(5))
                         for side in range(2)) for vector in vectors]
        equations = []
        for arrow in arrows:
            columns = [list(commutator(pair, arrow)) for pair in allowed]
            equations.extend(row for row in zip(*columns) if any(row))
        yield required, equations


def schur_support_bounds(matrix, ring, reduce):
    """Bound the rank componentwise and collect complete maximal-minor families."""
    support = [{j for j, f in enumerate(row) if f} for row in matrix]
    remaining = set(range(len(matrix)))
    families = []
    upper = 0
    while remaining:
        first = min(remaining)
        rows = {first}
        cols = set(support[first])
        while True:
            additional = {i for i in remaining-rows if support[i] & cols}
            if not additional:
                break
            rows.update(additional)
            cols.update(set().union(*(support[i] for i in additional)))
        remaining.difference_update(rows)
        rs, cs = sorted(rows), sorted(cols)
        entries = {i: {j: matrix[i][j] for j in cs} for i in rs}
        size = matching_bound({(i, j): 1 for i in rs for j in support[i]})
        evaluate = minor_evaluator(entries, ring.zero, reduce)
        while size and size <= 6 and comb(len(rs), size)*comb(len(cs), size) <= 420:
            minors = set()
            for I, J in product(combinations(rs, size), combinations(cs, size)):
                if value := evaluate(I, J):
                    minors.add(value)
                    if len(minors) > 48:
                        break
            if minors:
                if len(minors) <= 48:
                    families.append(sorted(minors, key=lambda f: (len(f), str(f))))
                break
            size -= 1
        upper += size
    return families, upper


def representative_augmented_minors(rows, extra_rows, rank, ring, reduce):
    """Select minors of the augmented tangent matrix using an exact sample."""
    if not extra_rows or len(rows) < rank:
        return
    width = len(extra_rows[0])
    if not rank:
        yield from (value for row in extra_rows for value in row if value)
        return
    point = tuple(range(2, 2+len(ring.gens)))
    values = s.Matrix([
        [sum((coefficient*prod(z**power for z, power in zip(point, exponents))
              for exponents, coefficient in f.items()), s.QQ.zero) for f in row]
        for row in rows
    ])
    row_indices = values.T.rref()[1][:rank]
    if len(row_indices) < rank:
        return
    column_indices = values[list(row_indices), :].rref()[1][:rank]
    selected = [rows[i] for i in row_indices]
    matrix = {i: dict(enumerate(row)) for i, row in enumerate((*extra_rows, *selected))}
    evaluate = minor_evaluator(matrix, ring.zero, reduce)
    row_suffix = tuple(range(len(extra_rows), len(extra_rows)+rank))
    for i, j in product(range(len(extra_rows)), range(width)):
        if j not in column_indices:
            yield evaluate((i, *row_suffix), tuple(sorted((*column_indices, j))))


def census(determinant_degree, open_products=False, split_factors=False, schur_products=False,
           determinant_tangent=False):
    statuses = Counter()
    charts = Counter()
    disconnected_charts = 0
    quintic_deferred = 0
    scalar_charts = Counter()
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
                    outcome = quintic_ideal_status(
                        source, target, entries, profile, det, directions, columns, rows, variations,
                    )
                    if outcome is None:
                        quintic_deferred += 1
                    elif outcome != "survives full ideal":
                        status = outcome
                    else:
                        result = Counter(scalar_quintic_charts(
                            source, target, entries, profile, det, columns, rows, arrows, normal,
                        ))
                        scalar_charts.update(result)
                        if not result["remaining"]:
                            status = "quintic scalar charts"
                if determinant_degree in (3, 4) and status in (
                    "remaining", "independence deferred", "second pairings deferred", "both deferred",
                ):
                    obstruction = low_degree_ideal_obstruction(
                        determinant_degree, entries, profile, det, directions,
                    )
                    if not obstruction:
                        obstruction = expanded_binomial_obstruction(entries, profile, det, directions, columns, rows)
                    if obstruction:
                        status = obstruction
                    elif joint_support_obstruction(entries, profile, det, normal, directions):
                        status = "joint support"
                    elif joint_support_obstruction(entries, profile, det, normal, directions, laurent=True):
                        status = "Laurent joint support"
                    else:
                        obstruction = bounded_ideal_obstruction(
                            entries, profile, det, directions, columns, rows, variations,
                            open_products=open_products, split_factors=split_factors,
                            graded_arrows=(source, target, normal), schur_products=schur_products,
                            determinant_tangent=determinant_tangent,
                        )
                        if obstruction:
                            status = obstruction
                        elif (source, target, ranks, profile) in (
                            NONRIGID_SCHUR_PROFILE, NON_SCHUR_COMPANION_PROFILE, MOVING_QUARTIC_PROFILE,
                            (*MOVING_QUARTIC_PROFILE[:3], (0, 4, 6, 5, 2, 1)),
                            (*MOVING_QUARTIC_PROFILE[:3], (0, 4, 6, 5, 3, 0)),
                            NON_SCHUR_QUARTIC_PROFILE, MOVING_PENCIL_QUARTIC_PROFILE,
                            MOVING_PENCIL_COMPANION_PROFILE, MOVING_CUBIC_PROFILE,
                            PARALLEL_TAIL_CUBIC_PROFILE, DOUBLE_RANK_TWO_CUBIC_PROFILE, MIXED_RANK_CUBIC_PROFILE,
                            *REVERSE_MIXED_CUBIC_PROFILES, SINGLE_RANK_CUBIC_PROFILE,
                            PROPORTIONAL_QUARTIC_PROFILE, PROPORTIONAL_COMPANION_PROFILE,
                            RANK_ONE_PENCIL_QUARTIC_PROFILE, RANK_ONE_COMPANION_PROFILE,
                            TAIL_NORMAL_FORM_QUARTIC_PROFILE, ZERO_COLUMN_QUARTIC_PROFILE,
                            HEAD_BOUNDARY_QUARTIC_PROFILE, LOWER_INCIDENCE_QUARTIC_PROFILE,
                            INDEPENDENT_ROWS_QUARTIC_PROFILE, RANK_ONE_W_QUARTIC_PROFILE,
                            TWO_QUADRATICS_QUARTIC_PROFILE, CUBIC_FACTOR_QUARTIC_PROFILE,
                            INVARIANT_LINE_QUARTIC_PROFILE, RECTANGULAR_QUARTIC_PROFILE,
                            COMPLEMENT_QUADRATIC_CUBIC_PROFILE, TWO_COLUMN_COMPLEMENT_CUBIC_PROFILE,
                            BORDERED_COMPLEMENT_CUBIC_PROFILE, FULL_W_CUBIC_PROFILE,
                            DUAL_FULL_W_CUBIC_PROFILE, JORDAN_COMPLEMENT_CUBIC_PROFILE,
                            MIDDLE_RANK_TWO_CUBIC_PROFILE, MIDDLE_RANK_TWO_COMPANION_PROFILE,
                            RANK_ONE_MIDDLE_MOVING_CUBIC_PROFILE, RANK_ONE_MIDDLE_COMPANION_CUBIC_PROFILE,
                            RANK_ONE_MIDDLE_FINAL_CUBIC_PROFILE, BOTH_BORDERED_CUBIC_PROFILE,
                            BOTH_BORDERED_COMPANION_CUBIC_PROFILE, BOTH_BORDERED_RANK_TWO_CUBIC_PROFILE,
                            BOTH_BORDERED_RANK_TWO_FINAL_CUBIC_PROFILE,
                            LAST_CUBIC_SINGULAR_SECOND_PROFILE, LAST_CUBIC_FIRST_PROFILE,
                            LAST_CUBIC_RANK_TWO_PROPORTIONAL_PROFILE, LAST_CUBIC_RANK_TWO_RANK_SEVEN_PROFILE,
                            LAST_CUBIC_RANK_TWO_RANK_EIGHT_PROFILE, LAST_CUBIC_FINAL_PROFILE,
                            QUARTIC_RANK_TWO_QUOTIENT_COMPANION_PROFILE, QUARTIC_RANK_TWO_QUOTIENT_FINAL_PROFILE,
                            QUARTIC_TWO_PENCIL_RANK_TWO_PROFILE, QUARTIC_TWO_PENCIL_RANK_ONE_PROFILE,
                            QUARTIC_THREE_BY_FOUR_RANK_ONE_PROFILE, *QUARTIC_THREE_BY_FOUR_RANK_TWO_PROFILES,
                            *QUARTIC_THREE_ROWS_TERMINAL_SCALAR_PROFILES, QUARTIC_BORDERED_TERMINAL_SCALAR_PROFILE,
                            QUARTIC_BORDERED_TERMINAL_COMPANION_PROFILE, QUARTIC_BORDERED_TERMINAL_RANK_ONE_PROFILE,
                            QUARTIC_TWO_LINEAR_TAIL_PROFILE, QUARTIC_PROPORTIONAL_TAIL_RANK_TWO_PROFILE,
                            QUARTIC_PROPORTIONAL_TAIL_INVERTIBLE_PROFILE, QUARTIC_PROPORTIONAL_TAIL_FINAL_PROFILE,
                            QUARTIC_DOUBLE_PENCIL_MINIMAL_THIRD_PROFILE, QUARTIC_DOUBLE_PENCIL_FOURTH_TWO_PROFILE, QUARTIC_DOUBLE_PENCIL_LAST_PROFILE,
                            QUARTIC_DOUBLE_PENCIL_ONE_ONE_FOURTH_THREE_PROFILE, QUARTIC_DOUBLE_PENCIL_ONE_ONE_THIRD_FOUR_PROFILE, QUARTIC_DOUBLE_PENCIL_ONE_ONE_FINAL_PROFILE,
                            QUARTIC_TWO_LINEAR_HEAD_PROFILE, QUARTIC_TWO_LINEAR_HEAD_COMPANION_PROFILE,
                            QUARTIC_TWO_LINEAR_HEAD_THIRD_ONE_FIXED_PROFILE, QUARTIC_TWO_LINEAR_HEAD_THIRD_ONE_FINAL_PROFILE, QUARTIC_TWO_LINEAR_HEAD_SECOND_TWO_PROFILE,
                            QUARTIC_TWO_LINEAR_HEAD_FINAL_A_PROFILE, QUARTIC_TWO_LINEAR_HEAD_FINAL_B_PROFILE,
                            QUARTIC_BORDERED_TWO_THIRD_THREE_PROFILE, QUARTIC_BORDERED_TWO_ZERO_HEAD_PROFILE,
                            QUARTIC_BORDERED_TWO_ONE_ONE_FINAL_A_PROFILE, QUARTIC_BORDERED_TWO_ONE_ONE_FINAL_B_PROFILE,
                            QUARTIC_BORDERED_TWO_FOURTH_ONE_PROFILE, QUARTIC_BORDERED_TWO_ZERO_D_PROFILE, QUARTIC_BORDERED_TWO_SECOND_THIRD_TWO_PROFILE, QUARTIC_BORDERED_TWO_SECOND_THREE_THIRD_TWO_PROFILE, QUARTIC_BORDERED_TWO_FINAL_PROFILE, QUARTIC_FINAL_LAYOUT_RANK_ONE_PROFILE,
                            QUARTIC_FINAL_LAYOUT_SECOND_TWO_A_PROFILE, QUARTIC_FINAL_LAYOUT_SECOND_TWO_B_PROFILE,
                            QUARTIC_FINAL_LAYOUT_RANK_THREE_FINAL_A_PROFILE, QUARTIC_FINAL_LAYOUT_RANK_THREE_FINAL_B_PROFILE,
                            QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_THREE_PROFILE, QUARTIC_FINAL_LAYOUT_RANK_TWO_FOURTH_ONE_PROFILE,
                            QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_FIVE_FOURTH_ONE_PROFILE,
                            QUARTIC_FINAL_LAYOUT_RANK_TWO_THIRD_FOUR_FOURTH_TWO_PROFILE, QUARTIC_FINAL_LAYOUT_LAST_PROFILE,
                        ):
                            status = "geometric component exclusion"
                outcomes[status] += 1
            statuses.update(outcomes)
            if any(outcomes[status] for status in (
                "remaining", "independence deferred", "second pairings deferred", "both deferred",
            )):
                live_charts[sum(ranks)] += 1
                live_layouts.add((source, target))
    return (dict(charts), dict(statuses), dict(live_charts), len(live_layouts),
            disconnected_charts, quintic_deferred, dict(scalar_charts))


def check_nonrigid_schur_example():
    entries = (
        {(1, 1): 1, (1, 2): 1, (2, 0): -1, (2, 2): 1, (3, 3): 1},
        {(2, 1): -1, (4, 4): 1},
        {(0, 0): 1, (1, 3): 1, (3, 4): 1},
    )
    net = [s.SparseMatrix(5, 5, coefficients) for coefficients in entries]
    u, v, w = s.symbols("u v w")
    assert s.expand((u*net[0] + v*net[1] + w*net[2]).det() - u**2*v*w*(u+v)) == 0
    assert net_schur_rank(net) == 49
    first = first_coefficients()
    first_net = [s.SparseMatrix(5, 5, {(i, j): c for i, j, c in group}) for group in first]
    tensor = sum((s.kronecker_product(M, N) for M, N in zip(first_net, net)), s.zeros(25))
    swapped = sum((s.kronecker_product(N, M) for M, N in zip(first_net, net)), s.zeros(25))
    source, target = (0, 0, 0, 1, 2), (0, 1, 1, 2, 3)
    source_weights = [a-b for a, b in product(FIRST_SOURCE, source)]
    target_weights = [a-b for a, b in product(FIRST_TARGET, target)]
    weights = sorted(set(source_weights) | set(target_weights))
    block_ranks = tuple(tensor.extract(
        [i for i, value in enumerate(target_weights) if value == weight],
        [j for j, value in enumerate(source_weights) if value == weight],
    ).rank() for weight in weights)
    assert block_ranks == (1, 3, 6, 6, 2, 0)
    assert tensor.rank() == 18
    second = [tuple((i, j, c) for (i, j), c in group.items()) for group in entries]
    assert second_rigidity_rank(first, DomainMatrix.from_Matrix(tensor)) == 20
    assert second_rigidity_rank(second, DomainMatrix.from_Matrix(swapped)) == 15


def check_nonrigid_schur_family():
    t, u, v, w = s.symbols("t u v w")
    source, target = (0, 0, 0, 1, 2), (0, 1, 1, 2, 3)
    net = [
        s.SparseMatrix(5, 5, {(1, 1): t, (1, 2): 1, (2, 0): -1, (2, 2): 1, (3, 3): 1}),
        s.SparseMatrix(5, 5, {(2, 1): -1, (4, 4): 1}),
        s.SparseMatrix(5, 5, {(0, 0): 1, (1, 3): 1, (3, 4): 1}),
    ]
    determinant = (u*net[0] + v*net[1] + w*net[2]).det()
    assert s.expand(determinant - u**2*v*w*(t*u + v)) == 0
    first = [s.SparseMatrix(5, 5, {(i, j): c for i, j, c in group})
             for group in first_coefficients()]
    tensor = sum((s.kronecker_product(M, N) for M, N in zip(first, net)), s.zeros(25))
    domain = s.QQ.poly_ring(t)

    def invariants(matrix):
        normal = smith_normal_form(matrix, domain=domain)
        return [normal[i, i] for i in range(min(normal.shape)) if normal[i, i]]

    diagonal = invariants(tensor)
    assert len(diagonal) == 18 and all(f.is_number for f in diagonal)
    values = {s.Symbol(f"n{a}_{5*i+j}"): value for a, matrix in enumerate(net[:2])
              for (i, j), value in matrix.todok().items()}
    nonconstant = []
    for required, equations in graded_endomorphism_equations(source, target, net[2]):
        matrix = s.Matrix(equations)
        diagonal = invariants(matrix.xreplace({z: values.get(z, 0) for z in matrix.free_symbols}))
        assert len(diagonal) == required
        nonconstant.extend(s.Poly(f, t).monic().as_expr() for f in diagonal if not f.is_number)
    assert nonconstant == [t]


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--open-products", action="store_true",
                        help="also test bounded products and squares of open conditions")
    parser.add_argument("--split-factors", action="store_true",
                        help="also test three levels of incidence monomial factor branches")
    parser.add_argument("--schur-products", action="store_true",
                        help="also test products and squares involving Schur open conditions")
    parser.add_argument("--determinant-tangent", action="store_true",
                        help="also test determinant variations of coordinate tangent directions")
    args = parser.parse_args()
    check_nonrigid_schur_example()
    check_nonrigid_schur_family()
    expected = {
        3: ({2: 27, 3: 29, 4: 7}, {
            "Laurent joint support": 1,
            "Schur localized incidence": 2,
            "a1 open condition": 4,
            "bounded ideal": 5,
            "cofactor pairings": 7,
            "compressed second rigidity": 2,
            "determinant": 20,
            "disconnected support": 100,
            "extension support": 45,
            "factor localization determinant": 1,
            "factor localization extension support": 5,
            "factor localization first rigidity": 1,
            "factor localization rank": 1,
            "first direction open conditions": 14,
            "graded Schur support blocks": 4,
            "incidence support": 24,
            "joint differential open conditions": 1,
            "joint support": 1,
            "localized graded Schur": 8,
            "low-degree determinant": 1,
            "low-degree extension support": 10,
            "low-degree rank": 7,
            "lower rank": 10,
            "reduced extension support": 13,
            "geometric component exclusion": 28,
            "second support": 8,
        }, {}, 0, 23, 0, {}),
        4: ({1: 26, 2: 48, 3: 30, 4: 5}, {
            "Laurent joint support": 8,
            "Schur localized incidence": 4,
            "a1 open condition": 8,
            "bounded first independence": 1,
            "bounded ideal": 8,
            "cofactor pairings": 17,
            "compressed first independence": 1,
            "compressed second rigidity": 3,
            "determinant": 111,
            "disconnected support": 986,
            "extended incidence basis": 3,
            "extension support": 131,
            "factor localization determinant": 5,
            "factor localization extension support": 6,
            "factor localization first rigidity": 2,
            "first direction open conditions": 10,
            "geometric component exclusion": 71,
            "graded Schur support blocks": 4,
            "incidence support": 85,
            "joint differential open conditions": 3,
            "joint support": 20,
            "localized differential rank": 1,
            "localized graded Schur": 1,
            "low-degree determinant": 28,
            "low-degree rank": 11,
            "lower rank": 2,
            "reduced extension support": 15,
            "second pairings": 1,
            "second support": 14,
        }, {}, 0, 71, 0, {}),
        5: ({0: 8, 1: 22, 2: 22, 3: 9, 4: 1}, {
            "cofactor pairings": 1, "determinant": 28,
            "disconnected support": 439, "quintic dependent extensions": 1,
            "quintic first pairing": 6, "quintic ideal": 6,
            "quintic scalar charts": 6, "reduced extension support": 1,
        }, {}, 0, 53, 0, {'first rigidity': 21, 'determinant': 23, 'last case': 2, 'rank': 2}),
    }
    for determinant_degree, reference in sorted(expected.items()):
        result = census(determinant_degree, open_products=args.open_products,
                        split_factors=args.split_factors, schur_products=args.schur_products,
                        determinant_tangent=args.determinant_tangent)
        assert result == reference, (determinant_degree, result)
        print(determinant_degree, result, flush=True)


if __name__ == "__main__":
    main()
