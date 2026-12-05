#!/usr/bin/env python3
"""Exact certificate for the two mixed determinant branches of types 5 and 7."""

from itertools import combinations

import sympy as s

from check_linear_kernel_extensions import JORDAN_Q, K, U, V, W, jordan_lift
from check_paired_linear_kernels import contract

CHAINS = (
    ((0, 2), (0, 1), (1, 2)),
    ((0, 2), (0, 1), (1, 1), (1, 1)),
    ((0, 3), (0, 1), (1, 1)),
    ((0, 2), (0, 2), (1, 1)),
)
EXPECTED = ((21, 44), (61, 232), (19, 44), (20, 44))


def chain_offsets(chain):
    side, length = chain
    return tuple((-1)**side * 2 * j for j in range(length))


def weight_patterns(chains, h):
    """Generate all connected placements by adding an adjacent chain."""
    differences = {}
    for i, target in enumerate(chains):
        for j, source in enumerate(chains):
            degree = h - 2 if target[0] == 0 and source[0] == 1 else h
            differences[i, j] = {
                degree + weight_source - weight_target
                for weight_source in chain_offsets(source)
                for weight_target in chain_offsets(target)
            }
    placements = {(0,) + (None,) * (len(chains) - 1)}
    for _ in range(len(chains) - 1):
        extended = set()
        for placement in placements:
            for j, shift in enumerate(placement):
                if shift is None:
                    continue
                for i, target_shift in enumerate(placement):
                    if target_shift is not None:
                        continue
                    shifts = differences[i, j] | {-value for value in differences[j, i]}
                    for value in shifts:
                        extended.add(placement[:i] + (shift + value,) + placement[i + 1:])
        placements = extended
    return sorted(placements)


def jordan_block(length):
    return s.Matrix(length, length, lambda i, j: int(j == i + 1))


def lift_matrices(chains, h, placement):
    weights = tuple(shift + offset for chain, shift in zip(chains, placement)
                    for offset in chain_offsets(chain))
    B, C = (s.diag(*(jordan_block(length) for block_side, length in chains if block_side == side))
            for side in (0, 1))
    m, n = B.rows, C.rows
    variables = s.numbered_symbols('x')

    def homogeneous(rows, cols, degree):
        return s.Matrix(len(rows), len(cols), lambda i, j:
                        next(variables) if weights[rows[i]] - weights[cols[j]] == degree else 0)

    first, second = range(m), range(m, 5)
    H = homogeneous(first, first, h)
    P = homogeneous(first, second, h - 2)
    Q = homogeneous(second, first, h)
    X = homogeneous(second, second, h)
    F = homogeneous(second, second, h)
    assert X*C == C*X and F*C == s.zeros(n)
    target_lift = H.row_join(P).col_join((C*Q).row_join(X + F))
    source_lift = H.row_join(P*C).col_join(Q.row_join(X))
    Nv, Nw = s.diag(s.eye(m), C), s.diag(B, s.eye(n))
    Nu = target_lift*Nw - Nw*source_lift
    return (B, C, weights), (Nu, Nv, Nw), (target_lift, source_lift)


def residual_matrix(coefficients, source_lift, h):
    Nu, Nv, Nw = coefficients
    inverse = (Nv + Nw).inv()
    a, v, b = (inverse*coefficient for coefficient in coefficients)
    kernel = s.Matrix.hstack(*b.nullspace())
    assert kernel.cols == 2
    x = kernel.row_join(source_lift*kernel)
    y = s.zeros(5, 2).row_join(kernel)
    gluing = a*v*x + v*v*y if h == 1 else v*v*x + a*a*y
    return a, (a*b - b*a).row_join(gluing)


def nonzero_minors(matrix, size):
    for rows in combinations(range(matrix.rows), size):
        selected = matrix[list(rows), :]
        if any(selected.row(i).is_zero_matrix for i in range(size)):
            continue
        for cols in combinations(range(matrix.cols), size):
            square = selected[:, list(cols)]
            if any(square.col(i).is_zero_matrix for i in range(size)):
                continue
            determinant = s.expand(square.det())
            if determinant:
                yield determinant


def forced_endomorphism(blocks, a, ideal):
    B, C, weights = blocks
    positions = [(i, j) for i in range(5) for j in range(5)
                 if (i < B.rows) == (j < B.rows) and (i, j) != (0, 0)]
    pencil = s.diag(B, C)
    standard = s.eye(5)
    for degree in sorted({weights[i] - weights[j] for i, j in positions}):
        units = [standard[:, i]*standard[j, :] for i, j in positions
                 if weights[i] - weights[j] == degree]
        constant = s.Matrix.hstack(*(s.Matrix(list(Z*pencil - pencil*Z)) for Z in units))
        basis = constant.nullspace()
        if not basis:
            continue
        equations = s.Matrix.hstack(*(s.Matrix(list(Z*a - a*Z)) for Z in units))
        equations = equations*s.Matrix.hstack(*basis)
        rows = {
            tuple(ideal.reduce(s.expand(value))[1] for value in row)
            for row in equations.tolist()
        }
        rows.discard((0,) * len(basis))
        if all(ideal.reduce(s.expand(s.Matrix(minor).det()))[1] == 0
               for minor in combinations(sorted(rows, key=str), len(basis))):
            return True
    return False


def check_pattern(chains, h, placement, check_contraction):
    blocks, coefficients, (target_lift, source_lift) = lift_matrices(chains, h, placement)
    Nu, Nv, Nw = coefficients
    a, residual = residual_matrix(coefficients, source_lift, h)
    if check_contraction:
        # Independently compare with the original contraction at an exact point.
        values = dict(zip(sorted(Nu.free_symbols | source_lift.free_symbols, key=str),
                          range(1, 30)))
        N = (U*Nu + V*Nv + W*Nw).subs(values)
        f, g = (U*V, V**2) if h == 1 else (V**2, U**2)
        M = K.row_join(jordan_lift(f, g)).col_join(s.zeros(2, 3).row_join(JORDAN_Q))
        assert contract(M, N).rank() == 16 + residual.subs(values).rank()
    equations = list(target_lift*Nu - Nu*source_lift)
    equations.extend(nonzero_minors(residual, 3))
    variables = sorted(target_lift.free_symbols | source_lift.free_symbols, key=str)
    ideal = s.groebner(equations, *variables, domain=s.QQ)
    assert forced_endomorphism(blocks, a, ideal), (chains, h, placement)


def main():
    for chains, expected in zip(CHAINS, EXPECTED):
        counts = []
        for h in (1, 4):
            patterns = weight_patterns(chains, h)
            for index, placement in enumerate(patterns):
                check_pattern(chains, h, placement, check_contraction=index == 0)
            counts.append(len(patterns))
        assert tuple(counts) == expected
        print(f'Jordan chains {chains}: ruled out {counts[0]} + {counts[1]} weight patterns',
              flush=True)


if __name__ == '__main__':
    main()
