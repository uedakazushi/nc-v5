#!/usr/bin/env python3
"""Exact checks of the rank-one determinant formula and residual smoothness."""

import sympy as s

from check_linear_kernel_extensions import U, V, W


def jordan_block(value, size):
    matrix = value*s.eye(size)
    for i in range(size-1):
        matrix[i, i+1] = 1
    return matrix


def check_case(size, multiplicity):
    blocks = [(2, size, multiplicity)]
    if size < 5:
        blocks.append((3, 5-size, 0))
    A = s.diag(*(jordan_block(value, n) for value, n, _ in blocks))
    r, covector = s.zeros(5, 1), s.zeros(1, 5)
    offset = 0
    for _, n, k in blocks:
        r[offset+n-1] = 1
        if k < n:
            covector[offset+k] = 1
        offset += n
    B = (-s.eye(5)+r*covector)*A.inv()
    determinant = s.Poly((U*s.eye(5)+V*A+W*B).det(), U, V, W)
    offset = 0
    for value, n, k in blocks:
        J = A[offset:offset+n, offset:offset+n]-value*s.eye(n)
        block_vector = r[offset:offset+n, :]
        block_covector = covector[:, offset:offset+n]
        moments = [(block_covector*J**j*block_vector)[0] for j in range(n)]
        assert n-1-max((j for j, moment in enumerate(moments) if moment), default=-1) == k
        offset += n
        line = s.Poly(value*U+value**2*V-W, U, V, W)
        for _ in range(k):
            determinant = determinant.exquo(line)
        assert not determinant.rem(line).is_zero
    residual = determinant.as_expr()
    for value, n, k in blocks:
        point = {U: -value, V: 1, W: 0}
        if k == n:
            assert residual.subs(point) != 0
        else:
            assert residual.subs(point) == 0
            direction = U if n-k == 1 else W
            assert s.diff(residual, direction).subs(point) != 0


if __name__ == '__main__':
    for size in range(1, 6):
        for multiplicity in range(size + (size < 5)):
            check_case(size, multiplicity)
    print('Nineteen cyclic Jordan examples: exact line multiplicities and residual transversality verified.')
