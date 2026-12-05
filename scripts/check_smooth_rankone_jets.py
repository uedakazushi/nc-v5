#!/usr/bin/env python3
"""Check the compressed gluing map on exact cyclic Jordan examples."""

from collections import Counter
from itertools import product

import sympy as s

from check_smooth_repeated_factors import jordan_block


def check_case(sizes, labels):
    A = s.diag(*(jordan_block(i + 2, size) for i, size in enumerate(sizes)))
    r, covector = s.zeros(5, 1), s.zeros(1, 5)
    offset = 0
    for i, (size, label) in enumerate(zip(sizes, labels)):
        if label in ('R', 'D'):
            r[offset + size - 1] = 1
        if label in ('S', 'D'):
            covector[offset] = i + 4 if label == 'D' else 1
        offset += size
    inverse = A.inv()
    B = (-s.eye(5) + r * covector) * inverse
    if (A * B - B * A).rank() != 2:
        return None
    left = s.Matrix.hstack(*s.Matrix.hstack(r, A * r).T.nullspace()).T
    right = s.Matrix.hstack(*covector.nullspace())
    left_blocks = (left, left * A, left * B)
    right_blocks = (-A * right, right)
    # Each tuple specifies a Laurent basis element by its sole nonzero C entry.
    basis = [
        (1, 0, -A, 3), (0, 0, -A, 2), (0, 1, A, 1),
        (0, 0, B, 0), (0, 1, -B, -1), (2, 1, B, -2),
    ]
    columns = []
    for row, col, coefficient, power in basis:
        direct = left_blocks[row] * coefficient * right_blocks[col]
        term = A ** power
        if power == -2:
            term -= inverse * r * covector * inverse
        assert direct == left * term * right, (sizes, labels, power)
        columns.append(s.Matrix(list(direct)))
    rank = s.Matrix.hstack(*columns).rank()
    r_dimension = sum(size for size, label in zip(sizes, labels) if label != 'S')
    assert rank == (3 if r_dimension == 2 else 6), (sizes, labels, rank)
    return rank


def main():
    ranks = Counter()
    partitions = [(4, 1), (3, 2), (3, 1, 1), (2, 2, 1), (2, 1, 1, 1)]
    for sizes in partitions:
        choices = [('R', 'S') if size > 1 else ('R', 'S', 'D') for size in sizes]
        for labels in product(*choices):
            if any(sizes[i] == sizes[i + 1] and labels[i] > labels[i + 1]
                   for i in range(len(labels) - 1)):
                continue
            rank = check_case(sizes, labels)
            if rank is not None:
                ranks[rank] += 1
    print(f'Jordan examples: {sum(ranks.values())}, gluing ranks: {dict(sorted(ranks.items()))}')


if __name__ == '__main__':
    main()
