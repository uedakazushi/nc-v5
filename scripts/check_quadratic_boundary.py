#!/usr/bin/env python3
"""A quadratic, non-Koszul 78-dimensional Frobenius example over QQ.

2026-12-05 / v0.9.

The first net is M_cyc.  The second is the transpose of the linear-syzygy
matrix of (z0^2,z0*z1,z0*z2,z1^2,z2^2).  The reconstructed tensor has full
support and passes every cyclic quadraticity condition in degrees 3--5.
Both Kronecker nets are bricks, but their relative-rigidity ranks are
15 and 20, instead of 26.  The full first inverse-Serre complex gives an
independent finite certificate that the Frobenius algebra is not Koszul.

All arithmetic is exact over QQ.  The general first-Serre routine uses
exact complex identities and modular lower bounds when they certify the
rational ranks, and otherwise performs rational row reduction.  No
numerical approximation, random input, or formal proof assistant is used.
"""
import sympy as s

from check_classical_tensor import DIMS, flattening
from check_global_recognition import basis, incidence
from check_jordanian_completion import relation_matrix
from check_net_geometry import cycle_net
from check_serre_corners import bilateral_gate_ranks, _tensor_from_pair
from check_serre_recognition import first_serre_test
from check_tensor_obstruction import matrix_rank


def quadratic_boundary_nets():
    """Return the two rational coefficient triples in matching arrow bases."""
    x, y, z = s.symbols('z0:3')
    syzygies = s.Matrix([[y, -x, 0, 0, 0],
                        [z, 0, -x, 0, 0],
                        [0, y, 0, -x, 0],
                        [0, z, -y, 0, 0],
                        [0, 0, z, 0, -x]])
    # Transposition is essential: the untransposed matrix gives a rank-18
    # pair whose reconstructed tensor loses support in the third factor.
    return cycle_net(), tuple(syzygies.T.diff(v) for v in (x, y, z))


def quadratic_boundary_pair():
    """Return deterministic R (15x5), S (15x10) in the repository path order."""
    first_net, second_net = quadratic_boundary_nets()
    first = relation_matrix(first_net)
    quotient = s.Matrix.hstack(*second_net)
    second = s.Matrix.hstack(*quotient.nullspace())
    assert first.shape == (15, 5) and second.shape == (15, 10)
    assert matrix_rank(first) == 5 and matrix_rank(second) == 10
    return first, second


def main():
    from analyze_candidate import quadratic_dimensions

    first_net, second_net = quadratic_boundary_nets()
    first, second = quadratic_boundary_pair()
    assert matrix_rank(incidence(first_net, second_net)) == 18
    entries = _tensor_from_pair(first, second)
    singles = [matrix_rank(flattening(entries, (i,))) for i in range(4)]
    relations = [basis(flattening(entries, (i, (i + 1) % 4)))
                 for i in range(4)]
    adjacent = [relation.cols for relation in relations]
    assert singles == list(DIMS) == [5, 3, 5, 7]
    assert adjacent == [5, 10, 5, 10]
    assert matrix_rank(relations[0].row_join(first)) == 5
    assert matrix_rank(relations[1].row_join(second)) == 10
    quadratic, dimensions = quadratic_dimensions(relations)
    assert quadratic
    assert dimensions == {'3': [7, 5, 3, 5],
                          '4': [1, 1, 1, 1],
                          '5': [0, 0, 0, 0]}
    gates = bilateral_gate_ranks(first, second)
    assert gates == {'first': (49, 15), 'second': (49, 20)}
    print('Rational quadratic boundary: incidence rank 18; '
          f'one-factor ranks {singles}; adjacent ranks {adjacent}.', flush=True)
    print('Cyclic quadratic quotient dimensions:', dimensions, flush=True)
    print('Bilateral (Schur, rigidity) ranks:', gates, flush=True)

    term_dimensions, ranks, cohomology = first_serre_test(first, second)
    assert term_dimensions == [179, 1608, 3230, 2898]
    assert ranks == [179, 1410, 1532]
    expected = [s.zeros(4),
                s.Matrix([[0, 0, 0, 19], [0, 0, 0, 0],
                          [0, 0, 0, 0], [0, 0, 0, 0]]),
                s.Matrix([[11, 43, 78, 101], [0, 0, 0, 22],
                          [0, 0, 0, 27], [0, 0, 0, 6]]),
                s.Matrix([[34, 113, 198, 136], [25, 83, 146, 92],
                          [30, 103, 183, 117], [7, 25, 45, 29]])]
    assert cohomology == expected
    totals = [int(sum(matrix)) for matrix in cohomology]
    assert totals == [0, 19, 288, 1366]
    print('First inverse-Serre term dimensions:', term_dimensions, flush=True)
    print('Exact first inverse-Serre ranks:', ranks, flush=True)
    print('Total Ext dimensions:', totals, flush=True)
    print('Ext^1 and Ext^2 corner dimensions:')
    print(cohomology[1])
    print(cohomology[2])
    print('The 78-dimensional Frobenius algebra is quadratic and not Koszul; '
          'the pair is not AS.  The separate exhaustive theorem and '
          'check_cycle_completion.py exclude all rigid Schur completions '
          'of M_cyc; the single-pair calculation alone does not do so.')


if __name__ == '__main__':
    main()
