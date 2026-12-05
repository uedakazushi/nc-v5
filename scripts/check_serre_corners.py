#!/usr/bin/env python3
"""Exact cyclic-overlap and first-Serre corner checks (2026-12-05 / v0.9).

The public bilateral_gate_ranks(R, S) returns the Schur and rigidity ranks
for each net.  The first entry varies M while holding N fixed; the second
varies N while holding M fixed.  Both pairs must be (49, 26) at AS points.
These are necessary conditions, not a general AS/noetherian certificate.

The checks compare quartic overlap subspaces with actual images of net
endomorphisms, and the two terminal plus six lower-triangular Serre corners
with their proven formulas.  The four diagonal corners are additionally
compared with quartic relation-placement distributivity defects. Classical,
Jordanian, rational basis changes, the nonquadratic boundary, and the
quadratic non-Koszul boundary are used as independent inputs.
"""
import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_classical_tensor import DIMS, flattening
from check_global_recognition import basis, incidence, relation_pair, schur_differential
from check_jordanian_completion import finite_gate_ranks
from check_serre_obstruction import boundary_point
from check_serre_recognition import Thread
from check_tensor_obstruction import matrix_rank


def _nets(first, second):
    quotient = s.Matrix.hstack(*second.T.nullspace()).T
    matrices = [first[list(range(j, 15, 3)), :] for j in range(3)]
    net = [quotient[:, 5*j:5*j+5] for j in range(3)]
    return matrices, net


def dual_opposite_pair(first, second):
    """Exchange and transpose the two nets, in the same path-order format.

For M'_j=N_j^t and N'_j=M_j^t, Phi' is the factor exchange of Phi^t.
The returned pair has the standard shapes 15x5 and 15x10.  Applying the
ordinary N-direction gate to this pair tests the original M direction.
"""
    if first.shape != (15, 5) or second.shape != (15, 10):
        raise ValueError('R and S must have shapes 15x5 and 15x10')
    matrices, net = _nets(first, second)
    reverse_first = s.Matrix(15, 5,
                            lambda row, col: net[row % 3][col, row // 3])
    reverse_quotient = s.Matrix.hstack(*(m.T for m in matrices))
    reverse_second = s.Matrix.hstack(*reverse_quotient.nullspace())
    assert reverse_first.shape == (15, 5) and reverse_second.shape == (15, 10)
    assert matrix_rank(reverse_first) == 5
    return reverse_first, reverse_second


def bilateral_gate_ranks(first, second):
    """Return first=(rank Theta_M, rank Psi_M), second=(Theta_N, Psi_N).

Here Psi_M fixes the second net, and Psi_N fixes the first net.  The
transpose construction is solely a way to reuse the rank calculation;
this function does not assume that passing either gate proves ASness.
"""
    reverse = dual_opposite_pair(first, second)
    return {'first': finite_gate_ranks(*reverse),
            'second': finite_gate_ranks(first, second)}


def _endomorphism_basis(arrows):
    columns = []
    for side in (0, 1):
        for a in range(5):
            for b in range(5):
                unit = s.zeros(5)
                unit[a, b] = 1
                values = [(unit*x if side == 0 else -x*unit) for x in arrows]
                columns.append(s.Matrix.vstack(*(s.Matrix(list(x)) for x in values)))
    theta = s.Matrix.hstack(*columns)
    return theta, s.Matrix.hstack(*theta.nullspace())


def _direct_gates(first, second):
    """Construct both differentials directly, independently of transposition."""
    matrices, net = _nets(first, second)
    phi = incidence(matrices, net)
    left, right = schur_differential(phi)
    result = {}
    for name, arrows in (('first', matrices), ('second', net)):
        theta, _ = _endomorphism_basis(arrows)
        columns = []
        for j in range(3):
            for a in range(5):
                for b in range(5):
                    unit = s.zeros(5)
                    unit[a, b] = 1
                    delta = (s.kronecker_product(unit, net[j]) if name == 'first'
                             else s.kronecker_product(matrices[j], unit))
                    columns.append(s.Matrix(list(left * delta * right)))
        result[name] = (matrix_rank(theta), matrix_rank(s.Matrix.hstack(*columns)))
    return result


def _tensor_from_pair(first, second):
    matrices, net = _nets(first, second)
    kernel = s.Matrix.hstack(*incidence(matrices, net).nullspace())
    overlap = s.kronecker_product(first, s.eye(5)) * kernel
    return {(i, j, k, l): overlap[(i*3+j)*5+k, l]
            for i in range(5) for j in range(3) for k in range(5) for l in range(7)
            if overlap[(i*3+j)*5+k, l]}


def _act(entries, axis, operator):
    result = {}
    for indices, coefficient in entries.items():
        for row in range(DIMS[axis]):
            value = operator[row, indices[axis]] * coefficient
            if value:
                target = list(indices)
                target[axis] = row
                target = tuple(target)
                result[target] = result.get(target, 0) + value
    return {key: value for key, value in result.items() if value}


def _cyclic_syzygies(entries):
    previous = [basis(flattening(entries, (i, (i+1) % 4))) for i in range(4)]
    result = {2: previous}
    for degree in (3, 4, 5):
        current = []
        for i in range(4):
            left = s.kronecker_product(previous[i], s.eye(DIMS[(i+degree-1) % 4]))
            right = s.kronecker_product(s.eye(DIMS[i]), previous[(i+1) % 4])
            kernel = left.row_join(-right).nullspace()
            intersection = (left * s.Matrix.hstack(*kernel)[:left.cols, :]
                            if kernel else s.zeros(left.rows, 0))
            current.append(basis(intersection))
        previous = current
        result[degree] = previous
    return result


def _check_quartic_images(first, second, entries, syzygies):
    matrices, net = _nets(first, second)
    dimensions = {}
    for name, arrows, axis, block, start in (
            ('first', matrices, 0, 0, 0), ('second', net, 2, 1, 3)):
        _, endomorphisms = _endomorphism_basis(arrows)
        images = []
        for column in range(endomorphisms.cols):
            operator = endomorphisms[25*block:25*(block+1), column].reshape(5, 5)
            images.append(flattening(_act(entries, axis, operator),
                                     tuple((start+j) % 4 for j in range(4))))
        image = s.Matrix.hstack(*images)
        quartic = syzygies[4][start]
        assert matrix_rank(image) == endomorphisms.cols
        assert matrix_rank(quartic.row_join(image)) == quartic.cols
        cubic_index = 1 if name == 'first' else 3
        if syzygies[3][cubic_index].cols == DIMS[(cubic_index+3) % 4]:
            assert quartic.cols == image.cols
        dimensions[name] = endomorphisms.cols
    return dimensions


def _corner(thread, a, b):
    bases = [thread.dual_basis(a, b, p) for p in range(4)]
    maps = [thread.differential(a, b, p, bases[p-1], bases[p]) for p in range(1, 4)]
    for p in range(2):
        assert maps[p+1] * maps[p] == s.zeros(maps[p+1].rows, maps[p].cols)
    ranks = [matrix_rank(matrix) for matrix in maps]
    dimensions = [len(x) for x in bases]
    cohomology = [dimensions[p] - (ranks[p-1] if p else 0)
                  - (ranks[p] if p < 3 else 0) for p in range(4)]
    return dimensions, ranks, cohomology


def _check_diagonal_distributivity(thread, syzygies):
    """Compare independent degree-four relation sums with diagonal Ext.

The quotient dimensions are calculated in the 525-dimensional tensor
space, independently of the dual Koszul differentials. On the quadratic
Frobenius locus the two first cohomology groups vanish, and Ext^2 is the
three-subspace distributivity defect.
"""
    relations = syzygies[2]
    cubic = [x.cols for x in syzygies[3]]
    quartic = [x.cols for x in syzygies[4]]
    minimal = cubic == [7, 5, 3, 5] and quartic == [1, 1, 1, 1]
    expected = [23, 83, 183, 23]
    quotients, defects = [], []
    for i in range(4):
        dimensions = [DIMS[(i+j) % 4] for j in range(4)]
        x = s.kronecker_product(relations[i],
                                s.eye(dimensions[2]*dimensions[3]))
        y = s.kronecker_product(s.eye(dimensions[0]),
                                relations[(i+1) % 4], s.eye(dimensions[3]))
        z = s.kronecker_product(s.eye(dimensions[0]*dimensions[1]),
                                relations[(i+2) % 4])
        assert x.rows == y.rows == z.rows == 525
        xy = cubic[i]*dimensions[3]
        yz = dimensions[0]*cubic[(i+1) % 4]
        xz = relations[i].cols*relations[(i+2) % 4].cols
        upper_bound = x.cols+y.cols+z.cols-xy-xz-yz+quartic[i]
        relation_sum = s.Matrix.hstack(x, y, z)
        integer_sum = DomainMatrix.from_Matrix(relation_sum).convert_to(s.QQ)\
            .clear_denoms(convert=True)[1]
        modular_rank = integer_sum.convert_to(s.GF(1000003)).rank()
        # Three-subspace inclusion-exclusion gives this upper bound over QQ.
        # Agreement with a modular lower bound certifies the exact QQ rank.
        total_rank = (modular_rank if modular_rank == upper_bound
                      else matrix_rank(relation_sum))
        defect = upper_bound-total_rank
        assert defect >= 0
        quotient = 525-total_rank
        _, _, cohomology = _corner(thread, i, i)
        # The last cokernel is the quadratic algebra's degree-four piece,
        # even when the cubic/quartic Frobenius dimensions fail.
        assert cohomology[3] == quotient
        if minimal:
            assert cohomology[:2] == [0, 0]
            assert cohomology[2] == defect
            assert quotient == expected[i]+defect
        quotients.append(quotient)
        defects.append(defect)
    return quotients, defects


def check_pair(name, first, second, expected_gates, expected_defects=None):
    gates = bilateral_gate_ranks(first, second)
    assert gates == expected_gates
    assert _direct_gates(first, second) == gates
    entries = _tensor_from_pair(first, second)
    # The fourth-arrow frame is changed independently of the input R and S.
    fourth = s.eye(7)
    fourth[0, 6] = s.Rational(3, 11)
    entries = _act(entries, 3, fourth)
    syzygies = _cyclic_syzygies(entries)
    ends = _check_quartic_images(first, second, entries, syzygies)
    cubic = [x.cols for x in syzygies[3]]
    quartic = [x.cols for x in syzygies[4]]
    thread = Thread(first, second)
    for position, key in ((0, 'first'), (3, 'second')):
        dimensions, ranks, cohomology = _corner(thread, position, position)
        theta, psi = gates[key]
        e = 50-theta
        assert dimensions == [1, 25, 50, 49]
        assert ranks == [1, 25-e, psi]
        assert cohomology == [0, e-1, 25+e-psi, 49-psi]
        assert ends[key] == e
    defects = {(1, 0): cubic[1]-5, (2, 0): 0, (3, 0): 0,
               (2, 1): cubic[2]-3, (3, 1): 0, (3, 2): cubic[3]-5}
    for (a, b), expected in defects.items():
        _, _, cohomology = _corner(thread, a, b)
        assert cohomology[:3] == [0, 0, expected]
    quotients, quartic_defects = _check_diagonal_distributivity(thread, syzygies)
    if expected_defects is not None:
        assert quartic_defects == expected_defects
        assert quartic_defects[0] == 26-gates['first'][1]
        assert quartic_defects[3] == 26-gates['second'][1]
        assert [space.cols for space in syzygies[5]] == [0, 0, 0, 0]
        # Degree-five upper-adjacent corners have injective C^0 -> C^1.
        # Only Hom vanishing is asserted here, not Ext^1 or Ext^2.
        for a in range(3):
            _, _, cohomology = _corner(thread, a, a+1)
            assert cohomology[0] == 0
    print(name + ':', 'gates', gates, 'cyclic cubic', cubic, 'quartic', quartic,
          'End dimensions', ends, flush=True)
    print('  quartic quotient dimensions', quotients,
          'distributivity defects', quartic_defects, flush=True)


def main():
    good = {'first': (49, 26), 'second': (49, 26)}
    for parameter, name in ((0, 'classical'), (1, 'Jordanian')):
        first, second, _, _ = relation_pair(parameter)
        check_pair(name, first, second, good, [0, 0, 0, 0])
    first, second, _, _ = relation_pair(1)
    g0, g1, g2 = s.eye(5), s.eye(3), s.eye(5)
    g0[0, 4] = s.Rational(2, 3)
    g1[0, 2] = s.Rational(-4, 5)
    g2[4, 1] = s.Rational(5, 7)
    check_pair('rational arrow bases', s.kronecker_product(g0, g1)*first,
               s.kronecker_product(g1, g2)*second, good, [0, 0, 0, 0])
    first, second = boundary_point()[2][:2]
    check_pair('nonquadratic boundary', first, second,
               {'first': (49, 9), 'second': (45, 20)})
    # Import only inside the executable entry point: the boundary fixture
    # itself reuses the public bilateral-gate helper from this module.
    from check_quadratic_boundary import quadratic_boundary_pair
    first, second = quadratic_boundary_pair()
    check_pair('quadratic non-Koszul boundary', first, second,
               {'first': (49, 15), 'second': (49, 20)}, [11, 0, 0, 6])
    print('Exact quartic-End subspaces, ten Serre corners, and quartic '
          'distributivity formulas verified.')
    print('After both rigidity gates, two quartic defects and six upper U1 '
          'corners remain; all higher Serre iterates are separate conditions.')


if __name__ == '__main__':
    main()
