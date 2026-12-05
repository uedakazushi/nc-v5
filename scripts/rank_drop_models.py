"""Exact weighted models for M_drop completions with nonzero determinant.

The 250 Jordan inputs and the finite joint-weight starts are presentations,
not isomorphism classes.  All generic ranks are over rational function
fields.  The main certificate is check_rank_drop_nonsingular.py; this
module contains shared construction and linear-algebra routines only.
"""
from itertools import product, combinations

import sympy as s
from sympy.polys.matrices import DomainMatrix


def partitions(n, bound=None):
    if n == 0:
        yield ()
        return
    bound = min(n, n if bound is None else bound)
    for first in range(bound, 0, -1):
        for rest in partitions(n-first, first):
            yield (first,)+rest


def weight_dimension_types():
    return [(2, 3), (3, 2)] + [v for length in (3, 4)
        for v in product(range(1, 6), repeat=length) if sum(v) == 5]


def _level_blocks(n):
    for positive in range(n+1):
        for plus in partitions(positive):
            for minus in partitions(n-positive):
                yield tuple((1, size) for size in plus) + tuple((-1, size) for size in minus)


def weighted_jordan_types():
    """Return dictionaries with dimensions and (level, sign, size) blocks.

Each sign has to occur globally, and at least one block has size >=2.
The sign is the eigenvalue of K on this block (A=i*K).
"""
    result = []
    for dimensions in weight_dimension_types():
        for levels in product(*[tuple(_level_blocks(n)) for n in dimensions]):
            blocks = tuple((level, sign, size) for level, entries in enumerate(levels)
                           for sign, size in entries)
            if {sign for _, sign, _ in blocks} != {-1, 1}:
                continue
            if all(size == 1 for _, _, size in blocks):
                continue
            result.append({'dimensions': dimensions, 'blocks': blocks})
    assert len(result) == 250
    return result


def matrices_for_type(case):
    """Return T,K,C; A=i*K and K=sign*(I-C)*(I+C)^(-1) by blocks.

C is in homogeneous Jordan form, with ones immediately below the diagonal.
This is a representative of exactly the same primary Jordan sizes as A.
"""
    t, k, c = s.zeros(5), s.zeros(5), s.zeros(5)
    offset = 0
    for level, sign, size in case['blocks']:
        jordan = s.zeros(size)
        for row in range(1, size):
            jordan[row, row-1] = 1
        t[offset:offset+size, offset:offset+size] = level*s.eye(size)
        c[offset:offset+size, offset:offset+size] = jordan
        k[offset:offset+size, offset:offset+size] = sign*(s.eye(size)-jordan)*(s.eye(size)+jordan).inv()
        offset += size
    assert offset == 5
    return t, k, c


def weight_one_slots(case):
    levels = [level for level, _, size in case['blocks'] for _ in range(size)]
    return tuple((row, col) for row in range(5) for col in range(5)
                 if levels[row] == levels[col]+1)


def _spanning_trees(vertex_count, edges):
    for chosen in combinations(edges, vertex_count-1):
        seen = {0}
        while True:
            enlarged = seen | {a for a, b in chosen if b in seen} | {b for a, b in chosen if a in seen}
            if enlarged == seen:
                break
            seen = enlarged
        if len(seen) == vertex_count:
            yield chosen


def bigraded_starts(case):
    """Finite possible U/i starts of the homogeneous C-Jordan blocks.

The first block starts at 0. Connectivity of the C,D block graph is a
necessary Schur condition. Each D row with target sign tau has H-weight
 tau. A spanning tree thus determines all starts from finite edge labels.
"""
    blocks = case['blocks']
    edges = tuple((p, q) for p, bp in enumerate(blocks) for q, bq in enumerate(blocks)
                  if bq[0] == bp[0]+1)
    labels = {}
    for p, q in edges:
        _, sigma, m = blocks[p]
        _, tau, n = blocks[q]
        labels[p, q] = tuple(sorted({tau+2*sigma*r-2*tau*j for r in range(m) for j in range(n)}))
    result = set()
    for tree in _spanning_trees(len(blocks), edges):
        for deltas in product(*[labels[edge] for edge in tree]):
            starts = {0: 0}
            while len(starts) < len(blocks):
                old_length = len(starts)
                for (p, q), delta in zip(tree, deltas):
                    if p in starts and q not in starts:
                        starts[q] = starts[p]+delta
                    elif q in starts and p not in starts:
                        starts[p] = starts[q]-delta
                assert len(starts) > old_length
            result.add(tuple(starts[p] for p in range(len(blocks))))
    return tuple(sorted(result))


def joint_weights(case, starts):
    return tuple(starts[b]+2*sign*r for b, (_, sign, size) in enumerate(case['blocks'])
                 for r in range(size))


def normalized_d_slots(case, starts):
    levels = [level for level, _, size in case['blocks'] for _ in range(size)]
    signs = [sign for _, sign, size in case['blocks'] for _ in range(size)]
    weights = joint_weights(case, starts)
    return tuple((row, col) for row in range(5) for col in range(5)
                 if levels[row] == levels[col]+1 and weights[row]-weights[col] == signs[row])


def vec(matrix):
    return s.Matrix(list(matrix))


def mat(vector):
    return s.Matrix(5, 5, list(vector))


def unit(row, col):
    result = s.zeros(5)
    result[row, col] = 1
    return result


def comm(left, right):
    return left*right-right*left


def generic_rank(matrix):
    """Exact rank over the rational function field of the displayed symbols."""
    return DomainMatrix.from_Matrix(matrix.applyfunc(s.cancel)).rank()


def centralizer_basis(k):
    equations = s.Matrix.hstack(*(vec(comm(unit(row, col), k))
                                  for row in range(5) for col in range(5)))
    return [mat(vector) for vector in equations.nullspace()]


def common_end_dimension(k, b, centralizer=None):
    centralizer = centralizer_basis(k) if centralizer is None else centralizer
    equations = s.Matrix.hstack(*(vec(comm(c, b)) for c in centralizer))
    return len(centralizer)-generic_rank(equations)


def inspect_one_level(case):
    """Inspect the whole affine space B=ad_K(S), with S of T-weight one.

    A generic End dimension greater than one excludes every specialization.
    The auxiliary second linear Ga equation is automatic for Y=-S*K.
    """
    _, k, _ = matrices_for_type(case)
    elementary = [unit(*slot) for slot in weight_one_slots(case)]
    images = [comm(a, k) for a in elementary]
    for a, b in zip(elementary, images):
        assert comm(-a*k, k)+b*k == s.zeros(5)
    image_vectors = s.Matrix.hstack(*(vec(b) for b in images))
    basis = [images[j] for j in image_vectors.rref()[1]]
    parameters = s.symbols(f'b0:{len(basis)}')
    b = sum((parameter*image for parameter, image in zip(parameters, basis)), s.zeros(5))
    end_dimension = common_end_dimension(k, b)
    b_rank = generic_rank(b)
    bottom = {sign for level, sign, _ in case['blocks'] if level == 0}
    top = {sign for level, sign, _ in case['blocks']
           if level == len(case['dimensions'])-1}
    endpoint_overlap = bool(bottom & top)
    if endpoint_overlap:
        assert end_dimension >= 2
    return {'dimensions': case['dimensions'], 'blocks': case['blocks'],
            'b_dimension': len(basis), 'b_generic_rank': b_rank,
            'generic_end_dimension': end_dimension,
            'endpoint_overlap': endpoint_overlap}


def linear_s_basis(case, starts):
    """Solve the joint-weight linear Ga equation, preserving the stated order."""
    t, k, c = matrices_for_type(case)
    weights = joint_weights(case, starts)
    slots = [slot for slot in weight_one_slots(case)
             if abs(weights[slot[0]]-weights[slot[1]]) == 1]
    elementary = [unit(*slot) for slot in slots]
    equations = []
    for matrix, (row, col) in zip(elementary, slots):
        y = (weights[row]-weights[col])*matrix
        equations.append(vec(comm(y, k)+comm(matrix, k)*k))
    if not equations:
        return t, k, c, weights, []
    linear = s.Matrix.hstack(*equations)
    basis = [sum((value*matrix for value, matrix in zip(column, elementary)), s.zeros(5))
             for column in linear.nullspace()]
    return t, k, c, weights, basis


def make_joint_model(case, starts):
    """Return live SymPy data, without intermediate JSON or parameter sampling."""
    t, k, c, weights, basis = linear_s_basis(case, starts)
    parameters = s.symbols(f's0:{len(basis)}')
    S = sum((p*m for p, m in zip(parameters, basis)), s.zeros(5))
    h = s.diag(*weights)
    y = comm(h, S)
    b = comm(S, k)
    d = (s.eye(5)+c)*b
    assert comm(y, k)+b*k == s.zeros(5)
    assert comm(h, k) == k*k-s.eye(5)
    assert comm(h, b) == k*b
    assert comm(h, y) == S
    assert comm(t, S) == S
    allowed = set(normalized_d_slots(case, starts))
    assert all(s.expand(d[row, col]) == 0 for row in range(5) for col in range(5)
               if (row, col) not in allowed)
    quadratic = tuple(sorted({s.factor(p) for p in comm(S, b) if s.expand(p) != 0}, key=str))
    return {'dimensions': case['dimensions'], 'blocks': case['blocks'],
            'starts': starts, 'weights': weights, 'T': t, 'K': k, 'C': c, 'H': h,
            's_dimension': len(basis), 'S_basis': tuple(basis), 'parameters': parameters,
            'S': S, 'B': b, 'D': d, 'quadratic': quadratic}


def completion_net(k, b):
    """Original arrow basis, with the common convention A=iK and N2=iB."""
    return [s.eye(5), s.I*k, s.I*b]


def generic_rigidity_rank(first, net):
    from check_global_recognition import incidence

    phi = incidence(first, net)
    assert generic_rank(phi) == 18
    right = DomainMatrix.from_Matrix(phi).nullspace().to_Matrix().T
    left = DomainMatrix.from_Matrix(phi.T).nullspace().to_Matrix()
    assert right.shape == (25, 7) and left.shape == (7, 25)
    assert (phi*right).applyfunc(s.cancel) == s.zeros(25, 7)
    assert (left*phi).applyfunc(s.cancel) == s.zeros(7, 25)
    psi = s.Matrix.hstack(*(vec(left*s.kronecker_product(first[j], unit(a, b))*right)
                           for j in range(3) for a in range(5) for b in range(5)))
    return generic_rank(psi)
