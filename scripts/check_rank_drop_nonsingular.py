#!/usr/bin/env python3
"""Exact exclusion certificate for M_drop's nonzero-determinant branch.

This entry regenerates every weighted Jordan input and joint-weight
model. Generic ranks are over rational function fields, never inferred
from parameter samples. Groebner inclusions prove the full component
cover, polynomial outer-product maps retain cone boundaries, and exact
19-minors certify every possible rank-drop boundary.

The singular-determinant branch has its separate entry
check_rank_drop_completion.py. No generated JSON is needed as input.
"""
from collections import Counter
from itertools import product
from math import prod

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_global_recognition import incidence
from check_net_geometry import rank_drop_net
from check_relation_net import Z
from rank_drop_models import (weighted_jordan_types, weight_dimension_types,
    matrices_for_type, weight_one_slots, bigraded_starts, joint_weights,
    normalized_d_slots, inspect_one_level, make_joint_model, centralizer_basis,
    common_end_dimension, completion_net, generic_rank, generic_rigidity_rank,
    vec, unit, comm)


def components(record,params):
    i=record['index']; q=record['quadratic']
    if not q: return [('whole',{})]
    a,b,c=params[:3]
    if i in (77,98):
        d=params[3]
        return [('s0=s2=0',{a:0,c:0}),('s2=s3=0',{c:0,d:0}),
                ('s0=s1=0',{a:0,b:0}),('s1=s0;s3=2s2',{b:a,d:2*c})]
    if i in (153,163):
        d=params[3]
        return [('s0=s1=0',{a:0,b:0}),('s0=s3=0',{a:0,d:0}),
                ('s2=s3=0',{c:0,d:0}),('s1=2s0;s2=2s3',{b:2*a,c:2*d})]
    if i in (81,96,151,167):
        d,e=params[3:5]
        u0,u1,v0,v1=s.symbols('u0 u1 v0 v1')
        if i==81:
            return [('s0=s1=0',{a:0,b:0}),('s0=s3=0',{a:0,d:0}),
                    ('rank-one cone',{a:u0*v0,b:u0*v1,c:u1*v1,d:u1*v0,e:-2*u1*v1})]
        if i==96:
            return [('s0=s1=0',{a:0,b:0}),('s1=s2=0',{b:0,c:0}),
                    ('rank-one cone',{a:u0*v0,b:u0*v1,c:u1*v1,d:u1*v0,e:-2*u1*v0})]
        if i==151:
            return [('s0=s4=0',{a:0,e:0}),('s3=s4=0',{d:0,e:0}),
                    ('rank-one cone',{a:u0*v0,b:-u0*v1,c:u0*v1,d:u1*v1,e:u1*v0})]
        return [('s2=s3=0',{c:0,d:0}),('s3=s4=0',{d:0,e:0}),
                ('rank-one cone',{a:-u0*v0,b:u0*v0,c:u0*v1,d:u1*v1,e:u1*v0})]
    if i in (85,89): return [('s0=0',{a:0}),('s1=s2',{b:c})]
    if i in (102,120,148,169): return [('s2=0',{c:0}),('s1=s0',{b:a})]
    if i in (109,112): return [('s0=0',{a:0}),('s1=2s2',{b:2*c})]
    if i in (198,203,240,245):
        return [('s1=0',{b:0}),('s0=s2=0',{a:0,c:0})]
    raise AssertionError((i,q))


def component_ideals(record,params):
    result=[]
    for label,subs in components(record,params):
        if label=='whole':
            return [()]
        if label!='rank-one cone':
            result.append(tuple(a-b for a,b in subs.items()))
            continue
        a,b,c,d,e=params
        i=record['index']
        if i==81: result.append((2*c+e,a*c-b*d))
        elif i==96: result.append((2*d+e,a*c-b*d))
        elif i==151: result.append((b+c,a*d-c*e))
        else: result.append((a+b,b*d-c*e))
    return result


def verify_component_cover(record,params):
    """Certify both closed-set inclusions without discarding cone boundaries.

Each cone has the full polynomial parametrization uv^t, including zero
columns and the zero matrix. For completeness, I is contained in every
component ideal, and the product of all component ideals is contained in I.
Hence V(I) is exactly the union of the displayed closed components.
"""
    polys=[s.sympify(v) for v in record['quadratic']]
    ideals=component_ideals(record,params)
    if not polys:
        assert ideals==[()]
        return
    original=s.groebner(polys,*params,order='grevlex')
    for generators in ideals:
        component=s.groebner(generators,*params,order='grevlex')
        assert all(component.reduce(p)[1]==0 for p in polys)
    for factors in product(*ideals):
        assert original.reduce(s.prod(factors))[1]==0


def check_jordan_inputs():
    cases = weighted_jordan_types()
    partition_counts = [1, 1, 2, 3, 5, 7]
    for dimensions in weight_dimension_types():
        count = sum(case['dimensions'] == dimensions for case in cases)
        formula = prod(sum(partition_counts[a]*partition_counts[n-a] for a in range(n+1))
                       for n in dimensions)
        formula -= 2*prod(partition_counts[n] for n in dimensions)
        formula -= prod(n+1 for n in dimensions)-2
        assert count == formula
        assert sum(a*b for a, b in zip(dimensions, dimensions[1:])) <= 6
    records = []
    for index, case in enumerate(cases):
        assert len(weight_one_slots(case)) <= 6
        record = inspect_one_level(case)
        record['index'] = index
        records.append(record)
        if (index+1) % 50 == 0:
            print('Exact generic centralizers:', index+1, 'of 250 inputs checked.', flush=True)
    end_counts = Counter(r['generic_end_dimension'] for r in records)
    assert end_counts == {1: 32, 2: 50, 3: 60, 4: 28, 5: 60, 6: 4, 7: 16}
    retained = [r['index'] for r in records
                if r['generic_end_dimension'] == 1 and r['b_generic_rank'] >= 2]
    assert len(retained) == 32
    assert Counter(len(cases[i]['dimensions']) for i in retained) == {2: 12, 3: 16, 4: 4}
    print('250 Jordan presentations -> 32 generic-Schur candidates; '
          '218 excluded on their whole affine parameter spaces.', flush=True)
    return cases, retained


def check_joint_models(cases, retained):
    models = []
    all_count = 0
    two_level_count = 0
    for index in retained:
        case = cases[index]
        center = centralizer_basis(matrices_for_type(case)[1])
        for starts in bigraded_starts(case):
            all_count += 1
            model = make_joint_model(case, starts)
            model['index'] = index
            assert len(normalized_d_slots(case, starts)) <= 6
            if len(case['dimensions']) == 2:
                two_level_count += 1
                # Independent normalized-D construction of the same B space.
                k, c = model['K'], model['C']
                s_images = [comm(a, k) for a in model['S_basis']]
                d_images = [(s.eye(5)+c).inv()*unit(*slot)
                            for slot in normalized_d_slots(case, starts)]
                sv = s.Matrix.hstack(*(vec(a) for a in s_images)) if s_images else s.zeros(25, 0)
                dv = s.Matrix.hstack(*(vec(a) for a in d_images)) if d_images else s.zeros(25, 0)
                assert generic_rank(sv) == generic_rank(dv) == generic_rank(sv.row_join(dv))
            end = common_end_dimension(model['K'], model['B'], center)
            b_rank = generic_rank(model['B'])
            if end == 1 and b_rank >= 2:
                model['generic_end'] = end
                model['generic_b_rank'] = b_rank
                models.append(model)
    assert all_count == 204 and two_level_count == 76
    assert len(models) == 40
    assert Counter(len(m['dimensions']) for m in models) == {2: 16, 3: 20, 4: 4}
    assert Counter(m['s_dimension'] for m in models) == {2: 16, 3: 16, 4: 4, 5: 4}
    print('204 joint-weight presentations -> 40 linear candidates '
          '(16 two-level, 24 three/four-level).', flush=True)
    return models


def check_two_levels(first, models):
    counts = Counter()
    rigidity = Counter()
    for model in models:
        assert not model['quadratic']
        net = completion_net(model['K'], model['B'])
        rank = generic_rank(incidence(first, net))
        counts[rank] += 1
        assert rank in (17, 18)
        if rank == 18:
            psi = generic_rigidity_rank(first, net)
            assert psi == 11
            rigidity[psi] += 1
    assert counts == {17: 10, 18: 6}
    assert rigidity == {11: 6}
    print('Two levels: 10 whole families have Phi<=17; '
          'the other 6 have generic Phi=18 and Psi=11.', flush=True)


def exclude_rank_nineteen(first, k, b, center, index):
    """Exact minor and closed hyperplanes, with no parameter sampling."""
    parameters = sorted(b.free_symbols, key=str)
    phi = incidence(first, completion_net(k, b))
    # Generic rational-function pivots select an explicit nonzero minor.
    columns = tuple(DomainMatrix.from_Matrix(phi).rref()[1])
    rows = tuple(DomainMatrix.from_Matrix(phi[:, columns].T).rref()[1])
    assert len(rows) == len(columns) == 19
    determinant = s.factor(phi.extract(rows, columns).det())
    assert determinant != 0
    factors = s.factor_list(determinant)[1]
    assert factors
    dimensions = []
    for factor, _ in factors:
        assert factor in parameters
        boundary_b = b.subs(factor, 0)
        end = common_end_dimension(k, boundary_b, center)
        assert end >= 2
        # A constant proper idempotent strengthens the generic-rank bound
        # to a direct polynomial certificate on every boundary point.
        name = str(factor)
        if index == 81:
            support = {'u0': (0,), 'u1': (3, 4),
                       'v0': (0,), 'v1': (0, 1)}[name]
        elif index == 96:
            support = {'u0': (0,), 'u1': (3, 4),
                       'v0': (0, 2), 'v1': (0,)}[name]
        elif index in (85, 89):
            support = (0,) if name == 's0' else (3, 4)
        else:
            assert index in (148, 153, 163, 169)
            support = (0, 1) if name == 's0' else (4,)
        projector = s.diag(*(int(j in support) for j in range(5)))
        assert projector*projector == projector
        assert 0 < len(support) < 5
        assert comm(projector, k) == s.zeros(5)
        assert comm(projector, boundary_b) == s.zeros(5)
        dimensions.append(end)
    return determinant, tuple(dimensions)


def check_higher_levels(first, models):
    component_count = 0
    end_counts = Counter()
    phi_counts = Counter()
    psi_counts = Counter()
    boundary_count = 0
    boundary_end_counts = Counter()
    for number, model in enumerate(models, 1):
        parameters = model['parameters']
        verify_component_cover(model, parameters)
        k = model['K']
        center = centralizer_basis(k)
        for label, substitutions in components(model, parameters):
            component_count += 1
            assert all(s.cancel(p.subs(substitutions, simultaneous=True)) == 0
                       for p in model['quadratic'])
            S = model['S'].subs(substitutions, simultaneous=True).applyfunc(s.cancel)
            b = model['B'].subs(substitutions, simultaneous=True).applyfunc(s.cancel)
            assert comm(S, b).applyfunc(s.cancel) == s.zeros(5)
            end = common_end_dimension(k, b, center)
            end_counts[end] += 1
            b_rank = generic_rank(b)
            if end > 1 or b_rank < 2:
                continue
            net = completion_net(k, b)
            rank = generic_rank(incidence(first, net))
            phi_counts[rank] += 1
            assert rank in (17, 18, 19)
            if rank == 18:
                psi = generic_rigidity_rank(first, net)
                assert psi < 26
                psi_counts[psi] += 1
            elif rank == 19:
                _, boundary_dimensions = exclude_rank_nineteen(first, k, b, center,
                                                               model['index'])
                boundary_count += 1
                boundary_end_counts.update(boundary_dimensions)
        if number % 4 == 0:
            print('Higher-level component covers and obstructions:', number,
                  'of 24 systems checked.', flush=True)
    assert component_count == 56
    assert end_counts == {1: 20, 3: 8, 4: 4, 5: 12, 6: 8, 7: 4}
    assert phi_counts == {17: 2, 18: 10, 19: 8}
    assert psi_counts == {16: 4, 12: 2, 9: 2, 13: 2}
    assert boundary_count == 8
    assert boundary_end_counts and min(boundary_end_counts) >= 2
    print('Higher levels: 24 systems, 56 closed irreducible components; '
          '36 whole components fail the Schur gate.', flush=True)
    print('Remaining 20 components: Phi=17 on 2, Phi=18 on 10, Phi=19 on 8.')
    print('Generic Psi ranks on the ten rank-18 components:', dict(sorted(psi_counts.items())))
    print('All eight rank-19 components: exact monomial 19-minors put every '
          'rank-drop point on a hyperplane with a constant proper commuting projector.')


def main():
    first = [rank_drop_net().diff(z) for z in Z]
    cases, retained = check_jordan_inputs()
    models = check_joint_models(cases, retained)
    check_two_levels(first, [m for m in models if len(m['dimensions']) == 2])
    check_higher_levels(first, [m for m in models if len(m['dimensions']) > 2])
    print('All exact nonzero-determinant certificates passed. '
          'No weighted model satisfies the Schur and relative-rigidity gates '
          'together with rank Phi=18. Candidate exhaustion and specialization '
          'arguments are proved in the manuscript.')


if __name__ == '__main__':
    main()
