#!/usr/bin/env python3
"""Exact rational chart cover, including all zero-coefficient branches.

Reproducible certificate for all three nonsingular completion branches.  Every equation f=a*x+b is replaced by
the charts a!=0, x=-b/a and the closed branch a=b=0.  Products are split
into all irreducible factors.  Thus no generic-chart boundary is dropped.
"""
import argparse
from collections import Counter
from itertools import combinations_with_replacement
import sympy as s
from sympy.polys.matrices import DomainMatrix
from cross_quotient_models import joint_models, residual_models
from rank_drop_models import (generic_rank,common_end_dimension,centralizer_basis,
                             generic_rigidity_rank,comm)
from check_global_recognition import incidence
from check_cross_quotient_completion import first_nets,VARIABLES

VERBOSE=False


def detail(*args):
    if VERBOSE:
        print(*args,flush=True)


def numerator(f):
    return s.factor(s.cancel(f).as_numer_denom()[0])


def reduced_conditions(equations,nonzero):
    eq=[]
    nz=[]
    for f in equations:
        f=numerator(f)
        if not f:
            continue
        if not f.free_symbols:
            return None
        f=s.Poly(f,*sorted(f.free_symbols,key=str)).monic().as_expr()
        if f not in eq:
            eq.append(f)
    for f in nonzero:
        f=numerator(f)
        if not f:
            return None
        if not f.free_symbols:
            continue
        for fac,_ in s.factor_list(f)[1]:
            fac=s.Poly(fac,*sorted(fac.free_symbols,key=str)).monic().as_expr()
            if fac in eq:
                return None
            if fac not in nz:
                nz.append(fac)
    return tuple(eq),tuple(nz)


def equation_cover(model,equations,nonzero=(),path=()):
    cond=reduced_conditions(equations,nonzero)
    if cond is None:
        return
    equations,nonzero=cond
    if not equations:
        yield model,nonzero,path
        return
    # Split a reducible equation first; every factor-zero branch is retained.
    for i,f in enumerate(equations):
        factors=s.factor_list(f)[1]
        if len(factors)>1:
            for fac,_ in factors:
                yield from equation_cover(model,equations[:i]+(fac,)+equations[i+1:],
                                          nonzero,path+(('factor',str(fac)),))
            return
        if factors and factors[0][1]>1:
            yield from equation_cover(model,equations[:i]+(factors[0][0],)+equations[i+1:],
                                      nonzero,path+(('radical',str(factors[0][0])),))
            return
    options=[]
    for i,f in enumerate(equations):
        for x in sorted(f.free_symbols,key=str):
            if s.degree(f,x)==1:
                a=s.diff(f,x)
                b=s.expand(f-a*x)
                options.append((bool(a.free_symbols),s.count_ops(a),s.count_ops(b),str(x),i,x,a,b))
    if not options:
        raise AssertionError(('unresolved nonlinear chart',equations,nonzero,path))
    _,_,_,_,i,x,a,b=min(options)
    others=equations[:i]+equations[i+1:]
    # The open chart is exact and has an explicit inverse (forget x).
    substitution={x:s.cancel(-b/a)}
    new=dict(model)
    for key in ('S','B'):
        new[key]=model[key].subs(substitution).applyfunc(s.cancel)
    yield from equation_cover(new,tuple(f.subs(substitution) for f in others),
        tuple(f.subs(substitution) for f in nonzero)+(a,),
        path+(('solve',str(x),str(substitution[x]),str(a)+'!=0'),))
    if a.free_symbols:
        yield from equation_cover(model,others+(a,b),nonzero,
                                  path+(('zero coefficient',str(a),str(b)),))


def minor_of_size(matrix,size):
    columns=DomainMatrix.from_Matrix(matrix).rref()[1][:size]
    assert len(columns)==size
    sub=matrix[:,columns]
    rows=DomainMatrix.from_Matrix(sub.T).rref()[1]
    assert len(rows)==size
    minor=s.factor(sub[rows,:].det(method='domain-ge'))
    assert minor!=0
    return numerator(minor),tuple(rows),tuple(columns)


def net_for(model,first_index):
    p=(s.eye(5)+model['K'])/2
    q=s.eye(5)-p
    return [p,model['B'],q] if first_index in (1,2) else [model['B'],p,q]


def analyze_chart(model,nonzero,path,first,first_index,center,stats,tag):
    # Each leaf has a nonempty open subset of affine parameter space.
    assert reduced_conditions((),nonzero) is not None
    end=common_end_dimension(model['K'],model['B'],center)
    if end>1:
        stats['End>1']+=1
        detail(tag,'EXCLUDED End',end,'path',path)
        return
    net=net_for(model,first_index)
    phi=incidence(first,net)
    rank=generic_rank(phi)
    if rank<18:
        stats['Phi<18']+=1
        detail(tag,'EXCLUDED Phi',rank,'path',path)
        return
    if rank==18:
        psi=generic_rigidity_rank(first,net)
        if psi<26:
            stats['PsiN<26']+=1
            stats['PsiN='+str(psi)]+=1
            detail(tag,'EXCLUDED Phi18 PsiN',psi,'path',path)
            return
        opposite=generic_rigidity_rank(net,first)
        if opposite<26:
            stats['PsiM<26']+=1
            detail(tag,'EXCLUDED Phi18 PsiN',psi,'PsiM',opposite,'path',path)
            return
        stats['SURVIVOR']+=1
        print(tag,'SURVIVOR BOTH RIGID','B',model['B'].tolist(),'nonzero',nonzero,'path',path,flush=True)
        return
    minor,rows,columns=minor_of_size(phi,19)
    stats['rank-drop split']+=1
    detail(tag,'SPLIT Phi',rank,'19-minor',minor,'rows',rows,'cols',columns)
    for smaller,nz,steps in equation_cover(model,(minor,),nonzero,path):
        analyze_chart(smaller,nz,steps,first,first_index,center,stats,tag)


def check_residual_rankone():
    """Compare the cyclic-block formula with the full incidence over QQ."""
    first = [first_nets()[3][2].diff(x) for x in VARIABLES]
    x = s.Symbol('x')
    checked = 0
    for c in range(1, 7):
        marked = {0, 1, s.Rational(1, c + 1)}
        values = sorted(marked | {2, 3})
        for m in range(1, 5):
            n = 5 - m
            for source_roots in combinations_with_replacement(values, m):
                for target_roots in combinations_with_replacement(values, n):
                    if not set(source_roots).isdisjoint(target_roots):
                        continue
                    source_poly = s.Poly(s.prod(x - root for root in source_roots), x)
                    target_poly = s.Poly(s.prod(x - root for root in target_roots), x)
                    P = s.diag(s.Matrix.companion(source_poly).T,
                               s.Matrix.companion(target_poly))
                    B = s.zeros(5)
                    B[m, 0] = 1
                    source_marked = set(source_roots) & marked
                    target_marked = set(target_roots) & marked
                    rank_bp = int(source_roots != (0,))
                    source_drop = rank_bp and source_marked <= {0}
                    gamma_source = m - len(source_marked) - source_drop
                    if m >= 2 and n >= 2:
                        rank_commutator = 2
                        intersection = max(0, 2 - len(target_marked))
                    else:
                        rank_commutator = 1
                        intersection = int(not target_marked)
                    gamma_target = n - len(target_marked) - intersection
                    expected = 15 + rank_commutator + rank_bp + gamma_source + gamma_target
                    actual = generic_rank(incidence(first, (P, B, (s.eye(5) - P) / c)))
                    assert actual == expected, (c, source_roots, target_roots, actual, expected)
                    checked += 1
    assert checked == 4500
    print(f"Exact rank-one incidence checks: {checked}")


def main():
    global VERBOSE
    parser=argparse.ArgumentParser()
    parser.add_argument('--first',type=int,choices=(1,2,5))
    parser.add_argument('--start',type=int,default=0)
    parser.add_argument('--stop',type=int,default=88)
    parser.add_argument('--verbose',action='store_true')
    parser.add_argument('--residual-models', action='store_true',
                        help='regenerate the weighted systems and count the remaining three- and four-level models')
    parser.add_argument('--residual-rankone-check', action='store_true',
                        help='check the rank-one formula on rational companion blocks')
    args=parser.parse_args()
    VERBOSE=args.verbose
    if args.residual_rankone_check:
        check_residual_rankone()
        return
    if args.residual_models:
        models = residual_models()
        counts = Counter(len(model['dimensions']) for model in models)
        print('Fourth first net: 24 necessary models; level counts', dict(sorted(counts.items())))
        # The manuscript excludes the two- and five-level cases and both four-level endpoints.
        remaining = [model for model in models if len(model['dimensions']) == 3
                     or model['dimensions'] in ((1, 2, 1, 1), (1, 1, 2, 1))]
        remaining_counts = Counter(len(model['dimensions']) for model in remaining)
        assert remaining_counts == {3: 11, 4: 4}
        print('Unresolved: 11 three-level and 4 interior four-level models; six charts c=1,...,6.')
        return
    models=joint_models()
    print('Regenerated 538 -> 64 -> 328 -> 88 weighted models.',flush=True)
    expected={1:(225,9,20,49,23),2:(224,11,21,49,21),5:(266,4,9,66,24)}
    for first_index in ((args.first,) if args.first is not None else (1,2,5)):
        polynomial=first_nets()[first_index][2]
        first=[polynomial.diff(z) for z in VARIABLES]
        totals=Counter()
        for number,model in enumerate(models):
            if not args.start<=number<args.stop:
                continue
            index,starts=model['index'],model['starts']
            center=centralizer_basis(model['K'])
            stats=Counter()
            for leaf,nonzero,path in equation_cover(model,model['quadratic']):
                assert (comm(leaf['S'],leaf['B'])-leaf['B']**2).applyfunc(s.cancel)==s.zeros(5)
                analyze_chart(leaf,nonzero,path,first,first_index,center,stats,(number,index,starts))
            totals.update(stats)
            detail('FINISHED',number,index,starts,stats)
        assert totals['SURVIVOR']==0 and totals['PsiM<26']==0
        if args.start==0 and args.stop==88:
            actual=tuple(totals[key] for key in ('End>1','Phi<18','PsiN<26','rank-drop split'))
            actual+=(max(int(k[5:]) for k in totals if k.startswith('PsiN=')),)
            assert actual==expected[first_index]
        print('TOTAL',first_index,dict(sorted(totals.items())),flush=True)


if __name__=='__main__':
    main()
