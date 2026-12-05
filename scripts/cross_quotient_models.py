#!/usr/bin/env python3
"""Exact necessary weighted models for a torus and w*d/dv invariant net.

Necessary models: N=u(I+K)/2+vB+w(I-K)/2, dim=5.  Both signs of K
occur.  The identities used are
[T,K]=0, [T,B]=B, [H,K]=K^2-I, [H,B]=KB,
[T,S]=S, [H,S]=-S, [S,K]=B(I+K), [S,B]=B^2.
No claim of sufficiency is built into this generator.
"""
from itertools import product
from collections import Counter
import sympy as s
from rank_drop_models import (partitions, matrices_for_type, weight_one_slots,
    bigraded_starts, joint_weights, normalized_d_slots, unit, comm, vec,
    generic_rank, centralizer_basis, common_end_dimension)


def level_blocks(n):
    for positive in range(n+1):
        for plus in partitions(positive):
            for minus in partitions(n-positive):
                yield tuple((1,m) for m in plus)+tuple((-1,m) for m in minus)


def weighted_types():
    result=[]
    for length in range(2,6):
        for dimensions in product(range(1,6), repeat=length):
            if sum(dimensions)!=5:
                continue
            for levels in product(*(tuple(level_blocks(n)) for n in dimensions)):
                blocks=tuple((j,sign,m) for j,level in enumerate(levels)
                             for sign,m in level)
                if {sign for _,sign,_ in blocks}!={-1,1}:
                    continue
                result.append(dict(dimensions=dimensions,blocks=blocks))
    assert len(result)==538
    return result


def solve_linear(k,s_matrices,b_matrices):
    columns=[vec(comm(a,k)) for a in s_matrices]
    columns += [-vec(b*(s.eye(5)+k)) for b in b_matrices]
    if not columns:
        return []
    kernel=s.Matrix.hstack(*columns).nullspace()
    out=[]
    for vector in kernel:
        S=sum((x*a for x,a in zip(vector[:len(s_matrices)],s_matrices)),s.zeros(5))
        B=sum((x*b for x,b in zip(vector[len(s_matrices):],b_matrices)),s.zeros(5))
        assert comm(S,k)==B*(s.eye(5)+k)
        out.append((S,B))
    return out


def generic_b(basis):
    if not basis:
        return s.zeros(5),()
    columns=s.Matrix.hstack(*(vec(b) for _,b in basis))
    selected=columns.rref()[1]
    parameters=s.symbols(f'b0:{len(selected)}')
    b=sum((p*basis[i][1] for p,i in zip(parameters,selected)),s.zeros(5))
    return b,parameters


def inspect_t_model(case):
    _,k,_=matrices_for_type(case)
    elementary=[unit(*slot) for slot in weight_one_slots(case)]
    basis=solve_linear(k,elementary,elementary)
    b,params=generic_b(basis)
    end=common_end_dimension(k,b)
    return dict(case=case,K=k,B=b,b_dimension=len(params),generic_end=end)


def make_joint_model(case,starts):
    t,k,c=matrices_for_type(case)
    weights=joint_weights(case,starts)
    h=s.diag(*weights)
    s_matrices=[unit(*slot) for slot in weight_one_slots(case)
                if weights[slot[0]]-weights[slot[1]]==-1]
    b_matrices=[(s.eye(5)+c).inv()*unit(*slot)
                for slot in normalized_d_slots(case,starts)]
    basis=solve_linear(k,s_matrices,b_matrices)
    # Keeping S-only kernel parameters is necessary for the quadratic equation.
    params=s.symbols(f'a0:{len(basis)}')
    S=sum((p*a for p,(a,_) in zip(params,basis)),s.zeros(5))
    B=sum((p*b for p,(_,b) in zip(params,basis)),s.zeros(5))
    assert comm(t,k)==s.zeros(5) and comm(t,B)==B
    assert comm(h,k)==k*k-s.eye(5) and comm(h,B)==k*B
    assert comm(t,S)==S and comm(h,S)==-S
    quadratic=tuple(sorted({s.factor(p) for p in comm(S,B)-B*B if p!=0},key=str))
    return dict(case=case,starts=starts,K=k,C=c,T=t,H=h,parameters=params,
                S=S,B=B,quadratic=quadratic)


def joint_models():
    """Regenerate all 88 models; no stored table is an input."""
    cases=weighted_types()
    kept=[]
    for index,case in enumerate(cases):
        rec=inspect_t_model(case)
        if rec['generic_end']==1:
            kept.append((index,rec))
    assert len(kept)==64
    out=[]
    tested=0
    for index,rec in kept:
        center=centralizer_basis(rec['K'])
        for starts in bigraded_starts(rec['case']):
            tested+=1
            model=make_joint_model(rec['case'],starts)
            if common_end_dimension(model['K'],model['B'],center)==1:
                model['index']=index
                out.append(model)
    assert tested==328 and len(out)==88
    return out



# Necessary systems for the unresolved fourth first net; not an exclusion.
def residual_compositions():
    return [d for length in range(2,6) for d in product(range(1,6),repeat=length)
            if sum(d)==5]


def residual_interval_types(dimensions):
    intervals=[(a,b) for a in range(len(dimensions)) for b in range(a,len(dimensions))]
    def visit(remaining,start,chosen):
        if not any(remaining):
            # Every adjacent B block must be nonzero, or the pair splits.
            if all(any(a<=j<b for a,b in chosen) for j in range(len(dimensions)-1)):
                yield tuple(chosen)
            return
        for i in range(start,len(intervals)):
            a,b=intervals[i]
            if all(remaining[j]>0 for j in range(a,b+1)):
                new=tuple(remaining[j]-int(a<=j<=b) for j in range(len(remaining)))
                yield from visit(new,i,chosen+[intervals[i]])
    yield from visit(tuple(dimensions),0,[])


def residual_model(dimensions,intervals):
    levels=[]
    B=s.zeros(5)
    for a,b in intervals:
        offset=len(levels)
        levels.extend(range(a,b+1))
        for j in range(b-a):
            B[offset+j+1,offset+j]=1
    assert len(levels)==5
    T=s.diag(*levels)
    assert comm(T,B)==B
    elementary=[unit(i,j) for i in range(5) for j in range(5)
                if levels[i]==levels[j]+1]
    linear=s.Matrix.hstack(*(vec(comm(e,B)) for e in elementary))
    basis=[sum((a*e for a,e in zip(v,elementary)),s.zeros(5)) for v in linear.nullspace()]
    z=s.symbols(f'z0:{len(basis)}')
    Z=sum((a*e for a,e in zip(z,basis)),s.zeros(5))
    S=T*B+Z
    p_basis=[unit(i,j) for i in range(5) for j in range(5) if levels[i]==levels[j]]
    p=s.symbols(f'p0:{len(p_basis)}')
    P=sum((a*e for a,e in zip(p,p_basis)),s.zeros(5))
    equations=(comm(S,P)-B*P).applyfunc(s.expand)
    assert comm(S,B)==B*B and comm(T,S)==S and comm(T,P)==s.zeros(5)
    assert equations==(((T-s.eye(5))*B+Z)*P-P*(T*B+Z)).applyfunc(s.expand)
    return dict(dimensions=dimensions,intervals=intervals,T=T,B=B,Z=Z,S=S,P=P,
                Z_basis=tuple(basis),z_parameters=z,p_parameters=p,equations=equations)


def residual_models():
    result=[residual_model(d,iv) for d in residual_compositions() for iv in residual_interval_types(d)]
    assert len(result)==24
    assert Counter(len(m['dimensions']) for m in result)=={2:6,3:11,4:6,5:1}
    assert max(len(m['z_parameters']) for m in result)==6
    return result


def main():
    cases=weighted_types()
    print('Weighted inputs',len(cases),Counter(len(c['dimensions']) for c in cases),flush=True)
    kept=[]
    counts=Counter()
    for index,case in enumerate(cases):
        rec=inspect_t_model(case)
        counts[rec['generic_end']]+=1
        if rec['generic_end']==1:
            kept.append((index,rec))
            print('T SURVIVOR',index,case,'Bdim',rec['b_dimension'],flush=True)
    print('T generic End counts',counts,'survivors',len(kept),flush=True)
    joint_count=0
    joint_kept=[]
    for index,rec in kept:
        case=rec['case']
        centralizer=centralizer_basis(rec['K'])
        for starts in bigraded_starts(case):
            joint_count+=1
            model=make_joint_model(case,starts)
            if common_end_dimension(model['K'],model['B'],centralizer)!=1:
                continue
            joint_kept.append((index,starts))
            print('JOINT SURVIVOR',index,starts,'Sdim',len(model['parameters']),
                  'quadratic',model['quadratic'],flush=True)
    print('Joint inputs',joint_count,'survivors',len(joint_kept),flush=True)
    print('Joint survivors table',joint_kept,flush=True)


if __name__=='__main__':
    main()
