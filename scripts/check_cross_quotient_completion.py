#!/usr/bin/env python3
"""Exact singular-completion exclusions for all six residual crossing nets.

The main certificate uses universal block lower bounds for linear kernels
and quadratic kernels of span at most four, and constant rectangular
matrices for every quadratic-span-five row hyperplane.
The optional --invariant-table verifies the supplementary 19+10 fixed
representatives under the stronger full diagonal action and the
two-base-point brick in the general quadratic-kernel locus.  No sampling
or generic-to-special rank extrapolation is used.
"""
from itertools import combinations,product
import argparse
import sympy as s
from check_rank_drop_completion import U,V,W,VARIABLES,K,J,unit,linear_vector,derivation,linear_matrix
from check_linear_kernel_extensions import hom_equations,cross_lift,CROSS_Q
from check_serre_recognition import quotient_coordinates
from check_tensor_obstruction import matrix_rank
from check_jordanian_completion import net_schur_rank
from check_relation_net import net_gauge


ARROWS=(unit(1,2),unit(0,0),unit(1,1),unit(2,2))
QUADRICS=(U**2,U*V,V**2,U*W,V*W,W**2)


def first_nets():
    """The six remaining (1,2) first nets in their stated order."""
    pairs = [(0,U**3),(0,U**2*W),(0,U*W**2),
             (0,U*W*(W-U)),(V**2,0),(V*W,0)]
    return [(f,g,K.row_join(cross_lift(f,g)).col_join(s.zeros(2,3).row_join(CROSS_Q)))
            for f,g in pairs]


def check_stabilizers():
    diagonal=[unit(i,i) for i in range(3)]
    expected=[diagonal+[unit(0,2),unit(1,2)],
              diagonal+[unit(1,2)],diagonal+[unit(1,2)],
              [unit(1,1),unit(0,0)+unit(2,2),unit(1,2)],
              diagonal+[unit(0,2),unit(1,2)],diagonal+[unit(0,2)]]
    for number,(_,_,m) in enumerate(first_nets(),1):
        gauge=net_gauge([m.diff(z) for z in VARIABLES])
        stabilizer=s.Matrix.hstack(*gauge.nullspace())
        arrow=stabilizer[50:,:]
        proposed=s.Matrix.hstack(*(s.Matrix(list(a)) for a in expected[number-1]))
        assert matrix_rank(arrow)==proposed.cols
        assert matrix_rank(arrow.row_join(proposed))==proposed.cols
        assert stabilizer.cols==proposed.cols+1
    print('All six first-net arrow stabilizer images verified exactly.',flush=True)


def scalar_lifts(q):
    return [(s.zeros(1),s.Matrix([[derivation(q,a)[0]/q[0]]])) for a in ARROWS]


def standard_k_lifts():
    return [(a,s.trace(a)*s.eye(3)-a.T) for a in ARROWS]


def extension_model(p,q,p_lifts,q_lifts):
    gauge=[]
    for i in range(p.rows):
        for j in range(q.rows):
            e=unit(i,j,(p.rows,q.rows))
            gauge.extend((linear_vector(p*e),linear_vector(e*q)))
    gauge=s.Matrix.hstack(*gauge)
    project,_=quotient_coordinates(gauge)
    # Coordinate vectors are homogeneous monomial entries, so diagonal
    # actions remain diagonal in this selected quotient basis.
    columns=list(project.rref()[1])
    ambient=s.eye(gauge.rows)[:,columns]
    coordinate=(project*ambient).inv()*project
    representatives=[linear_matrix(ambient[:,j],(p.rows,q.cols)) for j in range(ambient.cols)]
    assert coordinate*gauge==s.zeros(coordinate.rows,gauge.cols)
    actions=[]
    for a,(xp,yp),(xq,yq) in zip(ARROWS,p_lifts,q_lifts):
        assert (derivation(p,a)-yp*p+p*xp).applyfunc(s.expand)==s.zeros(*p.shape)
        assert (derivation(q,a)-yq*q+q*xq).applyfunc(s.expand)==s.zeros(*q.shape)
        actions.append(s.Matrix.hstack(*[coordinate*linear_vector(derivation(c,a)-yp*c+c*xq)
                                       for c in representatives]))
    assert all(a==s.diag(*a.diagonal()) for a in actions[1:])
    return coordinate,representatives,actions


def invariant_lines(actions):
    weights={}
    for i in range(actions[0].rows):
        weight=tuple(a[i,i] for a in actions[1:])
        weights.setdefault(weight,[]).append(i)
    spaces=[]
    for weight,indices in weights.items():
        basis=s.eye(actions[0].cols)[:,indices]
        kernel=(actions[0]*basis).nullspace()
        if kernel:
            spaces.append((weight,[basis*k for k in kernel]))
    return spaces


def matrix_from_coordinates(coords,reps):
    return sum((coords[i]*reps[i] for i in range(len(reps))),s.zeros(*reps[0].shape))


def column(f):
    return s.Matrix([s.diff(f,z)/2 for z in VARIABLES])


def linear_candidates():
    out=[]
    block=lambda c,q:K.row_join(c).col_join(s.zeros(2,3).row_join(q))
    # Scalar quotients: invariant planes in binary quadrics.
    for ell,binary in ((U,(V**2,V*W,W**2)),(W,(U**2,U*V,V**2))):
        nil=s.Matrix(3,3,lambda i,j:
            s.Poly((W*s.diff(binary[j],V)).subs(ell,0),*VARIABLES).coeff_monomial(binary[i]))
        for pair in combinations(range(3),2):
            frame=s.eye(3)[:,pair]
            if matrix_rank(frame.row_join(nil*frame))==2:
                c=column(binary[pair[0]]).row_join(column(binary[pair[1]]))
                out.append(('scalar '+str((ell,pair)),block(c,ell*s.eye(2))))
    # Jordan quotients: invariant cyclic 2-planes under J and all four actions.
    for ell,m in ((U,W),(W,U),(W,V)):
        q=ell*s.eye(2)+m*J
        qi=VARIABLES.index(ell);mi=VARIABLES.index(m)
        q_lifts=[]
        for j,a in enumerate(ARROWS):
            if j==0:
                xq=s.zeros(2);yq=J if (ell,m)==(W,V) else s.zeros(2)
            else:
                xq=s.diag(a[mi,mi]-a[qi,qi],0)
                yq=s.diag(a[mi,mi],a[qi,qi])
            q_lifts.append((xq,yq))
        coordinate,reps,actions=extension_model(K,q,standard_k_lifts(),q_lifts)
        jt=s.Matrix.hstack(*(coordinate*linear_vector(c*J) for c in reps))
        weights=[tuple(a[i,i] for a in actions[1:]) for i in range(6)]
        assert len(set(weights))==6
        for pair in combinations(range(6),2):
            frame=s.eye(6)[:,pair]
            if matrix_rank(jt*frame)!=1:
                continue
            if all(matrix_rank(frame.row_join(a*frame))==2 for a in [jt,*actions]):
                e=next(s.eye(6)[:,i] for i in pair if jt[:,i]!=s.zeros(6,1))
                out.append(('Jordan '+str((ell,m,pair)),block(matrix_from_coordinates(e,reps),q)))
    # Split quotient: the two nonzero extension lines transform independently.
    choices=[]
    for ell,binary in ((U,(V**2,V*W,W**2)),(W,(U**2,U*V,V**2))):
        choices.append([f for f in binary if s.expand((W*s.diff(f,V)).subs(ell,0))==0])
    for f,g in product(*choices):
        out.append(('split '+str((f,g)),block(column(f).row_join(column(g)),s.diag(U,W))))
    # Both orientations of the nonsplit crossing quotient are necessary.
    for ell1,ell2 in ((U,W),(W,U)):
        q=s.Matrix([[ell1,V],[0,ell2]])
        i1,i2=VARIABLES.index(ell1),VARIABLES.index(ell2)
        q_lifts=[]
        for j,a in enumerate(ARROWS):
            if j==0:
                xq,yq=(s.zeros(2),J) if ell2==W else (-J,s.zeros(2))
            else:
                xq=s.diag(a[1,1]-a[i1,i1],0)
                yq=s.diag(a[1,1],a[i2,i2])
            q_lifts.append((xq,yq))
        _,reps,actions=extension_model(K,q,standard_k_lifts(),q_lifts)
        for weight,coordinates in invariant_lines(actions):
            assert len(coordinates)==1
            out.append(('cross '+str((ell1,ell2,weight)),block(matrix_from_coordinates(coordinates[0],reps),q)))
    assert len(out)==19
    print('Linear primitive kernel: all 19 invariant extension representatives.',flush=True)
    return out


def syzygies(kernel):
    cubes=sorted({s.expand(q*z) for q in kernel for z in VARIABLES},key=str)
    multiplication=s.Matrix([[int(q*z==c) for q in kernel for z in VARIABLES] for c in cubes])
    rows=[s.Matrix(1,len(kernel),lambda _,j:sum(v[3*j+a]*VARIABLES[a] for a in range(3)))
          for v in multiplication.nullspace()]
    return rows


def kernel_lifts(kernel,rows):
    frame=s.Matrix.hstack(*(linear_vector(r) for r in rows))
    result=[]
    for a in ARROWS:
        dk=derivation(kernel,a)
        source=s.Matrix(len(kernel),len(kernel),lambda i,j:
                        s.Poly(dk[i],*VARIABLES).coeff_monomial(kernel[j]))
        assert dk==source*kernel
        action=s.Matrix.hstack(*[frame.gauss_jordan_solve(
            linear_vector(derivation(r,a)+r*source))[0] for r in rows])
        result.append((source,action.T))
    return result


def quadratic_span_four_candidates():
    spaces={k:[] for k in range(1,6)}
    for k in spaces:
        for indices in combinations(range(6),k):
            kernel=s.Matrix([QUADRICS[i] for i in indices])
            if s.gcd_list(list(kernel))!=1:
                continue
            exponents={s.Poly(q,*VARIABLES).monoms()[0] for q in kernel}
            if all(not d or s.Poly(d,*VARIABLES).monoms()[0] in exponents
                   for q in kernel for d in (W*s.diff(q,V),)):
                spaces[k].append((indices,kernel,syzygies(kernel)))
    for k,items in spaces.items():
        print('span',k,[(indices,len(rows)) for indices,_,rows in items],flush=True)
    assert all(len(rows)<k for k in (1,2,3) for _,_,rows in spaces[k])
    fixed=[]
    for indices,kernel,rows in spaces[4]:
        if len(rows)<4:
            continue
        assert len(rows)==4
        p=s.Matrix.vstack(*rows)
        assert matrix_rank(hom_equations(p,p))==31
        p_lifts=kernel_lifts(kernel,rows)
        for ell in (U,W):
            q=s.Matrix([[ell]])
            if matrix_rank(hom_equations(q,p))<8:
                print('span4 excluded sub/quotient',indices,ell,flush=True)
                continue
            assert matrix_rank(hom_equations(p,q))==8
            _,reps,actions=extension_model(p,q,p_lifts,scalar_lifts(q))
            assert len(reps)==4
            for weight,coordinates in invariant_lines(actions):
                name='span4 '+str((indices,ell,weight))
                cs=[matrix_from_coordinates(v,reps) for v in coordinates]
                block=lambda c:p.row_join(c).col_join(s.zeros(1,4).row_join(q))
                assert len(cs)==1
                fixed.append((name,block(cs[0])))
    assert len(fixed)==10
    print('Quadratic primitive kernel of span four: all 10 extension representatives.',flush=True)
    return fixed


def rectangular_incidence(first,second):
    return sum((s.kronecker_product(first[j],second[j]) for j in range(3)),
               s.zeros(5*second[0].rows,5*second[0].cols))


def check_span_five_rectangular():
    supports=((0,1,3,4,5),(1,2,3,4,5),(0,2,3,4,5))
    expected=[[(24,23),(23,24),(20,20)],
              [(24,23),(23,24),(20,20)],
              [(24,23),(23,24),(21,20)],
              [(24,23),(23,24),(21,20)],
              [(24,23),(24,24),(20,20)],
              [(25,23),(25,24),(20,20)]]
    critical=0
    for index,(_,_,m) in enumerate(first_nets()):
        first=[m.diff(z) for z in VARIABLES]
        observed=[]
        for number,indices in enumerate(supports):
            kernel=s.Matrix([QUADRICS[i] for i in indices])
            r=s.Matrix.vstack(*syzygies(kernel))
            net=[r.diff(z) for z in VARIABLES]
            f=rectangular_incidence(first,net)
            g=rectangular_incidence(first,[x.T for x in net])
            ranks=(matrix_rank(f),matrix_rank(g))
            assert ranks==expected[index][number]
            observed.append(ranks)
            if r.rows==5:
                assert min(ranks)>=19
                continue
            assert r.rows==6
            if ranks[0]==23:
                left=s.Matrix.hstack(*f.T.nullspace()).T
                assert left.shape==(7,30)
                equations=s.Matrix.hstack(*[
                    s.Matrix(list(left*s.kronecker_product(s.eye(5),s.eye(6)[:,j])))
                    for j in range(6)])
                assert equations.shape==(35,6) and matrix_rank(equations)==6
                critical+=1
            else:
                assert ranks[0]>=24
            if ranks[1]==23:
                right=s.Matrix.hstack(*g.nullspace())
                assert right.shape==(30,7)
                equations=s.Matrix.hstack(*[
                    s.Matrix(list(s.kronecker_product(s.eye(5),s.eye(6)[:,j].T)*right))
                    for j in range(6)])
                assert equations.shape==(35,6) and matrix_rank(equations)==6
                critical+=1
            else:
                assert ranks[1]>=24
        print('First',index+1,'rectangular ranks (omit v^2, u^2, uv)',observed,flush=True)
    assert critical==10
    print('All ten critical 35x6 maps have rank 6.  Every hyperplane and '
          'every orientation has incidence rank at least 19.',flush=True)



def check_universal_block_bounds():
    def contract(a,b):
        return sum((s.kronecker_product(a.diff(z),b.diff(z)) for z in VARIABLES),
                   s.zeros(a.rows*b.rows,a.cols*b.cols))
    smooth=s.Matrix([[U,V],[W,-U]])
    kk=contract(K,K)
    assert kk.det()==-2
    assert matrix_rank(contract(K,CROSS_Q))==5
    assert contract(K,smooth).det()==1
    for i in range(9):
        x=s.zeros(3);x[i]=1
        assert kk*s.Matrix(list(x))==s.Matrix(list(s.trace(x)*s.eye(3)-x.T))
    for _,_,m in first_nets():
        assert m[:3,:3]==K and m[3:,:3]==s.zeros(2,3)
        assert m[3:,3:]==CROSS_Q
        assert matrix_rank(contract(m,K))==14
    # Both regular quotients are nonzero at every nonzero projective point.
    for q in (CROSS_Q,smooth):
        assert matrix_rank(s.Matrix.hstack(*[s.Matrix(list(q.diff(z))) for z in VARIABLES]))==3
    # Four independent quadratic leading monomials have at least eight
    # cubic multiples, bounding their linear-syzygy space by four.
    exponents=[s.Poly(q,*VARIABLES).monoms()[0] for q in QUADRICS]
    counts=[]
    for indices in combinations(range(6),4):
        multiples={tuple(exponents[i][j]+int(j==a) for j in range(3))
                   for i in indices for a in range(3)}
        assert len(multiples)>=8
        counts.append(len(multiples))
    assert len(counts)==15
    assert sorted(counts)==[8]*9+[9]*3+[10]*3
    print('Universal block bounds: det Phi(K,K)=-2; cross rank 5; smooth '
          'determinant 1; all 15 four-monomial sets have >=8 cubic multiples.',flush=True)



def check_basepoint_parabolic_action(q, rows, left_syzygies):
    """Check the base-point stabilizer on the six-dimensional row quotient."""
    def coefficients(matrix):
        return s.Matrix([s.expand(entry).coeff(variable) for entry in matrix for variable in VARIABLES])

    basis = s.Matrix.hstack(*(coefficients(rows.row(i)) for i in range(6)))
    _, pivot = basis.T.rref()
    extract = basis[list(pivot), :].inv()
    coordinate = s.Matrix.vstack(*(
        syzygy.diff(variable).T for syzygy in left_syzygies for variable in VARIABLES
    ))
    assert coordinate.det() != 0

    k1, k2, a11, a12, a21, a22 = s.symbols("k1 k2 a11 a12 a21 a22")
    column = s.Matrix([k1, k2])
    matrix = s.Matrix([[a11, a12], [a21, a22]])

    def pack(column, matrix):
        return s.Matrix([column[0], matrix[0, 0], matrix[0, 1],
                         column[1], matrix[1, 0], matrix[1, 1]])

    def verify(images, expected_column, expected_matrix):
        substitutions = dict(zip(VARIABLES, images))
        quadric_change = s.Matrix([
            [s.Poly(entry, *VARIABLES).coeff_monomial(monomial) for monomial in q]
            for entry in q.subs(substitutions, simultaneous=True)
        ])
        transformed = rows.subs(substitutions, simultaneous=True)*quadric_change
        action = s.Matrix.vstack(*(
            (extract*coefficients(transformed.row(i))[list(pivot), :]).T for i in range(6)
        ))
        assert (action*rows-transformed).applyfunc(s.expand) == s.zeros(6, 5)
        result = coordinate*action*coordinate.inv()*pack(column, matrix)
        assert (result-pack(expected_column, expected_matrix)).applyfunc(s.expand) == s.zeros(6, 1)

    a, b, c, d, e, f, g = s.symbols("a b c d e f g")
    d_matrix = s.Matrix([[d, e], [f, g]])
    verify((U+b*V+c*W, V, W), column, matrix-column*s.Matrix([[b, c]]))
    verify((a*U, V, W), column, a*matrix)
    verify((U, d*V+e*W, f*V+g*W),
           d_matrix.det()*d_matrix*column, d_matrix*matrix*d_matrix.adjugate())

    a00, a01, a10, a11 = s.symbols("A00 A01 A10 A11")
    line = coordinate.inv()*pack(s.zeros(2, 1), s.Matrix([[a00, a01], [a10, a11]]))
    assert tuple(line[i] for i in (1, 3, 5)) == (-a00-a11, 0, 0)
    assert rows.subs({U: 1, V: 0, W: 0}).columnspace() == [
        s.eye(6).col(i) for i in (0, 2, 4)
    ]
    from sympy.matrices.normalforms import smith_normal_form

    e22 = rows[[0, 2, 4, 5], :].col_join(rows.row(1) + rows.row(3))
    left = s.Matrix([[0, 0, -1, 0, 0], [0, 0, 0, 1, 0], [0, 1, 0, 0, 0],
                     [0, 1, 0, 0, -1], [-1, 0, 0, 0, 0]])
    right = s.Matrix([[0, 0, 0, 0, 1], [0, 0, -1, -1, 0], [1, 0, 0, 0, 0],
                      [0, -1, 0, 0, 0], [0, 0, 0, 1, 0]])
    assert left.det() != 0 and right.det() != 0
    assert left*e22 == e22.T.xreplace({U: V, V: U})*right

    t = s.Symbol("t")
    for u, v in ((1, t), (t, 1)):
        pencil = e22.subs({U: u, V: v, W: 0})
        assert smith_normal_form(pencil, domain=s.QQ.poly_ring(t)) == s.diag(1, 1, 1, t, 0)

    # Verify compression by an exact Schur complement for generic 2x2 blocks.
    # The displayed row operations work for arbitrary square block size.
    identity = s.eye(2)
    zero = s.zeros(2)
    p = s.Matrix(2, 2, s.symbols("p0:4"))
    b = s.Matrix(2, 2, s.symbols("b0:4"))
    a = identity-t*p
    linear = (1+t)*identity-t**2*p
    phi = sum((s.kronecker_product(e22.diff(z), c)
               for z, c in zip(VARIABLES, (a, p, b))), s.zeros(10))
    block = s.BlockMatrix
    out = block([[identity, zero, zero, zero, zero],
                 [zero, identity, zero, zero, t*identity],
                 [zero, zero, identity, t*identity, zero],
                 [zero, zero, zero, identity, zero],
                 [zero, zero, zero, zero, identity]]).as_explicit()
    inputs = s.eye(10)
    inputs[0:2, 2:4] = -t*identity
    reduced = out*phi*inputs
    pivots = [2, 3, 6, 7, 8, 9]
    free = [0, 1, 4, 5]
    pivot = reduced[:6, pivots]
    assert pivot.det() == 1
    complement = (reduced[6:, free]
                  - reduced[6:, pivots]*pivot.inv()*reduced[:6, free])
    expected = block([[-a*b**2*linear, p*b+t*a*b*p],
                      [p*b*linear-b*(a+p), p*a]]).as_explicit()
    assert (complement-expected).applyfunc(s.expand) == s.zeros(4)
    c = a+p
    assert (expected[:2, 2:]-(c*b-a*b*a)).applyfunc(s.expand) == zero
    assert (t*expected[2:, :2]-(b*a-a*b*linear)).applyfunc(s.expand) == zero

    check_e22_saturated_exclusion()
    e21 = rows[[0, 1, 2, 5], :].col_join(rows.row(3) + rows.row(4))
    phi = sum((s.kronecker_product(e21.diff(z), c)
               for z, c in zip(VARIABLES, (a, identity, b))), s.zeros(10))
    known = [0, 1, 4, 5, 8, 9]
    free = [2, 3, 6, 7]
    pivot_rows = [0, 1, 2, 3, 6, 7]
    remaining = [4, 5, 8, 9]
    residual = (phi[remaining, free] - phi[remaining, known]
                * phi[pivot_rows, known].inv()*phi[pivot_rows, free])
    expected = s.BlockMatrix([[-b*a, a], [-b-b**2*a, identity+a*b]]).as_explicit()
    assert (residual-expected).applyfunc(s.expand) == s.zeros(4)

    print("Quadratic base-point orbit action: parabolic generators and trace-zero rank drop verified.")


def check_e22_saturated_exclusion():
    """Reproduce the linear constraints and the obstructing Schur complement entry."""
    p = s.diag(0, 0, s.Rational(1, 2), s.Rational(1, 2), 1)
    p[0, 1] = p[2, 3] = 1
    a = s.eye(5)-2*p
    linear = 3*s.eye(5)-4*p
    pivot_block = p*a
    variables = s.symbols("b0:25")
    b = s.Matrix(5, 5, variables)
    upper = p*b+2*a*b*p
    lower = p*b*linear-b*(a+p)
    left_kernel = s.Matrix.hstack(*pivot_block.T.nullspace()).T
    right_kernel = s.Matrix.hstack(*pivot_block.nullspace())
    equations = list(upper*right_kernel)+list(left_kernel*lower)
    solution = s.solve(equations, variables)
    free = (0, 1, 3, 4, 9, 11, 13, 14, 18, 21, 22, 23, 24)
    assert solution == {variable: 0 for i, variable in enumerate(variables) if i not in free}
    b = b.subs(solution)
    assert s.eye(5)[1, :]*b == variables[9]*s.eye(5)[4, :]
    assert b[:, 2] == variables[22]*s.eye(5)[:, 4]
    rows, columns = [0, 2, 4], [1, 3, 4]
    pivot = pivot_block[rows, columns]
    assert pivot == s.diag(1, -1, -1)
    entry = ((-a*b**2*linear)[1, 3]
             -(upper.subs(solution)[1, columns]*pivot.inv()*lower.subs(solution)[rows, 3])[0])
    assert s.expand(entry) == -2*variables[9]*variables[22]


def check_two_basepoint_net():
    n=s.Matrix([[-V,U,0,0,0],[-W,0,V,0,0],[-W,0,0,U,0],
                [0,-W,W,V,-U],[0,0,0,-W,V]])
    q=s.Matrix([U*V,V**2,U*W,V*W,W**2])
    p=s.Matrix([-V*W,U*W,V**2-U*W,-U*V,-U**2])
    assert n*q==s.zeros(5,1)
    assert (p.T*n).applyfunc(s.expand)==s.zeros(1,5)
    assert (n.adjugate()-q*p.T).applyfunc(s.expand)==s.zeros(5)
    quadrics=(U**2,U*V,V**2,U*W,V*W,W**2)
    coefficients=lambda vector:s.Matrix([[s.Poly(f,*VARIABLES).coeff_monomial(z)
                                          for f in vector] for z in quadrics])
    assert matrix_rank(coefficients(q))==5
    assert matrix_rank(coefficients(p))==5
    assert matrix_rank(n.subs({U:1,V:0,W:0}))==3
    assert matrix_rank(n.subs({U:0,V:0,W:1}))==3
    assert net_schur_rank([n.diff(z) for z in VARIABLES])==49
    # q has base point p_u, since v^2=w^2=0.  The equations -u^2=0
    # and v^2-u*w=0 show that p has base point p_w.  Their product
    # adjugate is nonzero elsewhere, so these are all rank-drop points.
    print('Two-base-point brick: adj=q p^t, both quadratic spans 5, '
          'rank 3 at the two distinct base points, Theta rank 49.')
    r=s.Matrix([[-V,U,0,0,0],[-W,0,V,0,0],[-W,0,0,U,0],
                [0,-W,0,V,0],[0,0,-W,0,U],[0,0,0,-W,V]])
    l1=s.Matrix([W,0,-V,U,0,0]); l2=s.Matrix([0,-W,W,0,-V,U])
    assert r*q==s.zeros(6,1)
    assert l1.T*r==s.zeros(1,5) and l2.T*r==s.zeros(1,5)
    assert r.extract([0,1,2,4],[1,2,3,4]).det()==U**3*V
    assert len(syzygies(q))==6
    ell=s.Matrix(s.symbols('ell0:6'))
    alpha=(ell.T*l1)[0]; beta=(ell.T*l2)[0]
    kernel=beta*l1-alpha*l2
    assert s.expand((ell.T*kernel)[0])==0
    assert (kernel-s.Matrix([W*beta,W*alpha,-V*beta-W*alpha,
                             U*beta,V*alpha,-U*alpha])).applyfunc(s.expand)==s.zeros(6,1)
    h=s.zeros(5,6)
    for i,j in enumerate([0,1,2,3,5]): h[i,j]=1
    h[3,4]=-1
    assert h*r==n
    check_basepoint_parabolic_action(q, r, (l1, l2))
    # The rank-two dual quadratic hyperplane has five syzygies and
    # a primitive linear left kernel, so it cannot have two quadratic kernels.
    q2=s.Matrix([U**2,V**2,U*W,V*W,W**2])
    rows2=syzygies(q2)
    assert len(rows2)==5
    n2=s.Matrix.vstack(*rows2)
    adj2=n2.adjugate()
    row=next(adj2.row(i) for i in range(5) if adj2.row(i)!=s.zeros(1,5))
    gcd=s.gcd_list(list(row))
    left=[s.cancel(f/gcd) for f in row]
    assert all(s.Poly(f,*VARIABLES).total_degree()<=1 for f in left)
    assert matrix_rank(s.Matrix([[s.Poly(f,*VARIABLES).coeff_monomial(z)
                                  for f in left] for z in VARIABLES]))==3
    print('Quadratic-kernel hyperplanes: six-syzygy rank-one presentation '
          'and rank-two linear-left-kernel obstruction verified.',flush=True)
    return n,q,p


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--invariant-table',action='store_true',
                        help='also verify the supplementary 19+10 full-diagonal candidate table')
    args=parser.parse_args()
    check_stabilizers()
    check_universal_block_bounds()
    check_span_five_rectangular()
    if args.invariant_table:
        fixed=linear_candidates()+quadratic_span_four_candidates()
        assert len(fixed)==29
        assert all(net_schur_rank([n.diff(z) for z in VARIABLES])==49 for _,n in fixed)
        print('Supplementary full-diagonal invariant table: 19+10 brick representatives verified.',flush=True)
        check_two_basepoint_net()
    print('All six singular-completion branches are excluded.  The remaining '
          'fourth first net is unresolved only when the second determinant is nonzero.',flush=True)


if __name__=='__main__':
    main()
