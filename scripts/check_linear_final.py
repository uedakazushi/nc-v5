"""Exact identities and first-net regression cases for the final linear-kernel exclusions."""

from sympy import Matrix, eye, expand, symbols, zeros

from analyze_candidate import analyze_first_net
from check_relation_net import Z


def check_representatives():
    u, v, w = Z
    skew = Matrix([[0, -w, v], [w, 0, -u], [-v, u, 0]])
    for name, t in (("split", None), ("double root", 0), ("distinct roots", 3)):
        if t is None:
            quotient = Matrix.diag(u, v)
            extension = Matrix([[0, -u], [-v, 0], [w, w]])
        else:
            quotient = Matrix([[u, w], [0, v]])
            # f=w(w-v), g=-w(w-u)(w-tu) in the canonical extension.
            extension = Matrix([[0, -t*w], [-w, 0], [w, (1+t)*w]])
        net = skew.row_join(extension).col_join(zeros(2, 3).row_join(quotient))
        for matrix, degrees in ((net, [1, 3]), (net.T, [3, 1])):
            result = analyze_first_net(matrix)
            assert result["schur_rank"] == 49
            assert result["primitive_kernel_degrees"] == degrees
            assert len(result["AS_necessary_exclusions"]) == 1
            assert "thm:linear-kernel-complete-exclusion" in result["AS_necessary_exclusions"][0]
        print(name, "and transpose: Schur, primitive degrees and exclusion verified")


def check_nonsplit():
    # Work in the polynomial ring in z before substituting the endomorphism D.
    z, k, b, d, e, c1, c2, c3, a, h, t, l = symbols("z k b d e c1 c2 c3 a h t l")
    p1 = c1 + c2*z + c3*z**2
    p = 1 + z*p1
    # Dm != 0: compare the coefficients multiplying m after the change i=y-k*l*m.
    assert expand(-k*p + k*z*p1 - e*k*b + k*(1+e*b)) == 0
    # Dm = 0: a denotes d+e*mu, h denotes the component varying with h.
    assert expand((l/t)*(p1*(t*h)+t*a) - l*(p1*h+a)) == 0
    assert 2*6 + 2*2 + 2*9 - (2*2 + 2 + 3) == 25 > 24
    print("Nonsplit: two substitutions and the tangent dimension bound verified")


def check_split():
    # Residue modulo epsilon^2 is computed entry by entry.
    eps, c = symbols("epsilon c")
    a = Matrix(5, 5, symbols("a0:25"))
    b = Matrix(5, 5, symbols("b0:25"))
    r, s, psi = Matrix(symbols("r0:5")), Matrix(symbols("s0:5")), Matrix([symbols("p0:5")])
    da, db = r*psi, s*psi
    comm = (a+eps*da)*(b+eps*db) - (b+eps*db)*(a+eps*da)
    assert (comm.diff(eps).subs(eps, 0) - (a*s-b*r)*psi - da*b + db*a).applyfunc(expand) == zeros(5)
    for x, dx in ((a, da), (b, db)):
        y = x+eps*dx
        glue = (eye(5)-c*y)**2-y**2
        # The first term has image in R. The other two vanish on ker(psi).
        expected = (c**2-1)*(dx*x+x*dx)-2*c*dx
        assert (glue.diff(eps).subs(eps, 0)-expected).applyfunc(expand) == zeros(5)
    assert [2*(5-w)+7*(w-2) for w in (2, 3)] == [6, 11]
    assert 6 + (7-5)*3 == 12 < 14
    print("Split: commutator and both quadratic differentials, dimension bounds verified")


if __name__ == "__main__":
    check_representatives()
    check_nonsplit()
    check_split()
