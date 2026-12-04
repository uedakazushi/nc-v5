#!/usr/bin/env python3
"""Exact Riemann--Roch and Koszul numerical data for the V_5 helix.

Requires Python 3 and SymPy. No network and no input files are used.
This verifies numerical identities, not exactness of an arbitrary deformation's
Koszul complex. The latter is a separate mathematical condition.

Convention: E=(O(-1),U,Q^*,O), E_(i+4)=E_i(2), A_ij=Hom(E_i,E_j)
for i<=j, with composition as a linear category. Right modules are
contravariant, P_j=A(-,j). Matrix rows below are starting helix indices;
minimal right-simple resolutions are indexed by their terminal index j.
The input intersection data are H^3=5, c_2(X)=12 l, H l=1,
c_1(U)=-H, c_2(U)=2 l, and [Q]=5[O]-[U].
"""

import sympy as s
from functools import lru_cache

x, m, t, z, twist = s.symbols("x m t z twist")
ONE = s.Integer(1)


def trunc(expr):
    return s.series(expr, x, 0, 4).removeO().expand()


ch_u = 2 - x + x**2 / 10 + x**3 / 30
ch_q = 5 - ch_u
ch = [trunc(s.exp(-x)), ch_u, ch_q.subs(x, -x), ONE]
td = ONE + x + s.Rational(8, 15) * x**2 + x**3 / 5


@lru_cache(None)
def chi(i, j, k=0):
    """chi(E_i^* tensor E_j(k)); x denotes H and integral x^3=5."""
    exp_k = 1 + k*x + k**2*x**2/2 + k**3*x**3/6
    return s.factor(5 * s.expand(ch[i].subs(x, -x) * ch[j] * exp_k * td).coeff(x, 3))


def helix_h(i, j):
    """Numerical Hom dimension; actual equality uses geometricity of the helix."""
    if j < i:
        return s.Integer(0)
    qi, ri = divmod(i, 4)
    qj, rj = divmod(j, 4)
    return chi(ri, rj, 2 * (qj - qi))


G = s.Matrix(4, 4, lambda i, j: chi(i, j))
a = [helix_h(i, i + 1) for i in range(4)]
b = [a[i] * a[(i + 1) % 4] - helix_h(i, i + 2) for i in range(4)]
c = [a[(i + 3) % 4] for i in range(4)]
assert G == s.Matrix([[1, 5, 10, 7], [0, 1, 3, 5], [0, 0, 1, 5], [0, 0, 0, 1]])
assert a == [5, 3, 5, 7]
assert b == [5, 10, 5, 10]
assert c == [7, 5, 3, 5]

# Derive the whole Hilbert matrix from RR independently of its proposed inverse.
# sum_{m>=0} m^d z^m, d=0,1,2,3.
sums = [1 / (1-z), z / (1-z)**2,
        z * (1+z) / (1-z)**3, z * (1+4*z+z*z) / (1-z)**4]


def rr_hilbert(i, j):
    polynomial = s.Poly(chi(i, j, 2*m), m)
    result = sum(polynomial.nth(d) * sums[d] for d in range(4))
    # If j<i the m=0 Euler characteristic vanishes, so no negative power remains.
    return s.factor(t**(j-i) * result.subs(z, t**4))


H = s.Matrix(4, 4, rr_hilbert)
Q = s.eye(4) * (1+t**4)
for i in range(4):
    Q[i, (i+1) % 4] = -a[i] * t
    Q[i, (i+2) % 4] = b[i] * t**2
    Q[i, (i+3) % 4] = -c[i] * t**3
assert (Q*H - s.eye(4)).applyfunc(s.simplify) == s.zeros(4)
assert (H*Q - s.eye(4)).applyfunc(s.simplify) == s.zeros(4)
assert s.factor(Q.det() - (1-t**4)**4) == 0
numerator = ((1-t**4)**4 * H).applyfunc(s.factor)

# Q row i is the alternating dual-dimension row (1,a_i,b_i,c_i,1).
# Check the left convolution in an initial window; the identity above is exact.
for i in range(4):
    betti = [1, a[i], b[i], c[i], 1]
    for n in range(41):
        euler = sum((-1)**d * betti[d] * helix_h(i+d, i+n)
                    for d in range(5))
        assert euler == (1 if n == 0 else 0), (i,n,euler)

# Check the independently indexed right-simple resolutions P_j=A(-,j).
for j in range(4):
    betti = [1, a[(j-1)%4], b[(j-2)%4], a[j], 1]
    for n in range(41):
        euler = sum((-1)**d * betti[d] * helix_h(j-n, j-d)
                    for d in range(5))
        assert euler == (1 if n == 0 else 0), (j,n,euler)

# Anti-canonical action and degree. For column coordinates, S=G^{-1}G^t
# represents Serre and T=-S^{-1} represents tensoring with O(2).
rank = s.Matrix([1, 2, 3, 1])
point = G.inv() * rank
T = -G.T.inv() * G
N = T - s.eye(4)
assert point == s.Matrix([-1,3,-2,1])
assert N**4 == s.zeros(4)
assert N**3 == 40 * point * rank.T
assert (N**3).rank() == 1

print("Euler matrix G =")
print(G)
print("Inverse Euler matrix =")
print(G.inv())
print("Degree-one dimensions:", a)
print("Degree-two relation dimensions:", b)
print("Degree-three syzygy dimensions:", c)
print("Dual-dimension rows, indexed by starting helix index i:")
for i in range(4):
    print(i, [1,a[i],b[i],c[i],1])
print("Right-simple Betti rows, indexed by terminal index j (P_j=A(-,j)):")
for j in range(4):
    print(j, [1,a[(j-1)%4],b[(j-2)%4],a[j],1])
print("Degree-two Hom dimensions:", [helix_h(i,i+2) for i in range(4)])
print("Degree-three Hom dimensions:", [helix_h(i,i+3) for i in range(4)])
print("Inverse Hilbert matrix Q(t) =")
print(Q)
print("det Q(t) =", s.factor(Q.det()))
print("Hilbert numerator (denominator (1-t^4)^4) =")
print(numerator)
print("RR polynomials: row i, column j gives chi(E_i,E_j(twist))")
for i in range(4):
    print([chi(i,j,twist) for j in range(4)])
print("Point class:", list(point))
print("Anti-canonical action T =")
print(T)
print("Verified: Q(t)H(t)=H(t)Q(t)=I; both recurrences through degree 40; N^4=0; N^3=40*p*r^t.")
