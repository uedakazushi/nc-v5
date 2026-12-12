"""Exact minors excluding two nets with four-component quadratic kernels."""

from sympy import Matrix, expand, eye, kronecker_product, symbols, zeros

from check_global_recognition import incidence


def model(x, y, z, a, b):
    return Matrix([[x, 0, a*y, b*y, 0],
                   [0, 0, -z, y, 0],
                   [0, z, 0, -x, 0],
                   [0, -y, x, 0, x],
                   [0, 0, 0, 0, y]])


def complementary_minor(matrix, omitted_rows, omitted_cols):
    rows = [i for i in range(25) if i not in omitted_rows]
    cols = [i for i in range(25) if i not in omitted_cols]
    assert len(rows) == len(cols) == 19
    return matrix.extract(rows, cols).det(method="domain-ge")


if __name__ == "__main__":
    u, v, w, a, b, c, d = symbols("u v w a b c d")
    first = model(u, v, w, a, b)
    second = model(u, w, v, c, d)
    m = [first.diff(z) for z in (u, v, w)]
    n = [second.diff(z) for z in (u, v, w)]
    koszul = [block[1:4, 1:4] for block in m]
    assert abs(sum((kronecker_product(k, k) for k in koszul), zeros(9)).det()) == 2
    same = incidence(m, n)
    opposite = incidence(m, [block.T for block in n])
    rows = (4, 5, 19, 20, 23, 24)
    cols = (1, 4, 5, 19, 20, 24)
    values = (complementary_minor(same, rows, cols),
              complementary_minor(same, rows, (1, 4, 5, 19, 20, 23)),
              complementary_minor(opposite, (1, 4, 5, 20, 23, 24), cols))
    assert values == (b, -2*a, -1), values
    print(values)

    # Regular partner. Work in the free algebra, so A and B need not commute.
    A, B = symbols("A B", commutative=False)
    d0, e, f, g = symbols("d0 e f g")
    general = Matrix([[u, 0, a*v + b*w, c*w, g*w],
                      [0, 0, -w, v, d0*u + e*w],
                      [0, w, 0, -u, 0],
                      [0, -v, u, 0, f*w],
                      [0, 0, 0, 0, v]])
    phi = general.diff(u)*A + general.diff(v)*B + general.diff(w)
    lift = Matrix([[1, 0, 0], [0, A, 0], [0, B, d0*A + e],
                   [0, 1, 0], [0, 0, 1]])
    compressed = Matrix([[A, a*B**2 + b*B + c, (a*B + b)*(d0*A + e) + g],
                         [0, A*B - B*A, d0*A**2 + e*A + f],
                         [0, 0, B]])
    assert phi.extract([1, 2], [1, 2]).det() == 1
    assert (phi*lift - eye(5)[:, [0, 3, 4]]*compressed).applyfunc(expand) == zeros(5, 3)

    # Numerical data for the vertex growth and localized lengths.
    t = symbols("t")
    h = 1 + t**4
    Q = Matrix([[h, -5*t, 5*t**2, -7*t**3], [-5*t**3, h, -3*t, 10*t**2],
                [5*t**2, -3*t**3, h, -5*t], [-7*t, 10*t**2, -5*t**3, h]])
    assert expand(Q.det() - (1 - t**4)**4) == 0
    for i, k in enumerate([19, 79, 179, 19]):
        assert expand(Q.cofactor(i, i) - 1 - k*(t**4 + t**8) - t**12) == 0
    assert Q.T.subs(t, 1).nullspace() == [Matrix([1, 2, 3, 1])]
    print("Compression, cofactors, and vertex ranks verified.")
