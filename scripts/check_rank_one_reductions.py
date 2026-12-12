"""Exact finite checks for the rank-one commutator exclusions in the two boundary sections."""

from itertools import product

from sympy import Matrix, expand, symbols, zeros


def linear_bounds():
    bounds = [[0]*4 for _ in range(2)]
    surviving = []
    for s in range(1, 5):
        t = 5 - s
        for p, q in product(range(s + 1), range(t + 1)):
            z, d = p + q - 2, 7 - s - p
            if min(z, d) < 0 or z > min(s + p, t + q):
                continue
            m = (s + p if s <= 3 else 2*s) if z else 0
            upper = m + (s - 1)*d + 2*t
            row = bounds[int(z > 0)]
            row[s-1] = max(row[s-1], upper)
            for end in (1, 2):
                if upper >= 16 - end:
                    surviving.append((end, s, t, p, q, z, upper))
    assert bounds == [[8, 11, 12, 8], [10, 13, 14, 13]], bounds
    assert surviving == [(2, 3, 2, 1, 2, 1, 14)], surviving
    print("Linear bounds", bounds, surviving)


def split_connection():
    def net(u, v, w):
        return Matrix([[0, -w, v, 0, -u], [w, 0, -u, -v, 0],
                       [-v, u, 0, w, w], [0, 0, 0, u, 0], [0, 0, 0, 0, v]])

    u, v, w, i, j, k = symbols("u v w i j k")
    x, h = Matrix([u, v, w]), Matrix([i, j, k])
    for c in (-1, 1):
        y, xi = Matrix([1, 0, c]), Matrix([0, -c, 0, 0, 1])
        assert net(*y)*xi == zeros(5, 1)
        lift = v*net(*h)*xi - j*net(*x)[:, 4]
        assert lift[3:, :] == zeros(2, 1)
        det = Matrix.hstack(x, h, y).det()
        assert expand(x.dot(lift[:3, :]) - (w+c*u)*det) == 0
    print("Both split connection identities verified")


def rank_lists():
    ranks = [(r, beta, gamma) for r, beta, gamma in product(
        range(2, 6), range(6), range(6)) if beta == 2 + r + gamma]
    assert ranks == [(2, 4, 0), (2, 5, 1), (3, 5, 0)]
    corners = [(l, m, j) for l, m, j in product(range(6), repeat=3)
               if l <= m and l + m - j == 3 and min(l, m) > j]
    assert corners == [(1, 2, 0), (2, 2, 1)]
    four = [(p, q, h) for p, q, h in product(range(1, 5), repeat=3)
            if p >= q and 5 <= p + q and 2 <= h <= min(2*q, 8-p-q)]
    assert four == [(3, 2, 2), (3, 2, 3), (3, 3, 2), (4, 1, 2), (4, 2, 2)]
    print("Before split beta=5 exclusion", ranks)
    print("Quadratic corner dimensions", corners, "remaining ranks", four)


if __name__ == "__main__":
    linear_bounds()
    split_connection()
    rank_lists()
