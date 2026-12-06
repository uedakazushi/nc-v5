"""Generic tangent ranks of the two residual six-weight E21 families."""

import sympy as s
from sympy.polys.matrices import DomainMatrix

from check_e21_seven_weights import FIRST
from check_e21_six_weights import RESIDUAL_PROFILES
from check_e21_weighted_profiles import FIRST_SOURCE, FIRST_TARGET


def check_tangents():
    units = [s.eye(25)[:, i].reshape(5, 5) for i in range(25)]
    first = [
        s.Matrix(5, 5, lambda i, j: FIRST[i, j] if FIRST_TARGET[i]-FIRST_SOURCE[j] == degree else 0)
        for degree in (-1, 0, 1)
    ]
    tensor = s.kronecker_product
    for (source, target), (mandatory, optional) in RESIDUAL_PROFILES.items():
        a = [i for i, dimension in enumerate(source) for _ in range(dimension)]
        b = [i for i, dimension in enumerate(target) for _ in range(dimension)]
        support = mandatory | optional
        net = s.Matrix(5, 5, lambda k, i: s.Symbol(f"b{k}{i}") if (k, i) in support else 0)
        net[4, 4] = net[3, 4]*net[4, 3]/net[3, 3]
        second = [
            s.Matrix(5, 5, lambda i, j: net[i, j] if b[i]-a[j] == degree else 0)
            for degree in (-1, 0, 1)
        ]
        incidence = sum((tensor(m, n) for m, n in zip(first, second)), s.zeros(25))
        matrix = DomainMatrix.from_Matrix(incidence)
        assert matrix.rank() == 18
        left = matrix.transpose().nullspace().to_Matrix()
        right = matrix.nullspace().to_Matrix().T
        tangent = s.Matrix.hstack(*(s.Matrix(list(left*tensor(m, delta)*right))
                                   for m in first for delta in units))
        assert DomainMatrix.from_Matrix(tangent.applyfunc(s.cancel)).rank() == 23
    print("Both residual six-weight families: generic second tangent rank 23.")


if __name__ == "__main__":
    check_tangents()
