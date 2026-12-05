#!/usr/bin/env python3
"""Exact local checks for the surface-to-V5 Poisson extension.

2026-12-05 / v0.6. Run: python scripts/check_surface_extensions.py

The input is the one-form alpha = g dt - t dg with an arbitrary invertible
volume density u. No polynomial degree or numerical specialization of g,u
is imposed. We check the Schouten equations, the half-modular field, and
both central pencil generators after adjoining the homogeneous coordinate e.
These checks validate the local signs and coefficients in
papers/sections/surface_poisson.tex. They do not prove the global cohomology
vanishing, Lie algebroid formality, quantum central extension, or algebraization.
"""

from itertools import combinations
import json

import sympy as sp


def jacobi_components(matrix, coordinates):
    return [
        sp.simplify(sum(
            matrix[i, ell] * sp.diff(matrix[j, k], coordinates[ell])
            + matrix[j, ell] * sp.diff(matrix[k, i], coordinates[ell])
            + matrix[k, ell] * sp.diff(matrix[i, j], coordinates[ell])
            for ell in range(len(coordinates))
        ))
        for i, j, k in combinations(range(len(coordinates)), 3)
    ]


def bracket(f, h, matrix, coordinates):
    return sp.simplify(sum(
        sp.diff(f, coordinates[i]) * matrix[i, j]
        * sp.diff(h, coordinates[j])
        for i in range(len(coordinates))
        for j in range(len(coordinates))
    ))


def main():
    t, y, z, e = sp.symbols("t y z e")
    coordinates = (t, y, z)
    g = sp.Function("g")(*coordinates)
    u = sp.Function("u")(*coordinates)
    pi = sp.zeros(3)
    pi[0, 1] = -t * sp.diff(g, z) / u
    pi[0, 2] = t * sp.diff(g, y) / u
    pi[1, 2] = (g - t * sp.diff(g, t)) / u
    pi = pi - pi.T
    assert jacobi_components(pi, coordinates) == [0]

    # M(f)=div_u({f,-}); this is computed independently from pi.
    modular = sp.Matrix([
        sp.simplify(sum(sp.diff(u * pi[j, i], coordinates[i])
                        for i in range(3)) / u)
        for j in range(3)
    ])
    half_modular = sp.Matrix([0, sp.diff(g, z) / u, -sp.diff(g, y) / u])
    assert sp.simplify(modular - 2 * half_modular) == sp.zeros(3, 1)
    assert all(sp.simplify(pi[0, j] + t * half_modular[j]) == 0
               for j in range(3))
    assert all(sp.simplify(bracket(g, coordinates[j], pi, coordinates)
                          + g * half_modular[j]) == 0
               for j in range(3))

    homogeneous = sp.zeros(4)
    homogeneous[:3, :3] = pi
    for i in range(3):
        homogeneous[3, i] = e * half_modular[i]
        homogeneous[i, 3] = -e * half_modular[i]
    cone_coordinates = coordinates + (e,)
    assert jacobi_components(homogeneous, cone_coordinates) == [0] * 4
    for pencil_section in (t * e, g * e):
        assert all(bracket(pencil_section, coordinate, homogeneous,
                           cone_coordinates) == 0
                   for coordinate in cone_coordinates)

    # Restriction to S=(t=0) has the FULL surface modular field.
    surface_pi = pi[1:3, 1:3]
    surface_modular = sp.Matrix([
        sp.simplify(sum(sp.diff(u * surface_pi[j, i], coordinates[i + 1])
                        for i in range(2)) / u)
        for j in range(2)
    ])
    for j in range(2):
        difference = sp.simplify(surface_modular[j] - half_modular[j + 1])
        assert sp.simplify(difference.subs(t, 0)) == 0

    print(json.dumps({
        "arithmetic": "exact symbolic differential identities over Q",
        "arbitrary_functions": ["g(t,y,z)", "invertible u(t,y,z)"],
        "ambient_jacobi_components_zero": 1,
        "homogeneous_jacobi_components_zero": 4,
        "central_pencil_coordinate_brackets_zero": 8,
        "half_ambient_modular_equals_surface_modular_on_t_zero": True,
        "not_checked": ["global cohomology", "formality theorem",
                        "all-order quantum multiplication", "algebraization"],
    }, indent=2))


if __name__ == "__main__":
    main()
