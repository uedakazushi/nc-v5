"""Check the remaining coincident-basepoint rank strata over Q with Singular."""

from argparse import ArgumentParser
from collections import Counter
from itertools import product
from subprocess import run

import sympy as s

from check_coincident_basepoint_five_weights import commuting_lift, edge_blocks
from check_coincident_basepoint_lower_duality import transpose_representatives
from check_coincident_basepoint_lower_mixed import mixed_schur_profiles
from check_coincident_basepoint_singular_profiles import FIRST_SOURCE, FIRST_TARGET, first_nets
from check_e22_singular_lift_chains import chain_matrix, lift_space


def singular_input(profile, source, target, net, arrows, ranks, budget, parameter):
    a, b, incidence = profile
    source_weights, target_weights, (u, _, bridge), u_vars = lift_space(source, target)
    xc, x_vars = commuting_lift(target, "x")
    yc, y_vars = commuting_lift(source, "y")
    _, x0 = chain_matrix(target)
    _, y0 = chain_matrix(source)
    c = xc*u-u*yc
    lam = s.Symbol("lambda")
    variables = (*(var for var in u_vars if var in u.free_symbols), *x_vars, *y_vars, lam)
    family = parameter in net.free_symbols
    if family:
        variables += (parameter,)
    names = dict(zip(variables, s.symbols(f"z1:{len(variables)+1}")))

    def literal(polynomial):
        return str(polynomial.xreplace(names)).replace("**", "^")

    equations = sorted({f for f in (*list(x0*c-c*y0), *list(xc*c-c*yc)) if f}, key=str)
    program = [f"ring R=0,({','.join(map(str, names.values()))}),dp;",
               f"ideal I={','.join(map(literal, equations)) or '0'};"]
    upper, lower = [], []
    mu, mv, mw = (net.diff(var) for var in arrows)
    phi = s.kronecker_product(mu, u)+s.kronecker_product(mv, bridge)+s.kronecker_product(mw-lam*mv, c)
    for grade, rank in zip(range(-2, len(a)), incidence):
        cols = [5*j+i for j, i in product(range(5), repeat=2)
                if source_weights[i]-FIRST_SOURCE[j] == grade]
        rows = [5*j+i for j, i in product(range(5), repeat=2)
                if target_weights[i]-FIRST_TARGET[j] == grade]
        matrix = phi.extract(rows, cols)
        upper.append((matrix, rank))
        lower.append((matrix, rank))
    for degree, coefficient, index in ((0, u, 0), (1, bridge-lam*c, 1), (1, c, 2)):
        for i, block in enumerate(edge_blocks(coefficient, a, b, degree)):
            upper.append((block, max(row[i][index] for row in ranks)))
            lower.append((block, min(row[i][index] for row in ranks)))
    lower.extend((block, 1) for block in tuple(edge_blocks(bridge, a, b, 1))[:-1])

    matrices = {}

    def name(matrix):
        key = s.ImmutableMatrix(matrix)
        if key not in matrices:
            matrices[key] = f"A{len(matrices)}"
            program.append(f"matrix {matrices[key]}[{matrix.rows}][{matrix.cols}]="
                           f"{','.join(map(literal, matrix))};")
        return matrices[key]

    for matrix, rank in upper:
        if rank < min(matrix.shape):
            program.append(f"I=I+minor({name(matrix)},{rank+1});")
    program.extend(["option(redSB);", "ideal G=std(I);", f"if (nvars(R)-dim(G)>{budget+int(family)})"
                    ' { print("codimension"); quit; }'])
    for matrix, rank in lower:
        if rank:
            program.append(f"if (size(simplify(reduce(minor({name(matrix)},{rank}),G),2))==0)"
                           ' { print("rank"); quit; }')
    program.extend(['print("remaining");', "quit;"])
    return "\n".join(program)+"\n"


def incidence_results(executable, indices=None):
    (u, v, w, t), (diagonal, jordan) = first_nets()
    nets = diagonal, jordan, diagonal.subs(t, -1)
    _, representatives = transpose_representatives()
    profiles = mixed_schur_profiles()[1]
    counts = Counter()
    for index, (kind, profile, source, target) in enumerate(representatives):
        if indices is not None and index not in indices:
            continue
        budget, ranks = next((spare, ranks) for y, x, spare, ranks in profiles[kind, profile]
                             if (source, target) == (y, x))
        data = singular_input(profile, source, target, nets[kind], (u, v, w), ranks, budget, t)
        result = run([executable, "-q"], input=data, text=True, capture_output=True, check=True)
        outcomes = {"codimension", "rank", "remaining"}
        lines = [line for line in result.stdout.splitlines() if not line.startswith("//")]
        if len(lines) != 1 or lines[0] not in outcomes:
            raise RuntimeError(result.stdout+result.stderr)
        outcome = lines[0]
        counts[kind, len(profile[0]), outcome] += 1
        print(index, kind, len(profile[0]), outcome, flush=True)
    return counts


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--singular", default="Singular")
    parser.add_argument("indices", type=int, nargs="*", help="optional zero-based representative indices")
    args = parser.parse_args()
    print(dict(sorted(incidence_results(args.singular, set(args.indices) or None).items())))
