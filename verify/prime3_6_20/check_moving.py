"""Verify the unitary group and discriminant image of the Coxeter–Todd component."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from sympy import Matrix, eye
from sympy.combinatorics import Permutation, PermutationGroup


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("database", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    public = args.public.resolve()
    sys.path[:0] = [str(public / "verify/prime3_12_8"), str(public / "code")]
    from component_groups import make_checks, shell, unitary_group
    from gluing_census import inverse3, mod3, pivots3
    from rank32.rootless_eisenstein_mass import mu_empty
    from recover_components import matrix_power, read_rows

    pilot, reduction = make_checks(public)
    require = pilot["require"]
    multiply = pilot["checked_matmul"]
    counter = args.enumerator.resolve()
    database = runpy.run_path(str(public / "verify/verify_database.py"))
    forms = runpy.run_path(str(public / "verify/verify_prime3_singleton.py"))
    witness = json.loads((public / "certificates/general-part-witnesses.json").read_text())
    joins = json.loads((public / "certificates/general-part-identification.json").read_text())
    labels = {item: label for item, label, _ in witness["database_sources"]}
    labels.update({i: row["label"] for row in joins["classes"] for i in row["list_entries"]})
    order, label = min((row["aut"], labels[row["item"]]) for row in witness["records"]
                       if any(pair[2] == "3-6-20-6" for pair in row["pair_rows"]))
    row = read_rows(args.database, {label: order}, database)[label]
    G = Matrix(database["unpack"](row["gram"]))
    require(G.det() == 1 and all(G[i, i] % 2 == 0 for i in range(32))
            and not len(shell(G, 2, pilot, reduction, counter)), "Incorrect source Gram")
    generators = np.asarray(row["generators"], dtype=np.int64).reshape(-1, 32, 32)
    I = np.eye(32, dtype=np.int64)
    rng = np.random.default_rng(20261222)
    walk = I
    while order % 3 == 0:
        order //= 3
    for i in range(len(generators) + 1000):
        if i < len(generators):
            sample = generators[i]
        else:
            for _ in range(5):
                walk = multiply(walk, generators[rng.integers(len(generators))])
            sample = walk
        action = matrix_power(sample, order, I, multiply)
        for _ in range(10):
            cube = matrix_power(action, 3, I, multiply)
            if np.array_equal(cube, I):
                break
            action = cube
        else:
            continue
        a = (action - I) % 3
        if int(action.trace()) == 14 and pilot["rank_mod3"](Matrix((a @ a % 3).tolist())) == 6:
            break
    else:
        raise ValueError("No order-three witness of the required type")
    H = Matrix(action.tolist())
    require(H**3 == eye(32) and H.T * G * H == G, "Incorrect order-three action")
    Z = pilot["integral_kernel"](H**2 + H + eye(32))
    Q = Z.T * G * Z
    h = Z.gauss_jordan_solve(H * Z)[0]
    require(Z.cols == 12 and Q.det() == 3**6 and h**2 + h + eye(12) == Matrix.zeros(12),
            "Incorrect moving component")
    print("Recovered", label, flush=True)

    D = 3 * Q.inv()
    S = shell(D, 4, pilot, reduction, counter)
    require(len(S) == 756 and not len(shell(D, 2, pilot, reduction, counter)), "Incorrect normalized dual shell")
    gram = np.asarray(D.tolist(), dtype=np.int64)
    edges = 2 * multiply(multiply(S, gram), S.T)
    on_dual = np.asarray(h.inv().T.tolist(), dtype=np.int64)
    lookup = {x.tobytes(): i for i, x in enumerate(S)}
    for i, x in enumerate(multiply(S, on_dual.T)):
        edges[i, lookup[x.tobytes()]] += 1
    _, colors = np.unique(np.column_stack((edges.diagonal(), np.sort(edges, axis=1))), axis=0, return_inverse=True)
    colors, _, _ = pilot["refine"](edges - edges.min(), colors)
    unitary_order, units = unitary_group((D, h.inv().T, S, edges, colors, None), pilot)
    mass = mu_empty(6, 6)
    require(mass == Fraction(1, unitary_order), "The moving-component mass does not close")

    R = D[:, pivots3(D)]
    B = R.T * Q * R / 3
    require(R.cols == 6 and all(x.is_Integer for x in B) and B.det() % 3 != 0, "Incorrect finite form")
    visible = {tuple(r) for r in multiply(S, gram) % 3}
    cells = np.asarray(list(product(range(3), repeat=6)), dtype=np.int64)
    norms = np.sum((cells @ mod3(B)) * cells, axis=1) % 3
    require(visible == set(map(tuple, cells[norms == 1] @ mod3(R.T) % 3)),
            "The normalized dual misses a class of norm 4/3")
    pivot = pivots3(R.T)
    left = inverse3(R[pivot, :])
    weight = 3 ** np.arange(5, -1, -1, dtype=np.int64)
    perms = []
    for u in units:
        g = D * Matrix(u) * D.inv()
        moved = g * R
        a = left * moved[pivot, :]
        require(all(x.is_Integer for x in g) and g.T * Q * g == Q and g * h == h * g
                and all(x % 3 == 0 for x in (moved - R * a))
                and all(x % 3 == 0 for x in a.T * B * a - B), "Incorrect unitary image")
        perms.append(Permutation(((cells @ mod3(a.T) % 3) @ weight).tolist()))
    image_order = int(PermutationGroup(perms).order())
    orthogonal_order = forms["orthogonal_order"](B)
    require(unitary_order == 3 * image_order and orthogonal_order == 2 * image_order,
            "Incorrect discriminant kernel or index")
    print("Moving group", unitary_order, "discriminant image", image_order, flush=True)
    F = pilot["integral_kernel"](H - eye(32))
    QF = F.T * G * F
    P = 3 * F.row_join(Z).inv()
    require(F.cols == 20 and QF.det() == 3**6 and all(x.is_Integer for x in P),
            "Incorrect fixed component or gluing index")
    J = pivots3(P[20:, :])
    RZ = P[20:, J]
    pivot_z = pivots3(RZ.T)
    PF = P[:20, J] * inverse3(RZ[pivot_z, :]) * R[pivot_z, :]
    require(len(J) == 6 and all(x % 3 == 0 for x in PF.T * QF * PF / 3 + B),
            "Wrong anti-isometry from the source projections")
    helper = runpy.run_path(str(public / "verify/prime3_8_16/recover_fixed.py"))
    fixed_order, fixed_units, _ = helper["fixed_group"](QF, pilot, reduction, counter, shell, unitary_group)
    image = PermutationGroup(perms)
    pivot_f = pivots3(PF.T)
    left_f = inverse3(PF[pivot_f, :])
    outside = False
    for raw in fixed_units:
        moved = Matrix(raw) * PF
        a = left_f * moved[pivot_f, :]
        require(all(x % 3 == 0 for x in moved - PF * a), "Incorrect image of a fixed automorphism")
        permutation = Permutation(((cells @ mod3(a.T) % 3) @ weight).tolist())
        if not image.contains(permutation):
            outside = True
    orbit_length = 2 if outside else 1
    count = 2 // orbit_length
    require(not len(shell(3 * QF.inv(), 2, pilot, reduction, counter)), "The source fixed dual has norm 2/3")
    require(fixed_order % orbit_length == 0, "Incorrect fixed-component orbit length")
    centralizers = [3 * fixed_order // orbit_length] * count
    result = {"source": label, "unitary_order": unitary_order, "rootless_mass": str(mass),
              "discriminant_order": image_order, "orthogonal_order": orthogonal_order,
              "discriminant_kernel": 3, "discriminant_index": 2, "short_discriminant_classes": len(visible),
              "fixed_order": fixed_order, "extremal_gluings_for_this_fixed_component": count,
              "centralizers": centralizers, "discriminant_form": B.tolist(),
              "discriminant_generators": [p.array_form for p in perms],
              "gram": Q.tolist(), "action": h.tolist(), "fixed_gram": QF.tolist()}
    args.output.write_text(json.dumps(result, default=int) + "\n")
    print({k: v for k, v in result.items() if k not in ("gram", "action", "fixed_gram", "discriminant_generators")})


if __name__ == "__main__":
    main()
