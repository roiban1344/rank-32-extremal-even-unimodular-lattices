"""Certify the rootless fixed components recovered from extremal gluings."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix, eye
from sympy.combinatorics import Permutation, PermutationGroup


def graph(gram, pilot, reduction, counter):
    from component_groups import pivots, shell

    for norm in (2, 4, 6):
        vectors = shell(gram, norm, pilot, reduction, counter)
        if len(vectors) and len(pivots(vectors)) == gram.rows:
            break
    else:
        raise ValueError("Short vectors do not span the component")
    multiply = pilot["checked_matmul"]
    edges = multiply(multiply(vectors, np.asarray(gram.tolist(), dtype=np.int64)), vectors.T)
    _, colors = np.unique(np.column_stack((edges.diagonal(), np.sort(edges, axis=1))), axis=0, return_inverse=True)
    colors, _, _ = pilot["refine"](edges - edges.min(), colors)
    return gram, eye(gram.rows), vectors, edges, colors, None


def component(public, row, moving, counter):
    from component_groups import SearchLimit, make_checks, shell, unitary_group
    from gluing_census import inverse3, mod3, orthonormal, pivots3

    pilot, reduction = make_checks(public)
    require = pilot["require"]
    Q = Matrix(row["gram"])
    D = 3 * Q.inv()
    require(Q.det() == 3**6 and all(x.is_Integer for x in D) and not len(shell(Q, 2, pilot, reduction, counter)),
            "Wrong fixed component genus")
    require(not len(shell(D, 2, pilot, reduction, counter)), "A recovered fixed dual has norm 2/3")
    local = graph(D, pilot, reduction, counter)
    try:
        order, units = unitary_group(local, pilot, limit=10000)
        units = [D * Matrix(g) * D.inv() for g in units]
    except SearchLimit:
        order, units = unitary_group(graph(Q, pilot, reduction, counter), pilot)
        units = [Matrix(g) for g in units]
    R = D[:, pivots3(D)]
    B = R.T * Q * R / 3
    BZ = Matrix(moving["discriminant_form"])
    P = R * orthonormal(B) * inverse3(orthonormal(-BZ))
    require(R.cols == 6 and all(x.is_Integer for x in B) and all(x % 3 == 0 for x in P.T * Q * P / 3 + BZ),
            "Invalid discriminant form or anti-isometry")
    image = PermutationGroup([Permutation(p) for p in moving["discriminant_generators"]])
    cells = np.asarray(list(product(range(3), repeat=6)), dtype=np.int64)
    weights = 3 ** np.arange(5, -1, -1, dtype=np.int64)
    pivot = pivots3(P.T)
    left = inverse3(P[pivot, :])
    outside = False
    for g in units:
        moved = g * P
        a = left * moved[pivot, :]
        require(all(x.is_Integer for x in g) and g.T * Q * g == Q and abs(g.det()) == 1
                and all(x % 3 == 0 for x in moved - P * a)
                and all(x % 3 == 0 for x in a.T * BZ * a - BZ), "Incorrect fixed automorphism or discriminant image")
        permutation = Permutation(((cells @ mod3(a.T) % 3) @ weights).tolist())
        if not image.contains(permutation):
            outside = True
    length = 2 if outside else 1
    require(order % length == 0, "Incorrect gluing orbit size")
    return {**row, "fixed_order": order, "centralizers": [3 * order // length] * (2 // length)}, local


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("candidates", type=Path)
    parser.add_argument("moving", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    public = args.public.resolve()
    sys.path[:0] = [str(public / "verify/prime3_12_8"), str(public / "code")]
    from component_groups import make_checks, reference, transporter
    from rank32.rootless_mass_p_elementary import mu_empty

    pilot, _ = make_checks(public)
    moving = json.loads(args.moving.read_text())
    rows = json.loads(args.candidates.read_text())
    require = pilot["require"]
    known = defaultdict(list)
    results = []
    with ProcessPoolExecutor(args.workers) as pool:
        for result, local in pool.map(component, [public] * len(rows), rows, [moving] * len(rows),
                                      [args.enumerator.resolve()] * len(rows)):
            for old in known[result["fixed_order"]]:
                if len(old[2]) == len(local[2]):
                    require(transporter(old, reference(old), local, pilot)(local[4]) is None,
                            "Two fixed-component witnesses are isometric")
            known[result["fixed_order"]].append(local)
            results.append(result)
            print(result["source"], result["fixed_order"], result["centralizers"], flush=True)
            args.output.write_text(json.dumps({"fixed_components": results}, default=int) + "\n")
    c8 = json.loads((public / "certificates/odd-prime-masses.json").read_text())
    entry = next(x for x in c8["types"] if x["type"] == "3-(6,20)-6")
    checked = Counter((r["fixed_order"], tuple(r["centralizers"])) for r in results)
    expected = Counter((int(r["aut_F"]), tuple(r["stabilizers"])) for r in entry["pairs"] if any(r["extremal"] or []))
    require(checked == expected, "The independently recovered extremal pairs disagree with C8")
    mass = sum((Fraction(1, row["fixed_order"]) for row in results), Fraction(0))
    target = mu_empty(20, 6)
    gluing_mass = sum((Fraction(1, c) for row in results for c in row["centralizers"]), Fraction(0))
    require(gluing_mass == Fraction(entry["extremal_mass"]) and mass < target, "Incorrect mass for the partial census")
    report = {"fixed_components": results, "fixed_mass_accounted": str(mass), "fixed_mass_total": str(target),
              "unaccounted_fixed_mass": str(target - mass), "extremal_gluing_mass_observed": str(gluing_mass),
              "extremal_gluings_observed": sum(len(row["centralizers"]) for row in results)}
    args.output.write_text(json.dumps(report, default=int) + "\n")
    print({k: v for k, v in report.items() if k != "fixed_components"})


if __name__ == "__main__":
    main()
