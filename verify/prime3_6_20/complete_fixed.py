"""Close the remaining fixed mass and construct witnesses for non-extremal gluings."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix, eye
from sympy.combinatorics import Permutation, PermutationGroup


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("moving", type=Path)
    parser.add_argument("extremal", type=Path)
    parser.add_argument("nonextremal", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    public = args.public.resolve()
    sys.path[:0] = [str(public / "verify/prime3_12_8"), str(Path(__file__).resolve().parent)]
    from check_extremal_fixed import graph
    from component_groups import make_checks, reference, shell, transporter, unitary_group
    from gluing_census import inverse3, mod3, orthonormal, pivots3

    pilot, reduction = make_checks(public)
    require = pilot["require"]
    counter = args.enumerator.resolve()
    moving = json.loads(args.moving.read_text())
    extremal = json.loads(args.extremal.read_text())
    remaining = json.loads(args.nonextremal.read_text())
    require(len(remaining) == 2, "The non-extremal search must produce two candidates")
    BZ = Matrix(moving["discriminant_form"])
    Z = Matrix(moving["gram"])
    DZ = 3 * Z.inv()
    RZ = DZ[:, pivots3(DZ)]
    require(RZ.T * Z * RZ / 3 == BZ, "The moving discriminant basis changed")
    image = PermutationGroup([Permutation(p) for p in moving["discriminant_generators"]])
    cells = np.asarray(list(product(range(3), repeat=6)), dtype=np.int64)
    powers = 3 ** np.arange(5, -1, -1, dtype=np.int64)
    known = []
    result = []

    def perm(matrix):
        return Permutation(((cells @ mod3(matrix.T) % 3) @ powers).tolist())

    for c in cells:
        v = Matrix(c.tolist())
        q = int((v.T * BZ * v)[0]) % 3
        if q:
            reflect = eye(6) - 2 * pow(q, -1, 3) * v * v.T * BZ
            if not image.contains(perm(reflect)):
                break
    else:
        raise ValueError("No reflection outside the index-two image")
    short_Z = shell(DZ, 4, pilot, reduction, counter)
    witnesses = {}
    for y in short_Z:
        num = DZ * Matrix(y.tolist())
        witnesses[tuple(x % 3 for x in num)] = num
    require(len(witnesses) == 252, "Incorrect moving short classes")
    for row in remaining:
        F = Matrix(row["gram"])
        DF = 3 * F.inv()
        require(F.det() == 3**6 and all(F[i, i] % 2 == 0 for i in range(20))
                and all(x.is_Integer for x in DF) and not len(shell(F, 2, pilot, reduction, counter)),
                "Invalid remaining fixed component")
        localshell = graph(DF, pilot, reduction, counter)
        for old in known:
            if len(old[2]) == len(localshell[2]):
                require(transporter(old, reference(old), localshell, pilot)(localshell[4]) is None,
                        "The two remaining fixed components are isometric")
        known.append(localshell)
        order, gens = unitary_group(localshell, pilot)
        RF = DF[:, pivots3(DF)]
        BF = RF.T * F * RF / 3
        P = RF * orthonormal(BF) * inverse3(orthonormal(-BZ))
        require(RF.cols == 6 and all(x % 3 == 0 for x in P.T * F * P / 3 + BZ), "Incorrect fixed discriminant form")
        pivot = pivots3(P.T)
        left = inverse3(P[pivot, :])
        outside = False
        for u in gens:
            g = DF * Matrix(u) * DF.inv()
            moved = g * P
            a = left * moved[pivot, :]
            require(all(x.is_Integer for x in g) and g.T * F * g == F and abs(g.det()) == 1
                    and all(x % 3 == 0 for x in moved - P * a)
                    and all(x % 3 == 0 for x in a.T * BZ * a - BZ), "Incorrect fixed discriminant action")
            if not image.contains(perm(a)):
                outside = True
        short_F = shell(DF, 2, pilot, reduction, counter)
        require(len(short_F) > 0, "The fixed dual lacks a vector of norm 2/3")
        x = DF * Matrix(short_F[0].tolist())
        coordinates = left * x[pivot, :]
        require(all(t % 3 == 0 for t in x - P * coordinates), "Incorrect coordinates for a short vector")
        length = 2 if outside else 1
        require(order == row["fixed_order"] and order % length == 0, "Wrong fixed-group or orbit order")
        cosets = []
        for a in [eye(6)] if outside else [eye(6), reflect]:
            y = witnesses[tuple(t % 3 for t in RZ * a * coordinates)]
            require((x.T * F * x)[0] == 6 and (y.T * Z * y)[0] == 12, "Incorrect root witness")
            cosets.append({"centralizer_order": 3 * order // length, "extremal": False,
                           "norm2_witness_times_three": {"F": list(x), "Z": list(y)}})
        result.append({"fixed_order": order, "fixed_gram": row["gram"], "double_cosets": cosets})
        print("Remaining component", order, "non-extremal gluings", len(cosets), flush=True)

    fixed_mass = Fraction(extremal["fixed_mass_accounted"]) + sum((Fraction(1, r["fixed_order"]) for r in result),
                                                                 Fraction(0))
    require(fixed_mass == Fraction(extremal["fixed_mass_total"]), "The fixed-component mass does not close")
    ext_mass = Fraction(extremal["extremal_gluing_mass_observed"])
    extra_mass = sum((Fraction(1, x["centralizer_order"]) for r in result for x in r["double_cosets"]), Fraction(0))
    require(ext_mass + extra_mass == Fraction(2, 3) * fixed_mass, "Incorrect total gluing mass")
    report = {"type": "3-(6,20)-6", "fixed_components": len(extremal["fixed_components"]) + len(result),
              "moving_components": 1, "fixed_mass": str(fixed_mass), "moving_mass": moving["rootless_mass"],
              "extremal_gluings": extremal["extremal_gluings_observed"],
              "nonextremal_gluings": sum(len(r["double_cosets"]) for r in result),
              "extremal_mass": str(ext_mass), "total_gluing_mass": str(ext_mass + extra_mass),
              "nonextremal_components": result}
    args.output.write_text(json.dumps(report, default=int, indent=2) + "\n")
    print({k: v for k, v in report.items() if k != "nonextremal_components"})


if __name__ == "__main__":
    main()
