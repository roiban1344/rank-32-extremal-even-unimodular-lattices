"""Exhaust the remaining fixed-component gluings in type 3-(8,16)-8."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import runpy
import subprocess
import sys

import numpy as np
from sympy import Matrix, eye, kronecker_product


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("fixed", type=Path)
    parser.add_argument("tensor", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("line_counter", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    public = args.public.resolve()
    sys.path[:0] = [str(public / "verify/prime3_12_8"), str(public / "code")]
    from component_groups import make_checks, shell
    from gluing_census import inverse3, mod3, orthonormal, pivots3
    from rank32.hermitian_mass_gaussian import cartan_basis
    from rank32.rootless_mass_p_elementary import mu_empty

    pilot, reduction = make_checks(public)
    glue = runpy.run_path(str(public / "verify/verify_prime3_gluing_8.py"))
    require = pilot["require"]
    counter = args.enumerator.resolve()
    first = json.loads(args.tensor.read_text())
    fixed = json.loads(args.fixed.read_text())
    require(len(fixed) == 5 and len({r["order"] for r in fixed} | {first["fixed_order"]}) == 6,
            "The six fixed-component group orders must distinguish the components")
    C = Matrix(cartan_basis(("E", 8)))
    Z = kronecker_product(Matrix([[2, -1], [-1, 2]]), C)
    norm_dual_Z = 3 * Z.inv()
    RZ = (2 * eye(8)).col_join(eye(8))
    lines, index, weights, reflections, reflection_perms = glue["projective_reflections"](C, pilot)
    short_Z, witnesses_Z = glue["short_lines"](
        norm_dual_Z, shell(norm_dual_Z, 4, pilot, reduction, counter), RZ, lines, pilot)
    require(len(short_Z) == 120, "Incorrect moving-side short lines")
    bound = first["orthogonal_orbit"]
    mass = sum((Fraction(1, row["order"]) for row in fixed), Fraction(1, first["fixed_order"]))
    require(mass == mu_empty(16, 8), "The fixed-component mass does not close")
    certificate = json.loads((public / "certificates/odd-prime-masses.json").read_text())
    expected = next(row for row in certificate["types"] if row["type"] == first["type"])
    expectations = {int(r["aut_F"]): r for r in expected["pairs"]}
    result = [{"F": first["fixed_index"], "order": first["fixed_order"], "double_cosets": first["double_cosets"]}]
    for row in fixed:
        Q = Matrix(row["gram"])
        D = 3 * Q.inv()
        require(Q.det() == 3**8 and all(x.is_Integer for x in D) and not len(shell(Q, 2, pilot, reduction, counter)),
                "The fixed component is outside the required rootless genus")
        R = D[:, pivots3(D)]
        B = R.T * Q * R / 3
        require(R.cols == 8 and all(x.is_Integer for x in B) and B.det() % 3 != 0, "Invalid discriminant form")
        P = R * orthonormal(B) * inverse3(orthonormal(C))
        require(all(x % 3 == 0 for x in P.T * Q * P / 3 - C), "Invalid anti-isometry for the fixed component")

        shell_F = shell(D, 2, pilot, reduction, counter)
        if len(shell_F):
            short_F, witnesses_F = glue["short_lines"](D, shell_F, P, lines, pilot)
        else:
            short_F, witnesses_F = [], {}
        pivot = pivots3(P.T)
        left = inverse3(P[pivot, :])
        perms = set()
        for raw in row["generators"]:
            g = Matrix(raw)
            require(g.T * Q * g == Q and abs(g.det()) == 1, "Invalid fixed automorphism")
            moved = g * P
            a = left * moved[pivot, :]
            require(all(x % 3 == 0 for x in moved - P * a)
                    and all(x % 3 == 0 for x in a.T * C * a - C), "Invalid induced fixed action")
            perm = tuple(int(x) for x in index[(lines @ mod3(a.T) % 3) @ weights])
            require(min(perm) >= 0 and len(set(perm)) == len(lines)
                    and {perm[i] for i in short_F} == set(short_F), "Invalid discriminant permutation")
            if any(i != x for i, x in enumerate(perm)):
                perms.add(perm)
        if not perms:
            perms.add(tuple(range(len(lines))))
        fields = [(len(lines), len(reflection_perms), len(perms), len(short_F), bound),
                  short_Z, short_F, *reflection_perms, *sorted(perms)]
        stdin = "\n".join(" ".join(map(str, part)) for part in fields) + "\n"
        data = json.loads(subprocess.run([str(args.line_counter.resolve()), "--e8"], input=stdin, text=True,
                                         capture_output=True, check=True).stdout)
        cosets = data["double_cosets"]
        require(data["orbit_size"] == bound and sum(x["size"] for x in cosets) == bound, "Incomplete gluing orbit")
        for item in cosets:
            require(row["order"] % item["size"] == 0, "Invalid gluing orbit size")
            action = np.eye(8, dtype=np.int64)
            for g in item["word"]:
                action = reflections[g] @ action % 3
            image = lines[short_Z] @ action.T % 3
            moved = index[image @ weights]
            hit = int(item["forbidden_line"])
            hits = set(moved.tolist()) & set(short_F)
            require((not hits and hit < 0) or hit in hits, "Incorrect extremality")
            item["centralizer_order"] = 3 * row["order"] // item["size"]
            item["extremal"] = not hits
            if hits:
                j = moved.tolist().index(hit)
                kZ = tuple(mod3(RZ) @ lines[short_Z[j]] % 3)
                kF = tuple(mod3(P) @ image[j] % 3)
                x, y = Matrix(witnesses_F[kF]), Matrix(witnesses_Z[kZ])
                require((x.T * Q * x)[0] == 6 and (y.T * Z * y)[0] == 12, "Invalid norm-two witness")
                item["norm2_witness_times_three"] = {"F": witnesses_F[kF], "Z": witnesses_Z[kZ]}
        reference = expectations[row["order"]]
        require(Counter((x["centralizer_order"], x["extremal"]) for x in cosets)
                == Counter(zip(reference["stabilizers"], reference["extremal"], strict=True)),
                "The computed distribution differs from C8")
        print(reference["F"], row["order"], len(cosets), sum(x["extremal"] for x in cosets), flush=True)
        result.append({"F": reference["F"], "order": row["order"], "source": row["source"], "double_cosets": cosets})
    cosets = [x for row in result for x in row["double_cosets"]]
    ext_mass = sum((Fraction(1, x["centralizer_order"]) for x in cosets if x["extremal"]), Fraction(0))
    require(ext_mass == Fraction(expected["extremal_mass"]), "The extremal gluing mass differs from C8")
    total_mass = sum((Fraction(1, x["centralizer_order"]) for x in cosets), Fraction(0))
    require(total_mass == bound * mass / 3, "The total gluing mass does not close")
    report = {"type": first["type"], "fixed_mass": str(mass), "moving_mass": first["moving_mass"],
              "all_gluings": len(cosets), "extremal_gluings": sum(x["extremal"] for x in cosets),
              "extremal_mass": str(ext_mass), "pairs": result}
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print({k: v for k, v in report.items() if k != "pairs"})


if __name__ == "__main__":
    main()
