"""Evaluate the order-three component masses and certify two gluing lists."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import runpy
import sys


ROOT = Path(__file__).resolve().parents[1]
COMPONENTS = (
    ("F", "genera_F", "f", "min4", "aut", {
        (6, 5), (8, 8), (12, 6), (12, 8), (12, 10), (14, 7), (14, 9), (16, 8), (20, 6),
    }),
    ("Z", "genera_Z", "z", "rootless", "U", {
        (6, 6), (8, 8), (9, 7), (9, 9), (10, 6), (10, 8), (10, 10),
        (12, 8), (12, 10), (12, 12), (13, 5), (16, 0),
    }),
)


def component_masses(certificate):
    from rank32 import rootless_eisenstein_mass, rootless_mass_p_elementary

    formulas = (rootless_mass_p_elementary.mu_empty, rootless_eisenstein_mass.mu_empty)
    masses = {}
    rows = []
    for (part, key, rank_key, rootless, order, expected), formula in zip(COMPONENTS, formulas, strict=True):
        genera = [row for row in certificate[key] if row["p"] == 3]
        keys = {(row[rank_key], row["s"]) for row in genera}
        if len(genera) != len(expected) or keys != expected:
            raise ValueError(f"{part}: wrong set of order-three genera")
        for row in sorted(genera, key=lambda r: (r[rank_key], r["s"])):
            rank, s = row[rank_key], row["s"]
            mass = formula(rank, s)
            listed = Fraction()
            for entry in row["classes"]:
                group_order = int(entry[order])
                if group_order <= 0 or type(entry[rootless]) is not bool:
                    raise ValueError(f"{part}({rank},{s}): invalid weight or rootless flag")
                if entry[rootless]:
                    listed += Fraction(1, group_order)
            if mass <= 0 or mass != listed:
                raise ValueError(f"{part}({rank},{s}): formula gives {mass}, listed weight is {listed}")
            masses[part, rank, s] = mass
            rows.append({"component": part, "rank": rank, "s": s,
                         "computed_mass": str(mass), "recorded_weight_sum": str(listed)})
            print(f"{part}({rank},{s}) {mass}", flush=True)
    return masses, rows


def close_type(name, fixed, moving, orthogonal_order, centralizers):
    if fixed <= 0 or moving <= 0 or orthogonal_order <= 0 or not centralizers or min(centralizers) <= 0:
        raise ValueError(f"{name}: missing or invalid mass inputs")
    observed = sum((Fraction(1, order) for order in centralizers), Fraction())
    # The recovered components contribute to their respective genus masses.
    # Proposition 4.1 gives [observed] <= |O(q)|/(|Aut F| |U(Z)|) <= [upper].
    # Equality exhausts both component genera's rootless classes and all gluings.
    upper = orthogonal_order * fixed * moving
    if observed != upper:
        raise ValueError(f"{name}: observed mass {observed} does not reach {upper}")
    return {"type": name, "component_masses": {"F": str(fixed), "Z": str(moving)},
            "orthogonal_group_order": orthogonal_order, "centralizer_orders": centralizers,
            "gluing_mass": str(observed), "extremal_lattice_classes": len(centralizers)}


def cover_discriminant_shell(gram, length, dimension, pilot):
    from sympy import GF, Matrix
    from sympy.polys.matrices import DomainMatrix

    require = pilot["require"]
    dual = 3 * gram.inv()
    require(gram.det() == 3**dimension and all(t.is_Integer for t in dual), "Invalid 3-elementary form")
    _, columns = DomainMatrix.from_Matrix(dual).convert_to(GF(3)).rref()
    require(len(columns) == dimension, "Wrong dimension of the discriminant group")
    basis = dual[:, list(columns)]
    cells = sorted({tuple(int(x) % 3 for x in basis * Matrix(coords)) for coords in product(range(3), repeat=dimension)})
    short = pilot["enumerate_short"]
    data = pilot["integer_ldlt"](dual.tolist(), int(dual.det()))
    require(next(short(data, length - 2), None) is None, "The normalized dual has shorter vectors")
    half_shell = list(short(data, length))
    represented = {tuple(sign * int(x) % 3 for x in dual * Matrix(y)) for y in half_shell for sign in (-1, 1)}
    # A residue c represents c/3. The value of 3 q(c/3) modulo 6 is
    # (c^T G c)/3 modulo 6, so compare c^T G c directly modulo 18.
    desired = {c for c in cells if (Matrix(c).T * gram * Matrix(c))[0] % 18 == 3 * length}
    require(bool(desired) and represented == desired, "Dual shell does not cover the prescribed discriminant norm")
    return dual, basis, cells, half_shell, {"dual_norm": str(Fraction(length, 3)),
                                           "shell_vectors": 2 * len(half_shell), "discriminant_classes": len(desired)}


def gluing_reductions(masses, singleton_result, singleton, pilot):
    from rank32.hermitian_mass_gaussian import cartan_basis
    from sympy import Matrix, eye
    from sympy.combinatorics import Permutation, PermutationGroup

    require = pilot["require"]
    E6 = Matrix(cartan_basis(("E", 6)))
    gram = 3 * E6.inv()
    short = pilot["enumerate_short"]
    data = pilot["integer_ldlt"](gram.tolist(), 3**5)
    require(next(short(data, 2), None) is None, "The rank-six component has roots")
    _, basis, cells, half, cover_F = cover_discriminant_shell(gram, 2, 5, pilot)
    # Each shortest dual vector has its own discriminant class. Since these
    # vectors span, an automorphism in the discriminant kernel is the identity.
    require(2 * len(half) == cover_F["discriminant_classes"] and Matrix(half).rank() == 6,
            "The fixed-component discriminant kernel is unresolved")
    identity = eye(6)
    generators = [identity - E6[:, i] * identity[i, :] for i in range(6)] + [-identity]
    lookup = {c: i for i, c in enumerate(cells)}
    permutations = []
    for g in generators:
        require(g.T * gram * g == gram and abs(g.det()) == 1, "The discriminant generator is not an automorphism")
        permutations.append(Permutation([lookup[tuple(int(t) % 3 for t in g * Matrix(c))] for c in cells]))
    order = int(PermutationGroup(permutations).order())
    disc_gram = basis.T * gram * basis / 3
    require(all(x.is_Integer for x in disc_gram) and disc_gram.det() % 3 != 0, "Rank-six discriminant form is singular")
    require(order == singleton["orthogonal_order"](disc_gram) and Fraction(1, order) == masses["F", 6, 5],
            "The rank-six discriminant image or mass does not close")

    with (ROOT / "data/largest-groups.jsonl").open() as stream:
        row, = [r for r in map(json.loads, stream) if r["label"] == singleton_result["label"]]
    F = Matrix(singleton_result["component_bases"]["F"])
    K12_gram = F.T * Matrix(row["gram"]) * F
    *_, cover_Z = cover_discriminant_shell(K12_gram, 4, 6, pilot)
    return [
        {"type": "3-(13,6)-5", "rootless_fixed_classes": 1, "fixed_discriminant_image_order": order,
         "fixed_discriminant_kernel_order": 1, "fixed_dual_shell": cover_F},
        {"type": "3-(6,20)-6", "moving_dual_shell": cover_Z},
    ]


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT / "code"))
    from rank32.io import write_json_atomic

    certificate = json.loads((ROOT / "certificates/odd-prime-masses.json").read_text())
    masses, mass_rows = component_masses(certificate)
    pilot = runpy.run_path(str(ROOT / "verify/verify_prime3_pilot.py"))
    singleton = runpy.run_path(str(ROOT / "verify/verify_prime3_singleton.py"))
    two = pilot["compute"]()
    one = singleton["compute"]()
    checks = [
        close_type(two["type"], masses["F", 14, 7], masses["Z", 9, 7], pilot["discriminant_group_order"](),
                   [row["centralizer_order_in_generated_group"] for row in two["lattices"]]),
        close_type(one["type"], masses["F", 12, 6], masses["Z", 10, 6], one["orthogonal_group_order"],
                   [one["centralizer_order"]]),
    ]
    reductions = gluing_reductions(masses, one, singleton, pilot)
    write_json_atomic(args.output, {"component_masses": mass_rows, "complete_types": checks,
                                   "gluing_reductions": reductions, "geometry": [two, one]})
    for row in checks:
        print(row["type"], "complete", row["extremal_lattice_classes"], "mass", row["gluing_mass"], flush=True)


if __name__ == "__main__":
    main()
