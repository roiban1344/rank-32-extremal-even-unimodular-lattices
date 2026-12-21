"""Verify the fixed-component line orbit used for type 3-(12,8)-8."""

import argparse
from fractions import Fraction
import json
from pathlib import Path
import runpy
import subprocess
import sys

import numpy as np
from sympy import Matrix, eye


ROOT = Path(__file__).resolve().parents[1]


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("counter", type=Path, help="compiled prime3_line_set_orbits.cpp")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT / "code"))
    from rank32.hermitian_mass_gaussian import cartan_basis
    from rank32.rootless_mass_p_elementary import mu_empty

    pilot = runpy.run_path(str(ROOT / "verify/verify_prime3_pilot.py"))
    gluing = runpy.run_path(str(ROOT / "verify/verify_prime3_gluing_8.py"))
    singleton = runpy.run_path(str(ROOT / "verify/verify_prime3_singleton.py"))
    require = pilot["require"]
    cartan = Matrix(cartan_basis(("E", 8)))
    primal, dual = 3 * cartan, cartan.inv()
    require(abs(cartan.det()) == 1, "The supplied E8 form is not unimodular")
    positive = pilot["integer_ldlt"](primal.tolist(), 3**8)
    require(next(pilot["enumerate_short"](positive, 2), None) is None, "The fixed component has roots")
    roots, norm = gluing["shortest_shell"](dual, pilot)
    require(norm == 2 and len(roots) == 240 and Matrix(roots.T.tolist()).rank() == 8,
            "The E8 dual shell is inconsistent")
    residues = pilot["checked_matmul"](roots, gluing["as_array"](dual)) % 3
    require(len(np.unique(residues, axis=0)) == len(roots), "The dual shell cannot certify a trivial discriminant kernel")
    group_order, _ = gluing["block_group"](dual, eye(8), roots, pilot)
    mass = mu_empty(8, 8)
    require(mass == Fraction(1, group_order), "The fixed-component rootless mass does not close")
    # With 3F^-1 unimodular, every residue c in F3^8 represents c/3,
    # and the Gram of 3 b on those classes is the Cartan matrix.
    orthogonal_order = singleton["orthogonal_order"](cartan)
    expected, remainder = divmod(orthogonal_order, group_order)
    require(remainder == 0, "The fixed group order does not divide the orthogonal order")
    lines, _, _, _, reflections = gluing["projective_reflections"](cartan, pilot)
    short, _ = gluing["short_lines"](dual, roots, eye(8), lines, pilot)
    require(len(short) == 120, "There must be exactly 120 shortest dual lines")
    records = [(len(lines), len(reflections), 0, 0, expected), short, *reflections]
    stdin = "\n".join(" ".join(map(str, row)) for row in records) + "\n"
    process = subprocess.run([str(args.counter.resolve()), "--e8"], input=stdin, text=True, capture_output=True, check=True)
    orbit = json.loads(process.stdout)["orbit_size"]
    require(orbit == expected, "The short-line orbit does not reach the upper bound")
    result = {"type": "3-(12,8)-8", "fixed_rootless_classes": 1,
              "fixed_automorphism_order": group_order, "fixed_discriminant_kernel_order": 1,
              "fixed_rootless_mass": str(mass), "short_lines": len(short),
              "orthogonal_group_order": orthogonal_order, "orthogonal_orbit_size": orbit}
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    main()
