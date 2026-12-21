"""Independently count gluings and centralizer orders for certified components."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import runpy
import subprocess
import sys

import numpy as np
from sympy import GF, Matrix, eye
from sympy.polys.matrices import DomainMatrix

sys.path.insert(0, str(Path(__file__).resolve().parent))
from component_groups import make_checks, shell


def mod3(matrix):
    return np.asarray(matrix.tolist(), dtype=np.int64) % 3


def pivots3(matrix):
    return list(DomainMatrix.from_Matrix(matrix).convert_to(GF(3)).rref()[1])


def inverse3(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(GF(3)).inv().to_Matrix()


def orthonormal(form):
    """Construct columns with Gram I over F3."""
    q = mod3(form)
    remaining = np.eye(form.rows, dtype=np.int64)
    columns = []
    while remaining.shape[1]:
        for coefficients in product(range(3), repeat=remaining.shape[1]):
            coeff = np.asarray(coefficients, dtype=np.int64)
            x = remaining @ coeff % 3
            if int(x @ q @ x) % 3 == 1:
                break
        else:
            raise ValueError("The finite form has no orthonormal basis")
        equation = x @ q @ remaining % 3
        p = int(np.flatnonzero(equation)[0])
        eliminate = [j for j in range(remaining.shape[1]) if j != p]
        remaining = (remaining[:, eliminate] - np.outer(
            remaining[:, p], equation[eliminate] * pow(int(equation[p]), -1, 3))) % 3
        columns.append(x)
    X = Matrix(np.column_stack(columns).tolist())
    if not all(x % 3 == 0 for x in X.T * form * X - eye(form.rows)):
        raise ValueError("Incorrect orthonormal basis")
    return X


def fixed_data(public):
    sys.path.insert(0, str(public.resolve() / "code"))
    from rank32.hermitian_mass_gaussian import cartan_basis
    from rank32.rootless_mass_p_elementary import mu_empty

    pilot, _ = make_checks(public)
    glue = runpy.run_path(str(public / "verify/verify_prime3_gluing_8.py"))
    singleton = runpy.run_path(str(public / "verify/verify_prime3_singleton.py"))
    require = pilot["require"]
    form = Matrix(cartan_basis(("E", 8)))
    normalized_dual = form.inv()
    roots, norm = glue["shortest_shell"](normalized_dual, pilot)
    require(form.det() == 1 and norm == 2 and len(roots) == 240, "Incorrect fixed component")
    order = 1 / mu_empty(8, 8)
    bound = Fraction(singleton["orthogonal_order"](form), order)
    require(bound.denominator == 1, "Nonintegral orthogonal orbit bound")
    lines, index, weights, matrices, reflections = glue["projective_reflections"](form, pilot)
    short, witnesses = glue["short_lines"](normalized_dual, roots, eye(8), lines, pilot)
    require(len(short) == 120, "Incorrect fixed short lines")
    return form, lines, index, weights, matrices, reflections, short, witnesses, int(bound)


def component_census(public, row, exact_counter, orbit_counter, fixed):
    pilot, reduction = make_checks(public)
    glue = runpy.run_path(str(public / "verify/verify_prime3_gluing_8.py"))
    require = pilot["require"]
    form, lines, index, weights, matrices, reflections, short_F, witnesses_F, bound = fixed
    G, h = Matrix(row["gram"]), Matrix(row["action"])
    D = 3 * G.inv()
    R = D[:, pivots3(D)]
    B = R.T * G * R / 3
    require(R.cols == 8 and all(x.is_Integer for x in B) and B.det() % 3 != 0, "Invalid discriminant form")
    require(not len(shell(G, 2, pilot, reduction, exact_counter)), "The moving lattice has roots")
    require(all(x % 3 == 0 for x in (h - eye(24)) * D), "The action on the discriminant is nontrivial")
    # For the fixed-point-free order-three action, |(1-h)x|² = 3|x|².
    # Hence the normalized dual has no norm two, and only the fixed
    # normalized-dual norm two plus the moving norm four can produce roots.
    P = R * orthonormal(-B) * inverse3(orthonormal(form))
    require(all(x % 3 == 0 for x in P.T * G * P / 3 + form), "Invalid gluing anti-isometry")
    short_vectors = shell(D, 4, pilot, reduction, exact_counter)
    if len(short_vectors):
        short_Z, witnesses_Z = glue["short_lines"](D, short_vectors, P, lines, pilot)
    else:
        short_Z, witnesses_Z = [], {}
    active = set(short_Z)
    r = pivots3(P.T)
    left = inverse3(P[r, :])
    perms = []
    seen = set()
    for raw in row["generators"]:
        g = Matrix(raw)
        require(abs(g.det()) == 1 and g.T * G * g == G and g * h == h * g, "Invalid unitary generator")
        gP = g * P
        a = left * gP[r, :]
        require(all(x % 3 == 0 for x in gP - P * a), "Incorrect induced unitary action")
        require(all(x % 3 == 0 for x in a.T * form * a - form), "Nonorthogonal projective action")
        perm = index[(lines @ mod3(a.T) % 3) @ weights]
        require(int(perm.min()) >= 0 and len(set(perm)) == len(lines)
                and {int(perm[i]) for i in short_Z} == active, "Invalid induced permutation")
        key = perm.tobytes()
        if not np.array_equal(perm, np.arange(len(lines))) and key not in seen:
            perms.append(perm.tolist())
            seen.add(key)
    if not perms:
        perms = [list(range(len(lines)))]
    result = glue["count_gluings"](
        orbit_counter, bound, lines, index, weights, (short_F, short_Z), matrices, reflections, perms,
        eye(8), P, 3 * form, G, witnesses_F, witnesses_Z, row["unitary_order"], pilot, counter_args=("--e8",))
    census = Counter((x["centralizer_order"], x["extremal"]) for x in result["double_cosets"])
    mass = sum((Fraction(1, x["centralizer_order"]) for x in result["double_cosets"]), Fraction(0))
    require(mass == Fraction(bound, row["unitary_order"]), "Gluing mass differs from orbit-stabilizer")
    return {"source": row["source"], "unitary_order": row["unitary_order"], "short_lines": len(short_Z),
            "mass": str(mass), "census": sorted((order, extreme, n) for (order, extreme), n in census.items()),
            **result}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_repo", type=Path)
    parser.add_argument("groups", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--enumerator", type=Path, required=True)
    parser.add_argument("--orbit-counter", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    rows = json.loads(args.groups.read_text())
    out = args.output
    completed = json.loads(out.read_text()) if out.exists() else []
    if len(completed) > len(rows):
        raise ValueError("The checkpoint has more rows than the component file")
    for done, row in zip(completed, rows, strict=False):
        if (done["source"], done["unitary_order"]) != (row["source"], row["unitary_order"]):
            raise ValueError("The checkpoint order differs from the component file")
    rows = rows[len(completed):]
    fixed = fixed_data(args.public_repo)
    with ProcessPoolExecutor(args.workers) as pool:
        for result in pool.map(component_census, [args.public_repo] * len(rows), rows,
                               [args.enumerator.resolve()] * len(rows), [args.orbit_counter.resolve()] * len(rows),
                               [fixed] * len(rows)):
            completed.append(result)
            print(len(completed), result["source"], result["unitary_order"], len(result["double_cosets"]),
                  sum(n for _, extreme, n in result["census"] if extreme), flush=True)
            checkpoint = out.with_suffix(".tmp")
            checkpoint.write_text(json.dumps(completed, default=int) + "\n")
            checkpoint.replace(out)


if __name__ == "__main__":
    main()
