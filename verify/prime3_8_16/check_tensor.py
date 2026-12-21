"""Check the tensor component and its first gluing pair in type 3-(8,16)-8."""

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
from sympy.combinatorics import Permutation, PermutationGroup


def positive_line(x):
    return next(t for t in x if t) > 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_repo", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("line_counter", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    public = args.public_repo.resolve()
    sys.path[:0] = [str(public / "verify/prime3_12_8"), str(public / "code")]
    from component_groups import make_checks, shell
    from gluing_census import inverse3, mod3, orthonormal
    from rank32.hermitian_mass_gaussian import cartan_basis
    from rank32.rootless_eisenstein_mass import mu_empty
    from rank32.rootless_mass_p_elementary import mu_empty as fixed_mass

    pilot, reduction = make_checks(public)
    verifier = runpy.run_path(str(public / "verify/verify_prime3_gluing_8.py"))
    forms = runpy.run_path(str(public / "verify/verify_prime3_singleton.py"))
    require = pilot["require"]
    enum = args.enumerator.resolve()
    C = Matrix(cartan_basis(("E", 8)))
    A = Matrix([[2, -1], [-1, 2]])
    H = Matrix([[0, -1], [1, -1]])
    G = kronecker_product(A, C)
    h = kronecker_product(H, eye(8))
    D = 3 * G.inv()
    require(G.det() == 3**8 and all(x.is_Integer for x in D) and h.T * G * h == G
            and h**2 + h + eye(16) == Matrix.zeros(16)
            and all(x % 3 == 0 for x in (h - eye(16)) * D), "Wrong moving component genus")
    e8 = shell(C, 2, pilot, reduction, enum)
    a2 = shell(A, 2, pilot, reduction, enum)
    products = {tuple(np.kron(x, y)) for x in a2 for y in e8}
    shortest = shell(G, 4, pilot, reduction, enum)
    require(len(e8) == 240 and len(a2) == 6 and len(products) == 720 and products == set(map(tuple, shortest)),
            "The norm-four shell differs from the tensor products")

    # In the absolute-inner-product-two graph on root lines, an edge in
    # an A2 fiber has one common neighbor. An E8 edge has more than one.
    # The two types of edges therefore determine the fibers intrinsically.
    e8_lines = np.asarray([x for x in e8 if positive_line(x)])
    edge = (np.abs(e8_lines @ np.asarray(C.tolist(), dtype=np.int64) @ e8_lines.T) == 1).astype(np.int64)
    require(int((edge @ edge)[edge == 1].min()) >= 2, "Cannot recognize the A2 fibers")
    visited = {0}
    queue = [0]
    for i in queue:
        for j in np.flatnonzero(edge[i]):
            if int(j) not in visited:
                visited.add(int(j))
                queue.append(int(j))
    require(len(e8_lines) == len(visited) == 120, "The E8 root-line graph is disconnected")
    # On adjacent fibers the induced A2 line permutations agree. After
    # rotating all fibers by one A2 isometry, the action on the first A2
    # line is an E8 isometry; the A2 pairing fixes all remaining signs.

    e8_index = {tuple(x): i for i, x in enumerate(e8)}
    generators = [eye(8) - eye(8)[:, i] * C[i, :] for i in range(8)]
    e8_actions = []
    for s in generators:
        require(s.T * C * s == C, "Incorrect E8 reflection")
        perm = [e8_index[tuple(x)] for x in e8 @ np.asarray(s.T.tolist(), dtype=np.int64)]
        e8_actions.append(Permutation(perm))
    e8_order = int(PermutationGroup(e8_actions).order())
    require(Fraction(1, e8_order) == fixed_mass(8, 8), "The E8 automorphism order does not reach its upper bound")
    unitary_order, fixed_order = 3 * e8_order, 6 * e8_order
    mass = mu_empty(8, 8)
    require(Fraction(1, unitary_order) == mass, "The moving-component mass does not close")

    R = (2 * eye(8)).col_join(eye(8))
    require(all(x.is_Integer for x in D.inv() * R) and R.T * G * R / 3 == 2 * C,
            "Invalid representatives of the discriminant form")
    normalized_dual = shell(D, 4, pilot, reduction, enum)
    require(not len(shell(D, 2, pilot, reduction, enum)), "The normalized dual has norm two")
    lines, index, weights, _, orthogonal = verifier["projective_reflections"](C, pilot)
    short, _ = verifier["short_lines"](D, normalized_dual, R, lines, pilot)
    require(len(short) == 120, "The normalized dual must give 120 short lines")
    X = orthonormal(2 * C) * inverse3(orthonormal(C))
    require(all(x % 3 == 0 for x in X.T * (2 * C) * X - C), "Invalid fixed-side anti-isometry")
    Xinv = inverse3(X)
    fixed_perms = [index[(lines @ mod3((Xinv * s * X).T) % 3) @ weights].tolist() for s in generators]
    orthogonal_order = forms["orthogonal_order"](C)
    bound, rem = divmod(orthogonal_order, e8_order)
    require(rem == 0, "Nonintegral orthogonal orbit bound")
    records = [(len(lines), len(orthogonal), len(fixed_perms), 0, bound), short, *orthogonal, *fixed_perms]
    stdin = "\n".join(" ".join(map(str, row)) for row in records) + "\n"
    data = json.loads(subprocess.run([str(args.line_counter.resolve()), "--e8"], input=stdin, text=True,
                                     capture_output=True, check=True).stdout)
    cosets = data["double_cosets"]
    require(data["orbit_size"] == bound and sum(x["size"] for x in cosets) == bound,
            "The reported double cosets do not exhaust the orthogonal orbit")
    for row in cosets:
        # Aut(F) acts on O(q)/image U(Z), whose right kernel has order 3.
        require(fixed_order % row["size"] == 0, "Invalid orbit length")
        row["centralizer_order"] = 3 * fixed_order // row["size"]
        row["extremal"] = True   # Each component dual has minimum 4/3.

    records = json.loads((public / "certificates/odd-prime-masses.json").read_text())
    expected = next(row for row in records["types"] if row["type"] == "3-(8,16)-8")
    require(int(expected["order_O_q"]) == orthogonal_order, "Incorrect orthogonal group order")
    row, = [r for r in expected["pairs"] if int(r["aut_F"]) == fixed_order]
    require(all(row["extremal"]) and Counter(row["stabilizers"]) == Counter(r["centralizer_order"] for r in cosets),
            "The first pair disagrees with C8")
    result = {"type": expected["type"], "fixed_index": row["F"], "moving_order": unitary_order,
              "moving_mass": str(mass), "fixed_order": fixed_order, "orthogonal_orbit": bound,
              "short_vectors": len(shortest), "dual_short_lines": len(short), "double_cosets": cosets}
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(result)


if __name__ == "__main__":
    main()
