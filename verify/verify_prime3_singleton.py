"""Verify the lattice and the gluing stabilizer for type 3-(10,12)-6."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from math import prod
from pathlib import Path
import runpy

import numpy as np
from sympy import GF, Matrix, eye, zeros
from sympy.combinatorics import Permutation, PermutationGroup
from sympy.polys.matrices import DomainMatrix


ROOT = Path(__file__).resolve().parents[1]
LABEL = "32.26542080.1"
TYPE = "3-(10,12)-6"
DETERMINANT = 3**6


def verify_components(gram, action, pilot):
    require = pilot["require"]
    identity = eye(gram.rows)
    fixed_basis = pilot["integral_kernel"](action - identity)
    moving_basis = pilot["integral_kernel"](identity + action + action**2)
    fixed = pilot["component_data"](fixed_basis, gram, action)
    moving = pilot["component_data"](moving_basis, gram, action)
    F, G_F, h_F = fixed
    Z, G_Z, h_Z = moving
    require((F.cols, Z.cols) == (12, 20), "Component ranks are not 12 and 20")
    require(F.T * gram * Z == zeros(12, 20), "Components are not orthogonal")
    require(h_F == eye(12) and h_Z**2 + h_Z + eye(20) == zeros(20, 20), "Incorrect component action")
    require(G_F.det() == G_Z.det() == DETERMINANT, "Component determinants differ from 3^6")
    direct_sum = F.row_join(Z)
    index = abs(int(direct_sum.det()))
    require(index == DETERMINANT, "Gluing index differs from 3^6")
    residues = 3 * direct_sum.inv()
    require(all(x.is_Integer for x in residues), "The gluing quotient is not elementary")
    mod3 = DomainMatrix.from_Matrix(residues).convert_to(GF(3))
    _, pivots = mod3.rref()
    require(len(pivots) == 6, "Incorrect dimension of the gluing quotient")
    T_F, T_Z = (residues[a:b, list(pivots)] for a, b in ((0, 12), (12, 32)))
    require(pilot["rank_mod3"](T_F) == pilot["rank_mod3"](T_Z) == 6, "A gluing projection is not bijective")
    for G, T in ((G_F, T_F), (G_Z, T_Z)):
        require(all(x % 3 == 0 for x in G * T), "A gluing projection leaves the dual lattice")
    require((T_F.T * G_F * T_F + T_Z.T * G_Z * T_Z) / 9 == gram.extract(list(pivots), list(pivots)),
            "The gluing graph does not preserve the ambient Gram matrix")
    disc_gram = T_F.T * G_F * T_F / 3
    require(all(x.is_Integer for x in disc_gram) and disc_gram.det() % 3 != 0, "Invalid discriminant form")
    return fixed, moving, (T_F, T_Z), disc_gram, index


def orthogonal_order(disc_gram):
    # Over GF(3) diagonalize to (1,...,1,det); count the images of the last
    # basis vector and then the norm-one vectors in successive complements.
    diagonal_end = int(disc_gram.det()) % 3
    counts = [0, 0, 0]
    for x in range(3):
        counts[diagonal_end * x * x % 3] += 1
    order = counts[diagonal_end]
    for _ in range(1, disc_gram.rows):
        counts = [counts[a] + 2 * counts[(a - 1) % 3] for a in range(3)]
        order *= counts[1]
    return order


def component_order_bounds(fixed, moving, pilot):
    require = pilot["require"]
    _, G_F, _ = fixed
    _, G_Z, h_Z = moving
    dual = 3 * G_F.inv()
    require(all(x.is_Integer for x in dual), "The fixed component is not 3-elementary")
    D, edges = pilot["component_graph"](dual, eye(12), DETERMINANT)
    require(pilot["rank_mod3"](Matrix(D.tolist())) == 12, "The fixed dual shell does not span")
    # A vector with dual-basis coordinates x lies in class (3 G_F^-1 x) mod 3.
    residues = pilot["checked_matmul"](D, np.asarray(dual.tolist(), dtype=np.int64)) % 3
    colors = np.unique(residues, axis=0, return_inverse=True)[1]
    fixed_chain = pilot["reference_chain"](edges, colors)[1]
    fixed_factors = [size for _, size, _ in fixed_chain]
    del D, edges

    Z, edges = pilot["component_graph"](G_Z, h_Z, DETERMINANT)
    require(pilot["rank_mod3"](Matrix(Z.tolist())) == 20, "The moving shell does not span")
    moving_chain = pilot["reference_chain"](edges, np.zeros(len(Z), dtype=np.int64))[1]
    moving_factors = [size for _, size, _ in moving_chain]
    return {"fixed_discriminant_kernel": prod(fixed_factors), "moving_unitary_group": prod(moving_factors),
            "fixed_dual_shell_size": len(residues), "moving_shell_size": len(Z),
            "fixed_chain_factors": fixed_factors, "moving_chain_factors": moving_factors}


def group_order_on_shell_subset(shell, roots, matrices, pilot):
    # Close small shell orbits until their union spans. The integer matrix
    # group then acts faithfully as permutations of this smaller set.
    multiply = pilot["checked_matmul"]
    subset = {}
    for i, expected in roots:
        orbit = [shell[i]]
        seen = {shell[i].tobytes()}
        for x in orbit:
            for image in multiply(matrices.transpose(0, 2, 1), x):
                key = image.tobytes()
                if key not in seen:
                    seen.add(key)
                    orbit.append(image)
        pilot["require"](len(orbit) == expected, "A shell orbit size changed")
        subset.update((x.tobytes(), x) for x in orbit)
        points = np.asarray(list(subset.values()))
        if pilot["rank_mod3"](Matrix(points.tolist())) == 32:
            break
    else:
        raise ValueError("The shell orbits do not span")
    lookup = {key: i for i, key in enumerate(subset)}
    group = PermutationGroup([Permutation([lookup[x.tobytes()] for x in multiply(points, g)]) for g in matrices])
    order = int(group.order())
    return order, {"points": len(points), "base_orbit_sizes": [len(orbit) for orbit in group.basic_orbits]}


def conjugacy_orbit(action, group, p2):
    multiply = p2["matmul"]
    conjugates = [action]
    seen = {action}
    for x in conjugates:
        for g, inverse in zip(group.m, group.inv, strict=True):
            y = multiply(multiply(g, x), inverse)
            if y not in seen:
                seen.add(y)
                conjugates.append(y)
    return seen


def ambient_upper(shell, dual, orbits, orbit_labels, pilot):
    profile = Counter()
    candidates = []
    global_triangles = np.empty(len(shell), dtype=np.int64)
    for i, size in orbits:
        local, gram = pilot["local_gram"](shell, dual, i)
        incidence = pilot["triangle_incidence"](gram)
        triangles, remainder = divmod(int(incidence.sum()), 3)
        pilot["require"](remainder == 0, "Incorrect triangle count")
        profile[triangles] += size
        global_triangles[orbit_labels == i] = triangles
        candidates.append((i, size, triangles, incidence))
    # A triangle count from the full shell is invariant under any isometry.
    # Use these counts as additional colors on the neighbors of the root.
    for i, size, triangles, incidence in reversed(candidates):
        local, gram = pilot["local_gram"](shell, dual, i)
        if size == profile[triangles] and pilot["rank_mod3"](Matrix(local.tolist())) == 32:
            neighbors = pilot["checked_matmul"](dual, shell[i]) == 2
            colors = np.unique(np.column_stack((incidence, global_triangles[neighbors])),
                               axis=0, return_inverse=True)[1]
            chain = pilot["reference_chain"](gram, colors)[1]
            factors = [count for _, count, _ in chain]
            stabilizer = prod(factors)
            return {"root": shell[i].tolist(), "image_candidates": profile[triangles],
                    "stabilizer_upper_bound": stabilizer, "root_chain_factors": factors,
                    "order": profile[triangles] * stabilizer}
    raise ValueError("No spanning rooted graph with a distinguished orbit")


def serialize(matrix):
    return [[int(x) for x in row] for row in matrix.tolist()]


def verify_lattice(row, pilot, p2):
    require = pilot["require"]
    raw = row["gram"]
    require(p2["is_int_matrix"](raw), "Nonintegral Gram matrix")
    ldlt = pilot["integer_ldlt"](raw, 1)
    short = pilot["enumerate_short"]
    require(next(short(ldlt, 2), None) is None, "The lattice contains roots")
    half = np.asarray(list(short(ldlt, 4)), dtype=np.int64)
    require(len(half) == 73440, "Incorrect norm-4 shell size")
    shell = np.concatenate((half, -half))
    dual = pilot["checked_matmul"](shell, np.asarray(raw, dtype=np.int64))
    max_entry = pilot["max_absolute_entry"]
    require(32 * max_entry(shell) * max_entry(dual) <= np.iinfo(np.int64).max, "Norms exceed int64")
    require(np.all((shell * dual).sum(axis=1) == 4), "Incorrect norm in the shell")
    G = Matrix(raw)

    radical = row["presentation"]["radical_generators"]
    require(all(p2["is_int_matrix"](a) for a in row["generators"] + radical[1:3]), "Nonintegral generator")
    action = ((Matrix(radical[1]) * Matrix(radical[2]))**2).T
    require(action != eye(32) and action**3 == eye(32), "The witness does not have order three")
    # Include the witness among the checked generators; its membership does
    # not depend on the saved presentation of the full group.
    generators = [p2["transpose"](p2["mat"](g)) for g in row["generators"] + [serialize(action)]]
    gram = p2["mat"](raw)
    group = p2["Group"](gram, p2["inverse_integer"](gram), generators)
    require(group.preserves and group.inverse_ok, "A witness or generator is not an integral isometry")
    matrices = np.asarray(group.m, dtype=np.int64)
    orbit_labels = np.empty(len(shell), dtype=np.int64)
    orbits = sorted(pilot["shell_orbits"](shell, matrices, orbit_labels), key=lambda orbit: orbit[1])
    generated_order, representation = group_order_on_shell_subset(shell, orbits, matrices, pilot)
    action_row = p2["mat"](serialize(action.T))
    orbit = conjugacy_orbit(action_row, group, p2)
    centralizer, remainder = divmod(generated_order, len(orbit))
    require(remainder == 0, "Conjugacy orbit length does not divide the generated order")
    print("Generated group order", generated_order, "conjugacy orbit", len(orbit), flush=True)

    fixed, moving, projections, disc_gram, index = verify_components(G, action, pilot)
    bounds = component_order_bounds(fixed, moving, pilot)
    upper = bounds["fixed_discriminant_kernel"] * bounds["moving_unitary_group"]
    require(centralizer == upper, "Centralizer bounds do not match")
    print("Full centralizer order", centralizer, flush=True)

    ambient = ambient_upper(shell, dual, orbits, orbit_labels, pilot)
    require(generated_order == ambient["order"] == row["aut"], "Full automorphism group bounds do not match")
    print("Full automorphism group order", generated_order, flush=True)
    return {
        "type": TYPE, "label": LABEL, "rootless": True, "norm4_witness": half[0].tolist(),
        "minimal_vectors": len(shell), "witness_order3_column_action": serialize(action),
        "generated_group_order": generated_order, "faithful_shell_action": representation,
        "ambient_upper_bound": ambient, "full_group_verified": True,
        "conjugacy_class_size": len(orbit), "centralizer_order": centralizer, "centralizer_upper_bound": upper,
        "component_order_bounds": bounds, "component_ranks": [12, 20], "component_determinants": [729, 729],
        "component_bases": {"F": serialize(fixed[0]), "Z": serialize(moving[0])},
        "gluing_index": index, "gluing_projections_times_three": [serialize(T) for T in projections],
        "orthogonal_group_order": orthogonal_order(disc_gram), "gluing_mass": str(Fraction(1, centralizer)),
    }


def compute():
    pilot = runpy.run_path(str(ROOT / "verify/verify_prime3_pilot.py"))
    p2 = runpy.run_path(str(ROOT / "verify/verify_p2.py"))
    with (ROOT / "data/largest-groups.jsonl").open() as stream:
        row, = [r for r in map(json.loads, stream) if r["label"] == LABEL]
    result = verify_lattice(row, pilot, p2)
    cert = json.loads((ROOT / "certificates/odd-prime-masses.json").read_text())
    case, = [r for r in cert["types"] if r["type"] == TYPE]
    pilot["require"](result["orthogonal_group_order"] == case["order_O_q"]
                     and Fraction(result["gluing_mass"]) == Fraction(case["extremal_mass"]), "C8 disagrees")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compute(), indent=2) + "\n")


if __name__ == "__main__":
    main()
