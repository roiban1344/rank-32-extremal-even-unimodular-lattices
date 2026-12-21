"""Enumerate the gluings of type 3-(10,12)-8 from a released Gram matrix."""

import argparse
from collections import Counter
from fractions import Fraction
import gzip
import hashlib
from itertools import product
import json
from math import lcm, prod
from pathlib import Path
import runpy
import subprocess
import sys

import numpy as np
from sympy import GF, Matrix, diag, eye, zeros
from sympy.combinatorics import Permutation, PermutationGroup
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices import DomainMatrix


ROOT = Path(__file__).resolve().parents[1]
PILOT = (ROOT / "verify/verify_prime3_pilot.py")
LABEL = "32.48.156"
TYPE = "3-(10,12)-8"


def as_array(matrix):
    return np.asarray(matrix.tolist(), dtype=np.int64)


def database_row(archive):
    manifest = json.loads((ROOT / "MANIFEST.json").read_text())
    asset, = [r for r in manifest["release_assets"] if r["name"] == "database-v2.tar.gz"]
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if archive.stat().st_size != asset["bytes"] or digest != asset["sha256"]:
        raise ValueError("The database does not match the release manifest")
    verify = runpy.run_path(str(ROOT / "verify/verify_database.py"))
    tar, members = verify["open_asset"](archive)
    with tar:
        idx = map(json.loads, gzip.decompress(tar.extractfile(members["index.jsonl.gz"]).read()).splitlines())
        (_, name, i), = [line for line in idx if line[0] == LABEL]
        row = json.loads(gzip.decompress(tar.extractfile(members[name]).read()).splitlines()[i])
    if row["label"] != LABEL or len(row["gram"]) != 528 or len(row["generators"][0]) != 1024:
        raise ValueError("Invalid release database row")
    raw = row["generators"][0]
    h = Matrix(32, 32, raw)**16
    return Matrix(verify["unpack"](row["gram"])), h


def component(basis, gram, action, shell_norm, pilot):
    require = pilot["require"]
    basis, primal, h = pilot["component_data"](basis, gram, action)
    require(primal.det() == 3**8, "Wrong component determinant")
    dual = 3 * primal.inv()
    require(all(x.is_Integer for x in dual), "The component is not 3-elementary")
    # The real basis only proposes a reduction. The accepted transformation
    # is integral and unimodular; all shell enumeration is then exact.
    proposal = Matrix(np.rint(np.linalg.cholesky(as_array(dual).astype(float)) * 2**20).astype(np.int64).tolist())
    _, T = proposal.lll_transform()
    require(abs(T.det()) == 1, "The basis reduction is not unimodular")
    reduced = T * dual * T.T
    basis = basis * T.inv()
    h = T * h * T.inv()
    require(basis.T * gram * basis == 3 * reduced.inv() and action * basis == basis * h,
            "The component basis change is inconsistent")
    vectors, norm = shortest_shell(reduced, pilot)
    require(norm == shell_norm, "Wrong minimum for the normalized dual")
    return basis, reduced, h, vectors


def shortest_shell(gram, pilot):
    data = pilot["integer_ldlt"](gram.tolist(), int(gram.det()))
    for bound in range(2, min(int(x) for x in gram.diagonal()) + 1, 2):
        half = list(pilot["enumerate_short"](data, bound))
        if half:
            vectors = np.asarray(half, dtype=np.int64)
            return np.concatenate((vectors, -vectors)), bound
    raise ValueError("No nonzero vector in the diagonal bound")


def shell_components(vectors, gram, pilot):
    multiply = pilot["checked_matmul"]
    edges = multiply(multiply(vectors, as_array(gram)), vectors.T)
    remaining = set(range(len(vectors)))
    blocks = []
    while remaining:
        seed = min(remaining)
        remaining.remove(seed)
        current = [seed]
        for i in current:
            for j in np.flatnonzero(edges[i]):
                if int(j) in remaining:
                    remaining.remove(int(j))
                    current.append(int(j))
        blocks.append(tuple(current))
    return blocks, edges


def fixed_order(dual, vectors, pilot):
    require = pilot["require"]
    blocks, edges = shell_components(vectors, dual, pilot)
    require(len(blocks) == 6 and all(len(block) == 6 for block in blocks), "The root system is not A2^6")
    simple = []
    for block in blocks:
        a = block[0]
        b = next(i for i in block if edges[a, i] == -1)
        simple.extend((a, b))
        require({tuple(vectors[i]) for i in block} == {
            tuple(sign * x) for x in (vectors[a], vectors[b], vectors[a] + vectors[b]) for sign in (-1, 1)
        }, "The block is not the A2 root shell")
    roots = Matrix(vectors[simple].T.tolist())
    require(abs(roots.det()) == 3, "The root lattice does not have index three")
    inv = roots.inv()
    glue = next(col for col in (inv[:, i] for i in range(inv.cols)) if any(x.q > 1 for x in col))
    require(all(any(x.q > 1 for x in glue[2*i:2*i+2]) for i in range(6)), "The root glue lacks full support")
    residues = pilot["checked_matmul"](vectors, as_array(dual)) % 3
    require(len(np.unique(residues, axis=0)) == len(vectors), "The shortest dual vectors do not determine their classes uniquely")
    # W(A2)^6 fixes the root discriminant group. After orienting the six
    # factors along the glue line, signed permutations preserve it exactly
    # when all six signs are equal. The discriminant kernel is trivial
    # since a kernel element fixes these 36 spanning shortest vectors.
    return 6**6 * 2 * prod(range(1, 7))


def block_group(gram, action, vectors, pilot):
    """Exact stabilizer chain on a shell generating this block over Z."""
    require, multiply, refine = (pilot[s] for s in ("require", "checked_matmul", "refine"))
    require(hermite_normal_form(Matrix(vectors.T.tolist())) == eye(gram.rows), "Shell does not generate its block")
    lookup = {x.tobytes(): i for i, x in enumerate(vectors)}
    require(len(lookup) == len(vectors), "Repeated block shell vector")
    images = multiply(vectors, as_array(action.T))
    edges = 2 * multiply(multiply(vectors, as_array(gram)), vectors.T)
    for i, image in enumerate(images):
        edges[i, lookup[image.tobytes()]] += 1
    raw = np.zeros(len(vectors), dtype=np.int64)
    edges, chain, reference = pilot["reference_chain"](edges, raw)
    states = []
    for label, _, trace in chain:
        colors, counts, _ = refine(edges, raw, trace)
        cell = np.flatnonzero(colors == label)
        states.append((colors, len(counts), cell))
        raw = colors.copy()
        raw[cell[0]] = len(counts)
    _, pivots = Matrix(vectors.T.tolist()).rref()
    pivot_rows = list(pivots)
    basis = Matrix(vectors[pivot_rows].tolist())
    denominator = abs(int(basis.det()))
    numerator = as_array(denominator * basis.inv())
    generators = []

    def find(colors, depth):
        if depth == len(chain):
            last, counts, _ = refine(edges, colors)
            if len(counts) != len(vectors):
                return None
            perm = np.argsort(last)[reference]
            if not np.array_equal(edges, edges[np.ix_(perm, perm)]):
                return None
            matrix = multiply(numerator, vectors[perm[pivot_rows]])
            require(not np.any(matrix % denominator), "A graph isometry failed to extend integrally")
            g = Matrix((matrix // denominator).T.tolist())
            require(abs(g.det()) == 1 and g.T * gram * g == gram and g * action == action * g,
                    "A block automorphism certificate is invalid")
            return perm, g
        label, _, trace = chain[depth]
        state = refine(edges, colors, trace)
        if state is None:
            return None
        refined, counts, _ = state
        for b in np.flatnonzero(refined == label):
            anchored = refined.copy()
            anchored[b] = len(counts)
            match = find(anchored, depth + 1)
            if match is not None:
                return match
        return None

    def orbit(a):
        points = [int(a)]
        seen = set(points)
        for x in points:
            for permutation, _ in generators:
                y = int(permutation[x])
                if y not in seen:
                    seen.add(y)
                    points.append(y)
        return seen

    # Each stage starts with the full next point stabilizer. Every orbit
    # of candidate images is either reached by an exact extension or
    # excluded by the search. Multiplying the certified orbit lengths gives
    # the full order and the successful extensions generate the group.
    order = 1
    for depth in reversed(range(len(states))):
        colors, new_color, cell = states[depth]
        live = orbit(cell[0])
        rejected = set()
        for b in cell:
            if int(b) in live or int(b) in rejected:
                continue
            anchored = colors.copy()
            anchored[b] = new_color
            match = find(anchored, depth + 1)
            if match is None:
                rejected.update(orbit(b))
            else:
                generators.append(match)
                live = orbit(cell[0])
        order *= len(live)
    return order, [g for _, g in generators]


def glue_key(rows):
    return tuple(sorted(map(tuple, rows.tolist())))


def moving_stabilizer(dual, h, vectors, pilot):
    require, multiply = pilot["require"], pilot["checked_matmul"]
    action = h.inv().T
    blocks, _ = shell_components(vectors, dual, pilot)
    require(sorted(map(len, blocks)) == [72, 90], "The moving shell has the wrong component sizes")
    bases, shells = [], []
    for indices in blocks:
        shell = Matrix(vectors[list(indices)].T.tolist())
        bases.append(hermite_normal_form(shell))
        shells.append(shell)
    VQ = Matrix(vectors.tolist()) * dual
    _, independent = VQ.T.rref()
    K = pilot["integral_kernel"](VQ[list(independent), :])
    require(K.cols == 2, "The component complement has the wrong rank")
    complement, _ = shortest_shell(K.T * dual * K, pilot)
    bases.append(K)
    shells.append(K * Matrix(complement.T.tolist()))
    basis = bases[0].row_join(bases[1]).row_join(bases[2])
    require(basis.T * dual * basis == diag(*(B.T * dual * B for B in bases)), "The blocks are not orthogonal")
    orders, generators = [], []
    dimension = dual.rows
    identity = np.eye(dimension, dtype=np.int64)
    for i, (B, shell) in enumerate(zip(bases, shells, strict=True)):
        V = B.gauss_jordan_solve(shell)[0]
        h_i = B.gauss_jordan_solve(action * B)[0]
        require(all(t.is_Integer for t in V) and all(t.is_Integer for t in h_i), "Nonintegral block data")
        order, group = block_group(B.T * dual * B, h_i, as_array(V.T), pilot)
        orders.append(order)
        for g in group:
            block_matrix = diag(*(g if j == i else eye(D.cols) for j, D in enumerate(bases)))
            generators.append((as_array(block_matrix), as_array(block_matrix.inv())))
    index = abs(int(basis.det()))
    coords = as_array(index * basis.inv()).T % index
    glue = [tuple([0] * dimension)]
    seen = set(glue)
    for point in glue:
        for col in coords:
            image = tuple((np.asarray(point) + col) % index)
            if image not in seen:
                seen.add(image)
                glue.append(image)
    require(len(glue) == index, "The overlattice quotient has the wrong size")
    seed = glue_key(np.asarray(glue))
    orbit = [seed]
    transport = {seed: (identity, identity)}
    for point in orbit:
        vectors = np.asarray(point, dtype=np.int64)
        t, inverse = transport[point]
        for g, gi in generators:
            image = glue_key(multiply(vectors, g.T) % index)
            if image not in transport:
                transport[image] = multiply(g, t), multiply(inverse, gi)
                orbit.append(image)
    order, remainder = divmod(prod(orders), len(orbit))
    require(remainder == 0, "The overlattice orbit length does not divide the block group order")
    return basis, index, orders, order, generators, transport


def projective_data(R_F, R_Z, fixed, moving, pilot):
    require, multiply = pilot["require"], pilot["checked_matmul"]
    form = R_F.T * (3 * fixed.inv()) * R_F / 3
    other = R_Z.T * (3 * moving.inv()) * R_Z / 3
    require(all(x.is_Integer for x in form) and all(x.is_Integer for x in other)
            and form.det() % 3 != 0 and all(x % 3 == 0 for x in form + other), "The gluing is not an anti-isometry")
    return form, *projective_reflections(form, pilot)


def projective_reflections(form, pilot):
    require, multiply = pilot["require"], pilot["checked_matmul"]
    residues = list(product(range(3), repeat=8))
    lines = np.asarray([v for v in residues if next((x for x in v if x), 0) == 1], dtype=np.int64)
    weights = 3**np.arange(7, -1, -1, dtype=np.int64)
    index = np.full(3**8, -1, dtype=np.int64)
    index[lines @ weights] = np.arange(len(lines))
    index[((-lines) % 3) @ weights] = np.arange(len(lines))
    Q = as_array(form) % 3
    rng = np.random.default_rng(20261223)
    orthogonal, actions = [], []
    while len(orthogonal) < 14:
        v = rng.integers(0, 3, size=8)
        q = int(v @ Q @ v) % 3
        if q:
            g = (np.eye(8, dtype=np.int64) - 2 * pow(q, -1, 3) * np.outer(v, v @ Q)) % 3
            require(np.array_equal(g.T @ Q @ g % 3, Q), "Invalid orthogonal reflection")
            orthogonal.append(g)
            actions.append(index[(multiply(lines, g.T) % 3) @ weights].tolist())
    return lines, index, weights, orthogonal, actions


def short_lines(dual, vectors, projection, lines, pilot):
    multiply = pilot["checked_matmul"]
    # Keep an actual dual vector, recorded as its numerator in the primal
    # basis, for each class that meets the shortest dual shell.
    numerators = multiply(vectors, as_array(dual))
    residues = numerators % 3
    representatives = {tuple(key): value.tolist() for key, value in zip(residues, numerators, strict=True)}
    selected = [i for i, a in enumerate(multiply(lines, as_array(projection.T)) % 3) if tuple(a) in representatives]
    pilot["require"](2 * len(selected) == len(representatives), "Short shell contains a zero or unmatched class")
    return selected, representatives


def moving_projective_group(dual, h, projection, lines, index, weights, stabilizer, pilot):
    basis, glue_index, _, order, generators, transport = stabilizer
    require, multiply = pilot["require"], pilot["checked_matmul"]
    require(h**3 == eye(h.rows) and h != eye(h.rows) and all(x % 3 == 0 for x in (h - eye(h.rows)) * projection),
            "The order-three action is not in the discriminant kernel")
    require(order % 6 == 0, "Invalid projective order bound")
    # In primal coordinates the dual automorphism T acts by Q T Q^-1.
    # Use only eight rows of that action to compute its induced matrix.
    _, pivot_rows = DomainMatrix.from_Matrix(projection.T).convert_to(GF(3)).rref()
    basis_inv = DomainMatrix.from_Matrix(projection[list(pivot_rows), :]).convert_to(GF(3)).inv().to_Matrix()
    to_primal = dual * basis
    left = as_array(to_primal[list(pivot_rows), :])
    right = to_primal.inv() * projection
    denominator = lcm(*(x.q for x in right))
    right = as_array(denominator * right)
    seen = set()
    perms = []
    group = PermutationGroup([Permutation(list(range(len(lines))))])
    for point, (t, _) in transport.items():
        for g, _ in generators:
            image = glue_key(multiply(np.asarray(point), g.T) % glue_index)
            K = multiply(transport[image][1], multiply(g, t))
            key = K.tobytes()
            if key in seen:
                continue
            seen.add(key)
            projected = multiply(multiply(left, K), right)
            require(not np.any(projected % denominator), "Nonintegral discriminant action")
            action = multiply(as_array(basis_inv), projected // denominator) % 3
            perm = index[(multiply(lines, action.T) % 3) @ weights]
            require(int(perm.min()) >= 0 and len(set(perm)) == len(lines), "Invalid permutation of discriminant lines")
            pp = Permutation(perm.tolist())
            if group.contains(pp):
                continue
            T = basis * Matrix(K.tolist()) * basis.inv()
            require(all(x.is_Integer for x in T) and abs(T.det()) == 1 and T.T * dual * T == dual
                    and T * h.inv().T == h.inv().T * T, "A Schreier generator does not extend to the component")
            require(all(x % 3 == 0 for x in dual * T * dual.inv() * projection - projection * Matrix(action.tolist())),
                    "Incorrect action on the discriminant group")
            perms.append(perm.tolist())
            group = PermutationGroup([Permutation(p) for p in perms])
            image_order = int(group.order())
            # The six distinct matrices <h,-I> act trivially on projective
            # lines. Reaching the upper bound proves this image is complete.
            if image_order == order // 6:
                return perms, image_order
    raise ValueError("The computed projective group does not reach its upper bound")


def count_gluings(counter, orbit_bound, lines, index, weights, walls, orthogonal, reflections, unitary,
                  projection_F, projection_Z, primal_F, primal_Z, short_F, short_Z, order_Z, pilot, *, counter_args=()):
    require, multiply = pilot["require"], pilot["checked_matmul"]
    forbidden = set(walls[1])
    records = [(len(lines), len(reflections), len(unitary), len(forbidden), orbit_bound),
               walls[0], walls[1], *reflections, *unitary]
    stdin = "\n".join(" ".join(map(str, row)) for row in records) + "\n"
    raw = subprocess.run([str(counter.resolve()), *counter_args], input=stdin, text=True,
                         capture_output=True, check=True)
    result = json.loads(raw.stdout)
    require(result["orbit_size"] == orbit_bound
            and sum(row["size"] for row in result["double_cosets"]) == orbit_bound, "The double cosets do not exhaust the orbit")
    for row in result["double_cosets"]:
        require(row["size"] > 0 and order_Z % row["size"] == 0, "Invalid unitary orbit size")
        action = np.eye(8, dtype=np.int64)
        for g in row["word"]:
            action = multiply(orthogonal[g], action) % 3
        moved = multiply(lines[walls[0]], action.T) % 3
        images = index[moved @ weights]
        hits = set(images.tolist()) & forbidden
        bad = row["forbidden_line"]
        require((bad < 0 and not hits) or bad in hits, "Incorrect extremality of a double coset")
        row.update(centralizer_order=order_Z // row["size"], extremal=not hits,
                   gluing_in_discriminant_coordinates=action.tolist())
        if hits:
            j = images.tolist().index(bad)
            a = tuple(multiply(as_array(projection_F), lines[walls[0][j]]) % 3)
            b = tuple(multiply(as_array(projection_Z), moved[j]) % 3)
            x, y = Matrix(short_F[a]), Matrix(short_Z[b])
            require((x.T * primal_F * x)[0] == 6 and (y.T * primal_Z * y)[0] == 12,
                    "Invalid norm-two witness")
            row["norm2_witness_times_three"] = {"F": short_F[a], "Z": short_Z[b]}
    return result


def compute(archive, counter):
    from rank32 import rootless_eisenstein_mass, rootless_mass_p_elementary

    pilot = runpy.run_path(str(PILOT))
    singleton = runpy.run_path(str(ROOT / "verify/verify_prime3_singleton.py"))
    require = pilot["require"]
    gram, action = database_row(archive)
    data = pilot["integer_ldlt"](gram.tolist(), 1)
    require(next(pilot["enumerate_short"](data, 2), None) is None, "The database lattice contains a root")
    I = eye(32)
    require(action != I and action**3 == I and action.T * gram * action == gram, "Invalid order-three witness")
    F, dual_F, h_F, V = component(pilot["integral_kernel"](action - I), gram, action, 2, pilot)
    Z, dual_Z, h_Z, W = component(pilot["integral_kernel"](I + action + action**2), gram, action, 4, pilot)
    require((F.cols, Z.cols) == (12, 20) and F.T * gram * Z == zeros(12, 20)
            and h_F == eye(12) and h_Z**2 + h_Z + eye(20) == zeros(20), "Invalid orthogonal components")
    change = F.row_join(Z)
    projection = 3 * change.inv()
    require(abs(change.det()) == 3**8 and all(x.is_Integer for x in projection), "Invalid gluing index")
    _, columns = DomainMatrix.from_Matrix(projection).convert_to(GF(3)).rref()
    require(len(columns) == 8, "Wrong gluing quotient dimension")
    R_F, R_Z = projection[:12, list(columns)], projection[12:, list(columns)]
    require(pilot["rank_mod3"](R_F) == pilot["rank_mod3"](R_Z) == 8, "Invalid gluing projections")

    order_F = fixed_order(dual_F, V, pilot)
    stabilizer = moving_stabilizer(dual_Z, h_Z, W, pilot)
    _, glue_index, block_orders, order_Z, _, subgroup_orbit = stabilizer
    mass_F = rootless_mass_p_elementary.mu_empty(12, 8)
    mass_Z = rootless_eisenstein_mass.mu_empty(10, 8)
    require(mass_F == Fraction(1, order_F) and mass_Z == Fraction(1, order_Z), "A component genus mass does not close")
    print("Unique rootless components", order_F, order_Z, flush=True)

    form, lines, index, weights, reflections, ambient = projective_data(R_F, R_Z, dual_F, dual_Z, pilot)
    order_O = singleton["orthogonal_order"](form)
    orbit_bound, remainder = divmod(order_O, order_F)
    require(remainder == 0, "The fixed group order does not divide the orthogonal group order")
    A, short_F = short_lines(dual_F, V, R_F, lines, pilot)
    B, short_Z = short_lines(dual_Z, W, R_Z, lines, pilot)
    unitary, projective_order = moving_projective_group(dual_Z, h_Z, R_Z, lines, index, weights, stabilizer, pilot)
    result = count_gluings(counter, orbit_bound, lines, index, weights, (A, B), reflections, ambient, unitary,
                           R_F, R_Z, 3 * dual_F.inv(), 3 * dual_Z.inv(), short_F, short_Z, order_Z, pilot)
    cosets = result["double_cosets"]
    full_mass = sum((Fraction(1, row["centralizer_order"]) for row in cosets), Fraction())
    extremal_mass = sum((Fraction(1, row["centralizer_order"]) for row in cosets if row["extremal"]), Fraction())
    require(full_mass == order_O * mass_F * mass_Z, "The verified gluings do not account for the full mass")
    cert = json.loads((ROOT / "certificates/odd-prime-masses.json").read_text())
    case, = [row for row in cert["types"] if row["type"] == TYPE]
    pair, = case["pairs"]
    actual = Counter((row["centralizer_order"], row["extremal"]) for row in cosets)
    require(actual == Counter(zip(pair["stabilizers"], pair["extremal"], strict=True))
            and extremal_mass == Fraction(case["extremal_mass"]), "The independent census disagrees with C8")
    print(TYPE, len(cosets), "gluings,", sum(row["extremal"] for row in cosets), "extremal", flush=True)
    return {"type": TYPE, "source_label": LABEL, "component_group_orders": {"F": order_F, "Z": order_Z},
            "component_rootless_masses": {"F": str(mass_F), "Z": str(mass_Z)},
            "orthogonal_group_order": order_O, "moving_subgroup_index": glue_index,
            "moving_block_group_orders": block_orders, "moving_overlattice_orbit_size": len(subgroup_orbit),
            "moving_projective_group_order": projective_order, "all_gluings_mass": str(full_mass),
            "extremal_gluings_mass": str(extremal_mass),
            "component_bases": {"F": F.tolist(), "Z": Z.tolist()},
            "gluing_projection_times_three": {"F": R_F.tolist(), "Z": R_Z.tolist()}, **result}


def main():
    if not __debug__:
        raise ValueError("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("database", type=Path)
    parser.add_argument("counter", type=Path, help="compiled prime3_line_set_orbits.cpp")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(ROOT / "code"))
    result = compute(args.database, args.counter)
    args.output.write_text(json.dumps(result, indent=2, default=int) + "\n")


if __name__ == "__main__":
    main()
