"""Find additional rootless components by rank-24 index-three neighbors."""

import argparse
from itertools import product
import json
from pathlib import Path
import sys

import numpy as np
from sympy import GF, Matrix, Rational, eye
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices import DomainMatrix

sys.path.insert(0, str(Path(__file__).resolve().parent))
from component_groups import make_checks, marked_graph, reference, shell, transporter, unitary_group
from gluing_census import inverse3, mod3, pivots3


def projective(dimension):
    lines = np.asarray([prefix for prefix in product(range(3), repeat=dimension)
                        if next((x for x in prefix if x), 0) == 1], dtype=np.int64)
    weights = 3 ** np.arange(dimension - 1, -1, -1, dtype=np.int64)
    lookup = np.full(3**dimension, -1, dtype=np.int64)
    lookup[lines @ weights] = np.arange(len(lines))
    lookup[(-lines % 3) @ weights] = np.arange(len(lines))
    return lines, weights, lookup


def line_orbits(selected, coordinate_map, lines, weights, lookup, generators, require):
    pivot = pivots3(coordinate_map.T)
    left = inverse3(coordinate_map[pivot, :])
    permutations = []
    domain = set(np.flatnonzero(selected).tolist())
    for raw in generators:
        gR = Matrix(raw) * coordinate_map
        action = left * gR[pivot, :]
        require(all(x % 3 == 0 for x in gR - coordinate_map * action), "Incorrect induced action")
        perm = lookup[(lines @ mod3(action.T) % 3) @ weights]
        require(int(perm.min()) >= 0 and domain == {int(perm[j]) for j in domain},
                "The generator does not preserve the selected lines")
        if not np.array_equal(perm, np.arange(len(lines))):
            permutations.append(perm)
    while domain:
        seed = min(domain)
        orbit = [seed]
        domain.remove(seed)
        for current in orbit:
            for perm in permutations:
                image = int(perm[current])
                if image in domain:
                    domain.remove(image)
                    orbit.append(image)
        yield seed, len(orbit)


def derive(source, gram, action, basis, determinant_exponent, label, require):
    transformed_gram = basis.T * gram * basis
    transformed_action = basis.inv() * action * basis
    rank = gram.rows
    require(all(x.is_Integer for x in transformed_gram) and all(x.is_Integer for x in transformed_action)
            and all(transformed_gram[i, i] % 2 == 0 for i in range(rank))
            and transformed_gram.det() == 3**determinant_exponent
            and all(x.is_Integer for x in 3 * transformed_gram.inv())
            and all(x.is_Integer for x in (eye(rank) - transformed_action) * transformed_gram.inv()),
            "The neighbor is outside the required genus")
    return {"source": [source, label], "gram": transformed_gram.tolist(), "action": transformed_action.tolist(),
            "determinant_exponent": determinant_exponent}


def parents(row, pilot):
    G, h = Matrix(row["gram"]), Matrix(row["action"])
    require, multiply = pilot["require"], pilot["checked_matmul"]
    S = (eye(24) - h) * G.inv()
    require(all(x.is_Integer for x in S), "Incorrect starting genus")
    quotient_dual = DomainMatrix.from_Matrix(S.T).convert_to(GF(3)).nullspace().to_Matrix().T
    lines, weights, lookup = projective(quotient_dual.cols)
    require(len(lines) == 40, "The upper-neighbor count differs from the index")
    generators = [Matrix(g).inv().T.tolist() for g in row["generators"]]
    pivot = pivots3(quotient_dual.T)
    left = inverse3(quotient_dual[pivot, :])
    actions = []
    for raw in generators:
        moved = Matrix(raw) * quotient_dual
        action = left * moved[pivot, :]
        require(all(x % 3 == 0 for x in moved - quotient_dual * action), "Invalid hyperplane action")
        actions.append(lookup[(lines @ mod3(action.T) % 3) @ weights])
    matrices = [np.asarray(g, dtype=np.int64) for g in row["generators"]]
    for i, size in line_orbits(np.ones(len(lines), dtype=bool), quotient_dual, lines, weights, lookup,
                               generators, require):
        a = quotient_dual * Matrix(lines[i].tolist())
        p = next(k for k, x in enumerate(a) if x % 3)
        T = eye(24)
        for j in range(24):
            T[p, j] = 3 if j == p else (-a[j] * pow(int(a[p]) % 3, -1, 3)) % 3
        require(abs(T.det()) == 3 and all(x % 3 == 0 for x in a.T * T), "Incorrect hyperplane inverse image")
        parent = derive(row["source"], G, h, T, 10, [i, size], require)
        queue = [i]
        transport = {i: np.eye(24, dtype=np.int64)}
        for j in queue:
            for g, perm in zip(matrices, actions, strict=True):
                target = int(perm[j])
                if target not in transport:
                    transport[target] = multiply(g, transport[j])
                    queue.append(target)
        require(len(transport) == size, "The hyperplane transport has the wrong size")
        inverse = {j: np.asarray(Matrix(t.tolist()).inv().tolist(), dtype=np.int64) for j, t in transport.items()}
        Ts = np.asarray(T.tolist(), dtype=np.int64)
        numerator = np.asarray((3 * T.inv()).tolist(), dtype=np.int64)
        inherited = {}
        for j in queue:
            for g, perm in zip(matrices, actions, strict=True):
                s = multiply(inverse[int(perm[j])], multiply(g, transport[j]))
                s = multiply(numerator, multiply(s, Ts))
                require(not np.any(s % 3), "A hyperplane stabilizer does not preserve its lattice")
                s //= 3
                inherited[s.tobytes()] = s.tolist()
        yield parent, list(inherited.values())


def children(row, generators, pilot, reduction, counter):
    G, h = Matrix(row["gram"]), Matrix(row["action"])
    D = 3 * G.inv()
    require = pilot["require"]
    R = D[:, pivots3(D)]
    B = R.T * G * R / 3
    require(R.cols == 10 and all(x.is_Integer for x in B) and B.det() % 3 != 0, "Invalid upper discriminant")
    lines, weights, lookup = projective(R.cols)
    residues = lines @ mod3(R.T) % 3
    selected = np.sum((lines @ mod3(B)) * lines, axis=1) % 3 == 0
    # An integral even overlattice can acquire a root only through a norm-2
    # dual vector of the rootless upper lattice.
    y = shell(D, 6, pilot, reduction, counter)
    roots = set()
    if len(y):
        numerators = pilot["checked_matmul"](y, np.asarray(D.tolist(), dtype=np.int64))
        norms = np.sum(numerators * y, axis=1)
        roots = {tuple(r) for r in numerators[norms == 6] % 3}
    selected &= np.asarray([tuple(r) not in roots for r in residues])
    print("Rootless lines", int(selected.sum()), flush=True)
    for i, size in line_orbits(selected, R, lines, weights, lookup, generators, require):
        T = hermite_normal_form((3 * eye(24)).row_join(Matrix(residues[i].tolist()))) / 3
        require(abs(T.det()) == Rational(1, 3), "Incorrect overlattice index")
        yield derive(row["source"], G, h, T, 8, [i, size], require)


def is_known(graph, by_signature, pilot):
    for other in by_signature.get(graph[-1], []):
        verify = transporter(other, reference(other), graph, pilot)
        if verify(graph[4], 0) is not None:
            return True
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_repo", type=Path)
    parser.add_argument("groups", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--enumerator", type=Path, required=True)
    parser.add_argument("--known", type=Path, help="recovered candidates to exclude from the search")
    parser.add_argument("--fingerprints", type=Path, help="optional fingerprint index for the recovered input")
    parser.add_argument("--parent-limit", type=int, default=3, help="use this many known components as seeds")
    parser.add_argument("--new-limit", type=int, default=2)
    args = parser.parse_args()
    rows = json.loads(args.groups.read_text())
    known = json.loads(args.known.read_text()) if args.known is not None else rows
    pilot, reduction = make_checks(args.public_repo)
    require, counter = pilot["require"], args.enumerator.resolve()
    by_signature = {}
    fingerprints = {}
    if args.fingerprints is not None:
        for sig, indices in json.loads(args.fingerprints.read_text()):
            fingerprints[tuple(sig)] = [known[i] for i in indices]
    else:
        for row in known:
            graph = marked_graph(row, pilot, reduction, counter)
            by_signature.setdefault(graph[-1], []).append(graph)
    added = []
    seen_parents = {}
    for seed in sorted(rows, key=lambda row: -row["unitary_order"])[:args.parent_limit]:
        for parent, inherited in parents(seed, pilot):
            graph = marked_graph(parent, pilot, reduction, counter)
            if is_known(graph, seen_parents, pilot):
                continue
            seen_parents.setdefault(graph[-1], []).append(graph)
            print("Upper", parent["source"], "inherited generators", len(inherited), flush=True)
            length = 0
            for child in children(parent, inherited, pilot, reduction, counter):
                length += 1
                graph = marked_graph(child, pilot, reduction, counter)
                if graph[-1] in fingerprints and graph[-1] not in by_signature:
                    by_signature[graph[-1]] = [marked_graph(row, pilot, reduction, counter)
                                               for row in fingerprints[graph[-1]]]
                if is_known(graph, by_signature, pilot):
                    continue
                by_signature.setdefault(graph[-1], []).append(graph)
                order, generators = unitary_group(graph, pilot)
                print("New", child["source"], "unitary order", order, flush=True)
                added.append({**child, "unitary_order": order, "generators": generators, "vertices": len(graph[2])})
                args.output.write_text(json.dumps(added, default=int) + "\n")
                if len(added) == args.new_limit:
                    return
            print("Processed lower orbits", length, flush=True)


if __name__ == "__main__":
    main()
