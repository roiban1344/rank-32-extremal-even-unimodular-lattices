"""Recover and certify fixed components for type 3-(8,16)-8."""

import argparse
from collections import defaultdict
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from sympy import Matrix, eye


def candidate_sources(public):
    witness = json.loads((public / "certificates/general-part-witnesses.json").read_text())
    identification = json.loads((public / "certificates/general-part-identification.json").read_text())
    lookup = {i: label for i, label, _ in witness["database_sources"]}
    lookup.update({item: row["label"] for row in identification["classes"] for item in row["list_entries"]})
    sources = defaultdict(set)
    recorded = defaultdict(set)
    for row in witness["records"]:
        for pair in row["pair_rows"]:
            if pair[2] != "3-8-16-8" or pair[3] is None:
                continue
            label = lookup[row["item"]]
            index = int(pair[3].split(":")[1].split("-")[0])
            sources[index].add((row["aut"], label))
            recorded[label].add(index)
    return {i: min(options, key=lambda t: (len(recorded[t[1]]), *t)) for i, options in sources.items()}


def recover(row, order, pilot, reduction, shell, power, counter):
    require, multiply = pilot["require"], pilot["checked_matmul"]
    G = Matrix(row["gram_unpacked"])
    require(G.det() == 1 and all(G[i, i] % 2 == 0 for i in range(32))
            and not len(shell(G, 2, pilot, reduction, counter)), "Source is not rootless even unimodular")
    generators = np.asarray(row["generators"], dtype=np.int64).reshape(-1, 32, 32)
    identity = np.eye(32, dtype=np.int64)
    rng = np.random.default_rng(20261222)
    walk = identity
    seen = set()
    while order % 3 == 0:
        order //= 3
    for i in range(len(generators) + 1000):
        if i < len(generators):
            sample = generators[i]
        else:
            for _ in range(5):
                walk = multiply(walk, generators[rng.integers(len(generators))])
            sample = walk
        h = power(sample, order, identity, multiply)
        if np.array_equal(h, identity):
            continue
        for _ in range(10):
            cube = power(h, 3, identity, multiply)
            if np.array_equal(cube, identity):
                break
            h = cube
        else:
            continue
        key = h.tobytes()
        if key in seen or int(h.trace()) != 8:
            continue
        seen.add(key)
        a = (h - identity) % 3
        if pilot["rank_mod3"](Matrix((a @ a % 3).tolist())) != 8:
            continue
        M = Matrix(h.tolist())
        require(M**3 == eye(32) and M.T * G * M == G, "Invalid source isometry")
        F = pilot["integral_kernel"](M - eye(32))
        Z = pilot["integral_kernel"](M**2 + M + eye(32))
        Q = F.T * G * F
        require(F.cols == Z.cols == 16 and Q.det() == (Z.T * G * Z).det() == abs(F.row_join(Z).det()) == 3**8,
                "Incorrect component type")
        return Q
    raise ValueError(f"No order-three action of the required type in {row['label']}")


def fixed_group(Q, pilot, reduction, counter, shell, unitary_group):
    D = 3 * Q.inv()
    G = np.asarray(D.tolist(), dtype=np.int64)
    multiply = pilot["checked_matmul"]
    for bound in (2, 4, 6):
        vectors = shell(D, bound, pilot, reduction, counter)
        if len(vectors) and Matrix(vectors.T.tolist()).rank() == D.rows:
            break
    else:
        raise ValueError("Short shell does not span the normalized dual")
    edges = multiply(multiply(vectors, G), vectors.T)
    signature = np.column_stack((edges.diagonal(), np.sort(edges, axis=1)))
    _, colors = np.unique(signature, axis=0, return_inverse=True)
    colors, _, _ = pilot["refine"](edges - edges.min(), colors)
    order, gens = unitary_group((D, eye(D.rows), vectors, edges, colors, None), pilot)
    primal_gens = [D * Matrix(g) * D.inv() for g in gens]
    pilot["require"](all(all(x.is_Integer for x in g) and g.T * Q * g == Q for g in primal_gens),
                     "An isometry of the dual does not lift")
    return order, [g.tolist() for g in primal_gens], len(vectors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("database", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    sys.path.insert(0, str(args.public.resolve() / "verify/prime3_12_8"))
    from component_groups import make_checks, shell, unitary_group
    from recover_components import matrix_power, read_rows

    pilot, reduction = make_checks(args.public)
    database = runpy.run_path(str(args.public / "verify/verify_database.py"))
    sources = candidate_sources(args.public)
    if set(sources) != set(range(6)):
        raise ValueError("The search hints do not include six fixed-component indices")
    del sources[0]  # The tensor is constructed directly in check_tensor.py.
    labels = {label: order for order, label in sources.values()}
    rows = read_rows(args.database, labels, database)
    counter = args.enumerator.resolve()
    output = []
    for index, (order, label) in sorted(sources.items()):
        row = rows[label]
        row["gram_unpacked"] = database["unpack"](row["gram"])
        gram = recover(row, order, pilot, reduction, shell, matrix_power, counter)
        print("Recovered", index, label, flush=True)
        group_order, generators, points = fixed_group(gram, pilot, reduction, counter, shell, unitary_group)
        print("Certified", index, group_order, "vertices", points, flush=True)
        output.append({"hint": index, "source": label, "gram": gram.tolist(), "order": group_order,
                       "generators": generators})
        args.output.write_text(json.dumps(output, default=int) + "\n")


if __name__ == "__main__":
    main()
