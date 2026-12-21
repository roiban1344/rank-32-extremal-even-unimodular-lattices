"""Collect fixed components of type 3-(6,20)-6 from verified ambient actions."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from sympy import Matrix, eye


def sources(public):
    w = json.loads((public / "certificates/general-part-witnesses.json").read_text())
    j = json.loads((public / "certificates/general-part-identification.json").read_text())
    labels = {i: label for i, label, _ in w["database_sources"]}
    labels.update({i: row["label"] for row in j["classes"] for i in row["list_entries"]})
    targets = defaultdict(set)
    orders = {}
    for row in w["records"]:
        for pair in row["pair_rows"]:
            if pair[2] == "3-6-20-6":
                label = labels[row["item"]]
                orders[label] = row["aut"]
                targets[label].add(pair[4])
    return orders, targets


def recover(public, row, order, centers, counter):
    from component_groups import make_checks, shell
    from recover_components import conjugates, matrix_power

    pilot, reduction = make_checks(public)
    verify_p2 = runpy.run_path(str(public / "verify/verify_p2.py"))
    require, multiply = pilot["require"], pilot["checked_matmul"]
    G = Matrix(row["gram_unpacked"])
    require(G.det() == 1 and all(G[i, i] % 2 == 0 for i in range(32))
            and not len(shell(G, 2, pilot, reduction, counter)), "Invalid source Gram")
    generators = np.asarray(row["generators"], dtype=np.int64).reshape(-1, 32, 32)
    inverse = np.asarray([verify_p2["inverse_integer"](g.tolist()) for g in generators], dtype=np.int64)
    identity = np.eye(32, dtype=np.int64)
    rng = np.random.default_rng(20261222)
    walk = identity
    prime_to_three = order
    while prime_to_three % 3 == 0:
        prime_to_three //= 3
    seen = set()
    found = []
    check_center = len(centers) > 1
    for i in range(len(generators) + 15000):
        if i < len(generators):
            sample = generators[i]
        else:
            for _ in range(5):
                walk = multiply(walk, generators[rng.integers(len(generators))])
            sample = walk
        h = matrix_power(sample, prime_to_three, identity, multiply)
        for _ in range(10):
            cube = matrix_power(h, 3, identity, multiply)
            if np.array_equal(cube, identity):
                break
            h = cube
        else:
            continue
        a = (h - identity) % 3
        if h.tobytes() in seen or h.trace() != 14 or pilot["rank_mod3"](Matrix((a @ a % 3).tolist())) != 6:
            continue
        if check_center:
            orbit = conjugates(h, generators, inverse, multiply, order)
            seen.update(orbit)
            center, rem = divmod(order, len(orbit))
            if rem or center not in centers:
                continue
        else:
            center = next(iter(centers))
        H = Matrix(h.tolist())
        require(H**3 == eye(32) and H.T * G * H == G, "Invalid source action")
        F = pilot["integral_kernel"](H - eye(32))
        Z = pilot["integral_kernel"](H**2 + H + eye(32))
        Q, D = F.T * G * F, Z.T * G * Z
        basis = F.row_join(Z)
        require((F.cols, Z.cols) == (20, 12) and Q.det() == D.det() == abs(basis.det()) == 3**6
                and all(x.is_Integer for x in 3 * basis.inv()), "Incorrect fixed and moving components")
        found.append({"source": row["label"], "center_hint": center, "gram": Q.tolist(),
                      "moving_gram": D.tolist(), "moving_action": Z.gauss_jordan_solve(H * Z)[0].tolist(),
                      "gluing_numerators": (3 * basis.inv()).tolist()})
        centers = centers - {center}
        if not centers:
            return found
    raise ValueError(f"{row['label']}: no source action for some hints")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("database", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    sys.path.insert(0, str(args.public.resolve() / "verify/prime3_12_8"))
    from recover_components import read_rows

    database = runpy.run_path(str(args.public / "verify/verify_database.py"))
    orders, targets = sources(args.public)
    rows = read_rows(args.database, orders, database)
    tasks = []
    for label in sorted(orders, key=lambda x: (orders[x], x)):
        row = rows[label]
        row["gram_unpacked"] = database["unpack"](row["gram"])
        tasks.append((row, orders[label], targets[label]))
    output = []
    with ProcessPoolExecutor(args.workers) as pool:
        for recovered in pool.map(recover, [args.public] * len(tasks), *(list(x) for x in zip(*tasks)),
                                  [args.enumerator.resolve()] * len(tasks)):
            output.extend(recovered)
            for row in recovered:
                print(row["source"], row["center_hint"], flush=True)
            args.output.write_text(json.dumps(output, default=int) + "\n")
    print(len(output), "verified fixed-component witnesses", flush=True)


if __name__ == "__main__":
    main()
