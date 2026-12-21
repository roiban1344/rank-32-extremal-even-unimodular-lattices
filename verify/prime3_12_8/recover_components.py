"""Recover rootless Eisenstein components from released rank-32 Gram matrices."""

import argparse
from collections import defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import re
import runpy

import numpy as np
from sympy import Matrix, eye


TYPE = "3-12-8-8"


def read_rows(archive, labels, database):
    tar, members = database["open_asset"](archive)
    with tar:
        def payload(name):
            return tar.extractfile(members[name]).read()

        manifest = json.loads(payload("MANIFEST.json"))
        selected = defaultdict(list)
        for label, name, i in map(json.loads, gzip.decompress(payload("index.jsonl.gz")).splitlines()):
            if label in labels:
                selected[name].append((i, label))
        out = {}
        for name, requests in selected.items():
            packed = payload(name)
            if hashlib.sha256(packed).hexdigest() != manifest["files"][name]["sha256"]:
                raise ValueError(f"Unexpected contents of {name}")
            rows = gzip.decompress(packed).splitlines()
            for i, label in requests:
                row = json.loads(rows[i])
                if row["label"] != label or label in out:
                    raise ValueError("Database index mismatch or duplicate")
                out[label] = row
    if out.keys() != labels.keys():
        raise ValueError("A source row is absent from the database")
    return out


def matrix_power(matrix, exponent, identity, multiply):
    image = identity
    while exponent:
        if exponent % 2:
            image = multiply(image, matrix)
        exponent //= 2
        if exponent:
            matrix = multiply(matrix, matrix)
    return image


def sources(public):
    witness = json.loads((public / "certificates/general-part-witnesses.json").read_text())
    identification = json.loads((public / "certificates/general-part-identification.json").read_text())
    labels = {item: label for item, label, _ in witness["database_sources"]}
    labels.update({entry: row["label"] for row in identification["classes"] for entry in row["list_entries"]})
    candidates = defaultdict(set)
    hints = defaultdict(set)
    orders = {}
    for row in witness["records"]:
        for entry in row["pair_rows"]:
            if entry[2] != TYPE:
                continue
            data = re.fullmatch(r"12-8-8:(\d+)-(\d+)/(\d+)", entry[3])
            if data is None:
                raise ValueError("Missing or malformed C25 identifier")
            label = labels[row["item"]]
            orders[label] = row["aut"]
            i = int(data[2])
            hints[label].add((i, int(data[3]), entry[4]))
            candidates[i].add(label)
    by_label = {label: {i for i, _, _ in rows} for label, rows in hints.items()}
    missing = set(candidates)
    selected = {}
    while missing:
        i = min(missing)
        label = min(candidates[i], key=lambda a: (len(by_label[a] - missing), len(by_label[a]), orders[a], a))
        selected[label] = sorted(hints[label])
        missing.difference_update(by_label[label])
    return selected, {label: orders[label] for label in selected}


def reduction(gram):
    floating = np.linalg.cholesky(np.asarray(gram.tolist(), dtype=float))
    _, T = Matrix(np.rint(floating * 2**20).astype(np.int64).tolist()).lll_transform()
    if abs(T.det()) != 1:
        raise ValueError("Approximate reduction did not give a unimodular change")
    return T


def rootless(gram, pilot):
    T = reduction(gram)
    ldlt = pilot["integer_ldlt"]((T * gram * T.T).tolist(), int(gram.det()))
    return next(pilot["enumerate_short"](ldlt, 2), None) is None


def conjugates(matrix, generators, inverse, multiply, limit):
    frontier = [matrix]
    seen = {matrix.tobytes()}
    for x in frontier:
        for g, gi in zip(generators, inverse, strict=True):
            y = multiply(multiply(g, x), gi)
            key = y.tobytes()
            if key not in seen:
                seen.add(key)
                frontier.append(y)
                if len(frontier) > limit:
                    raise ValueError("A conjugacy orbit exceeded the supplied order")
    return seen


def candidate_actions(row, order, hints, pilot, p2, database):
    raw_gram = database["unpack"](row["gram"])
    gram = Matrix(raw_gram)
    if (not all(type(x) is int for x in row["gram"]) or any(gram[i, i] % 2 for i in range(32))
            or not database["positive_unimodular"](raw_gram) or not rootless(gram, pilot)):
        raise ValueError("The released representative is not rootless even unimodular")
    generators = np.asarray(row["generators"], dtype=np.int64).reshape(-1, 32, 32)
    inverse = np.asarray([p2["inverse_integer"](g.tolist()) for g in generators], dtype=np.int64)
    multiply = pilot["checked_matmul"]
    I = np.eye(32, dtype=np.int64)
    prime_to_three = order
    while prime_to_three % 3 == 0:
        prime_to_three //= 3
    rng = np.random.default_rng(20261222)
    walk = I
    inspected = set()
    # Use the center orders only to stop the search once the indicated number
    # of different conjugacy orbits has been reached. All matrices are checked
    # independently and the recovered components are classified by isometry.
    need = len({(z, coset) for z, coset, _ in hints})
    found = 0
    expected = {center for _, _, center in hints}
    for trial in range(len(generators) + 40000):
        if trial < len(generators):
            sample = generators[trial]
        else:
            for _ in range(5):
                walk = multiply(walk, generators[rng.integers(len(generators))])
            sample = walk
        action = matrix_power(sample, prime_to_three, I, multiply)
        if np.array_equal(action, I):
            continue
        for _ in range(10):
            cube = matrix_power(action, 3, I, multiply)
            if np.array_equal(cube, I):
                break
            action = cube
        else:
            continue
        if action.trace() != -4:
            continue
        for h in (action, multiply(action, action)):
            if h.tobytes() in inspected:
                continue
            a = (h - I) % 3
            if pilot["rank_mod3"](Matrix((a @ a % 3).tolist())) != 8:
                continue
            # A single source with one intended class needs no orbit search.
            center_hint = None
            if need > 1:
                orbit = conjugates(h, generators, inverse, multiply, order)
                inspected.update(orbit)
                if order % len(orbit) or order // len(orbit) not in expected:
                    continue
                center_hint = order // len(orbit)
            M = Matrix(h.tolist())
            if M**3 != eye(32) or M == eye(32) or M.T * gram * M != gram:
                raise ValueError("An invalid action was produced")
            F = pilot["integral_kernel"](M - eye(32))
            Z = pilot["integral_kernel"](eye(32) + M + M**2)
            G = Z.T * gram * Z
            if (F.cols, Z.cols, (F.T * gram * F).det(), G.det()) != (8, 24, 3**8, 3**8):
                raise ValueError("The recovered lattices have the wrong genus data")
            basis = F.row_join(Z)
            projections = 3 * basis.inv()
            if abs(basis.det()) != 3**8 or not all(x.is_Integer for x in projections):
                raise ValueError("Wrong gluing index or exponent")
            for projection in (projections[:8, :], projections[8:, :]):
                if pilot["rank_mod3"](projection) != 8:
                    raise ValueError("Wrong gluing projection")
            W = Z.gauss_jordan_solve(M * Z)[0]
            T = reduction(3 * G.inv())
            G = T.inv().T * G * T.inv()
            W = T * W * T.inv()
            if not all(t.is_Integer for t in G) or not all(t.is_Integer for t in W) or W.T * G * W != G:
                raise ValueError("The normalized component basis is inconsistent")
            yield {"source": row["label"], "gram": G.tolist(), "action": W.tolist(),
                   "center_hint": center_hint, "hints": hints, "trial": trial + 1}
            found += 1
            inspected.add(h.tobytes())
            if found == need:
                return
    raise ValueError(f"{row['label']}: found {found} order-three witnesses, expected {need}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_repo", type=Path)
    parser.add_argument("database", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    pilot = runpy.run_path(str(args.public_repo / "verify/verify_prime3_pilot.py"))
    p2 = runpy.run_path(str(args.public_repo / "verify/verify_p2.py"))
    database = runpy.run_path(str(args.public_repo / "verify/verify_database.py"))
    selected, orders = sources(args.public_repo)
    print(len(selected), "sources for", len({i for hints in selected.values() for i, _, _ in hints}), "recorded classes", flush=True)
    rows = read_rows(args.database, orders, database)
    components = []
    for label in sorted(orders, key=lambda key: (orders[key], key)):
        for row in candidate_actions(rows[label], orders[label], selected[label], pilot, p2, database):
            components.append(row)
            print(label, row["trial"], row["hints"], row["center_hint"], flush=True)
            args.output.write_text(json.dumps(components, default=int) + "\n")


if __name__ == "__main__":
    main()
