"""Exact isometry and unitary-group checks for the recovered components."""

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
from pathlib import Path
import runpy
import subprocess

import numpy as np
from sympy import GF, Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices import DomainMatrix


class SearchLimit(Exception):
    """Restart a bucket with more vectors when the smaller graph is costly."""


def pivots(points):
    transpose = Matrix(points.T.tolist())
    domain = DomainMatrix.from_Matrix(transpose).convert_to(GF(101))
    _, columns = domain.rref()
    if len(columns) == points.shape[1]:
        return list(columns)
    return list(transpose.rref()[1])


def shell(gram, bound, pilot, reduction, counter):
    T = reduction(gram)
    reduced = T * gram * T.T
    data = pilot["integer_ldlt"](reduced.tolist(), int(reduced.det()))
    if counter is None:
        half = np.asarray(list(pilot["enumerate_short"](data, bound)), dtype=np.int64)
    else:
        minors, upper = data
        n = gram.rows
        payload = [(n, bound), minors, *(row[i + 1:] for i, row in enumerate(upper))]
        stdin = "\n".join(" ".join(map(str, row)) for row in payload) + "\n"
        result = subprocess.run([str(counter)], input=stdin, capture_output=True, text=True)
        if result.returncode == 0:
            half = np.fromstring(result.stdout, sep=" ", dtype=np.int64).reshape(-1, n)
        else:
            half = np.asarray(list(pilot["enumerate_short"](data, bound)), dtype=np.int64)
    if half.size == 0:
        return np.empty((0, gram.rows), dtype=np.int64)
    vectors = pilot["checked_matmul"](half, np.asarray(T.tolist(), dtype=np.int64))
    return np.concatenate((vectors, -vectors))


def marked_graph(row, pilot, reduction, counter, shell_mode="smallest", dual_bound=4):
    require, multiply = (pilot[k] for k in ("require", "checked_matmul"))
    G, h = Matrix(row["gram"]), Matrix(row["action"])
    require(G.det() == 3**row.get("determinant_exponent", 8)
            and h.T * G * h == G and h**2 + h + eye(24) == Matrix.zeros(24),
            "Invalid Eisenstein lattice")
    dual = 3 * G.inv()
    require(all(x.is_Integer for x in dual), "Discriminant is not 3-elementary")
    primal_shell = 3 * shell(G, 4, pilot, reduction, counter)
    dual_vectors = shell(dual, dual_bound, pilot, reduction, counter)
    dual_shell = multiply(dual_vectors, np.asarray(dual.tolist(), dtype=np.int64)) if len(dual_vectors) else dual_vectors
    union = np.unique(np.concatenate((primal_shell, dual_shell)), axis=0)
    if shell_mode == "primal":
        candidates = [primal_shell]
    elif shell_mode == "both":
        candidates = [union]
    else:
        candidates = [primal_shell, dual_shell, union]
    for vectors in sorted(candidates, key=len):
        if len(vectors) and len(pivots(vectors)) == 24:
            break
    else:
        extra = shell(dual, 6, pilot, reduction, counter)
        if len(extra):
            extra = multiply(extra, np.asarray(dual.tolist(), dtype=np.int64))
        vectors = np.unique(np.concatenate((primal_shell, extra)), axis=0)
        require(len(pivots(vectors)) == 24, "The chosen shells do not span")
    gram = np.asarray(G.tolist(), dtype=np.int64)
    GW = multiply(vectors, gram)
    edges = 4 * multiply(GW, vectors.T)
    residues = vectors % 3
    _, classes, counts = np.unique(residues, axis=0, return_inverse=True, return_counts=True)
    edges += 2 * (classes[:, None] == classes)
    lookup = {x.tobytes(): i for i, x in enumerate(vectors)}
    images = multiply(vectors, np.asarray(h.T.tolist(), dtype=np.int64))
    for i, y in enumerate(images):
        edges[i, lookup[y.tobytes()]] += 1
    low, high = int(edges.min()), int(edges.max())
    width = high - low + 1
    histogram = np.empty((len(vectors), width), dtype=np.int64)
    for lo in range(0, len(vectors), 128):
        hi = min(lo + 128, len(vectors))
        keys = edges[lo:hi] - low + width * np.arange(hi - lo)[:, None]
        histogram[lo:hi] = np.bincount(keys.ravel(), minlength=(hi - lo) * width).reshape(hi - lo, width)
    initial = np.column_stack((edges.diagonal(), counts[classes], histogram))
    signatures, colors, sizes = np.unique(initial, axis=0, return_inverse=True, return_counts=True)
    # Use whole invariant color classes until their vectors span. This keeps
    # the exact isometry search small without imposing choices of coordinates.
    keep = np.ones(len(vectors), dtype=bool)
    if shell_mode != "primal":
        keep[:] = False
        for color in sorted(range(len(sizes)), key=lambda i: (sizes[i], i)):
            keep |= colors == color
            if int(keep.sum()) >= 24 and len(pivots(vectors[keep])) == 24:
                break
    digest = hashlib.sha256()
    digest.update(np.column_stack((signatures, sizes)).astype("<i8").tobytes())
    colors = np.unique(colors[keep], return_inverse=True)[1]
    vectors, edges = vectors[keep], edges[np.ix_(keep, keep)]
    colors, _, trace = pilot["refine"](edges - edges.min(), colors)
    for key, counts_ in trace:
        digest.update(key)
        digest.update(np.asarray(counts_, dtype="<i8").tobytes())
    fingerprint = (len(vectors), low, high, digest.hexdigest())
    return G, h, vectors, edges, colors, fingerprint


def refinement_tables(edges, width):
    rng = np.random.default_rng(0)
    edge_tags = rng.bit_generator.random_raw(width)
    color_tags = rng.bit_generator.random_raw(len(edges))
    return edge_tags[edges], color_tags


def split(edges, width, tables, colors, anchor, expected=None):
    keys = (colors * width + edges[:, anchor]) * width + edges[anchor, :]
    keys[anchor] = -1
    signatures, refined, counts = np.unique(keys, return_inverse=True, return_counts=True)
    trace = []
    weights, tags = tables
    while True:
        if expected is not None:
            i = len(trace)
            if i >= len(expected) or not all(np.array_equal(a, b) for a, b in
                                              zip((signatures, counts), expected[i], strict=True)):
                return None
        trace.append((signatures, counts))
        previous = len(counts)
        if previous == len(refined):
            break
        # The unsigned sum is invariant under relabeling vertices. A hash
        # collision only merges cells; every candidate still faces the
        # exact Gram and integral extension checks.
        summary = weights @ tags[refined]
        signatures, refined, counts = np.unique(
            np.column_stack((refined.astype(np.uint64), summary)), axis=0, return_inverse=True, return_counts=True)
        if len(counts) == previous:
            break
    if expected is not None and len(trace) != len(expected):
        return None
    return refined, counts, trace


def reference(graph):
    _, _, vectors, raw, colors, _ = graph
    edges = raw - raw.min()
    width = int(edges.max()) + 1
    tables = refinement_tables(edges, width)
    counts = np.bincount(colors)
    states = []
    rows = pivots(vectors)
    basis = Matrix(vectors[rows].tolist())
    denominator = abs(int(basis.det()))
    numerator = np.asarray((denominator * basis.inv()).tolist(), dtype=np.int64)
    while len(counts) < len(vectors):
        label = min(np.flatnonzero(counts > 1), key=lambda k: (counts[k], k))
        cell = np.flatnonzero(colors == label)
        next_colors, next_counts, trace = split(edges, width, tables, colors, cell[0])
        indices = np.flatnonzero(next_counts[next_colors] == 1)
        matrix = Matrix(vectors[indices].tolist())
        independent = matrix.T.rref()[1]
        indices = indices[list(independent)]
        image = matrix[list(independent), :]
        # The columns of H span the image of Z^24 under these rows. The
        # rows of H^-1 image therefore generate the full integral lattice
        # in their rational span. Any extension must preserve integrality
        # on these rows already, even before the full basis is fixed.
        H = hermite_normal_form(image)
        divisor = abs(int(H.det()))
        transform = np.asarray((divisor * H.inv()).tolist(), dtype=np.int64)
        states.append((colors, cell, trace, next_colors[indices], divisor, transform))
        colors, counts = next_colors, next_counts
    return edges, width, colors, states, rows, denominator, numerator


def transporter(source, prepared, target, pilot, limit=None):
    source_gram, source_action, _, source_raw, _, _ = source
    target_gram, target_action, points, raw, _, _ = target
    edges, width, final, states, rows, denominator, numerator = prepared
    target_edges = raw - source_raw.min()
    multiply = pilot["checked_matmul"]
    if source_gram.det() != target_gram.det():
        return lambda *_: None
    if target_edges.min() < 0 or target_edges.max() >= width:
        return lambda *_: None
    tables = refinement_tables(target_edges, width)
    source_gram, target_gram, source_action, target_action = (
        np.asarray(m.tolist(), dtype=np.int64) for m in (source_gram, target_gram, source_action, target_action))
    visits = 0

    def find(colors, depth=0, anchor=None):
        nonlocal visits
        visits += 1
        if limit is not None and visits > limit:
            raise SearchLimit
        if anchor is not None:
            _, _, trace, labels, divisor, transform = states[depth]
            partition = split(target_edges, width, tables, colors, anchor, trace)
            if partition is None:
                return None
            colors, counts, _ = partition
            targets = np.empty(len(counts), dtype=np.int64)
            targets[colors] = np.arange(len(colors))
            if np.any(multiply(transform, points[targets[labels]]) % divisor):
                return None
            depth += 1
        if depth == len(states):
            if len(np.unique(colors)) != len(points):
                return None
            perm = np.argsort(colors)[final]
            if not np.array_equal(edges, target_edges[np.ix_(perm, perm)]):
                return None
            matrix = multiply(numerator, points[perm[rows]])
            if np.any(matrix % denominator):
                return None
            T = (matrix // denominator).T
            # The two Gram determinants agree, so an integral isometry
            # passing this equality has determinant ±1.
            if not np.array_equal(multiply(T.T, multiply(target_gram, T)), source_gram) or not np.array_equal(
                    multiply(T, source_action), multiply(target_action, T)):
                return None
            return perm, Matrix(T.tolist())
        reference_colors, cell, *_ = states[depth]
        for b in np.flatnonzero(colors == reference_colors[cell[0]]):
            match = find(colors, depth, b)
            if match is not None:
                return match
        return None

    return find


def unitary_group(graph, pilot, prepared=None, limit=None):
    if prepared is None:
        prepared = reference(graph)
    states = prepared[3]
    find = transporter(graph, prepared, graph, pilot, limit)
    generators = []

    def orbit(a):
        seen = {int(a)}
        queue = [int(a)]
        for x in queue:
            for permutation, _ in generators:
                y = int(permutation[x])
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
        return seen

    order = 1
    for depth in reversed(range(len(states))):
        colors, cell, *_ = states[depth]
        live = orbit(cell[0])
        rejected = set()
        for b in cell:
            if int(b) in live or int(b) in rejected:
                continue
            match = find(colors, depth, b)
            if match is None:
                rejected.update(orbit(b))
            else:
                generators.append(match)
                live = orbit(cell[0])
        order *= len(live)
    return order, [T.tolist() for _, T in generators]


def make_checks(public):
    pilot = runpy.run_path(str(public / "verify/verify_prime3_pilot.py"))
    reduce = runpy.run_path(str(Path(__file__).with_name("recover_components.py")))["reduction"]
    return pilot, reduce


def fingerprint_task(public, row, counter, shell_mode="smallest", dual_bound=4):
    pilot, reduction = make_checks(public)
    return marked_graph(row, pilot, reduction, counter, shell_mode, dual_bound)[-1]


def group_task(public, row, counter):
    pilot, reduction = make_checks(public)
    graph = marked_graph(row, pilot, reduction, counter)
    order, generators = unitary_group(graph, pilot)
    return {**row, "unitary_order": order, "generators": generators, "vertices": len(graph[2])}


def check_bucket(public, rows, counter, shell_mode="smallest", dual_bound=4):
    if shell_mode == "smallest":
        try:
            return resolve_bucket(public, rows, counter, shell_mode, dual_bound, 10000)
        except SearchLimit:
            return resolve_bucket(public, rows, counter, "primal", dual_bound)
    return resolve_bucket(public, rows, counter, shell_mode, dual_bound)


def resolve_bucket(public, rows, counter, shell_mode, dual_bound, limit=None):
    pilot, reduction = make_checks(public)
    representatives = []
    output = []
    for row in rows:
        graph = marked_graph(row, pilot, reduction, counter, shell_mode, dual_bound)
        for source, prepared in representatives:
            find = transporter(source, prepared, graph, pilot, limit)
            if find(graph[4], 0) is not None:
                break
        else:
            prepared = reference(graph)
            representatives.append((graph, prepared))
            order, generators = unitary_group(graph, pilot, prepared, limit)
            output.append({**row, "unitary_order": order, "generators": generators, "vertices": len(graph[2])})
    return output


def classify(public, rows, pool, counter, shell_mode, dual_bound):
    buckets = defaultdict(list)
    for row, sig in zip(rows, pool.map(fingerprint_task, [public] * len(rows), rows, [counter] * len(rows),
                                      [shell_mode] * len(rows), [dual_bound] * len(rows)),
                        strict=True):
        buckets[sig].append(row)
    print("Fingerprint classes", len(buckets), "from", len(rows), flush=True)
    return list(buckets.values())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public_repo", type=Path)
    parser.add_argument("recovered", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--enumerator", type=Path)
    parser.add_argument("--shell-mode", choices=("smallest", "both", "primal"), default="smallest")
    parser.add_argument("--dual-bound", choices=(4, 6), type=int, default=4,
                        help="the norm bound for the normalized dual shell")
    parser.add_argument("--first-per-fingerprint", action="store_true",
                        help="certify one representative per fingerprint before resolving equal fingerprints")
    args = parser.parse_args()
    rows = json.loads(args.recovered.read_text())
    rows = [{**row, "witness_id": i} for i, row in enumerate(rows)]
    counter = args.enumerator.resolve() if args.enumerator is not None else None
    output = []
    with ProcessPoolExecutor(args.workers) as pool:
        buckets = classify(args.public_repo, rows, pool, counter, args.shell_mode, args.dual_bound)
        if args.first_per_fingerprint:
            buckets = [bucket[:1] for bucket in buckets]
        pending = [pool.submit(check_bucket, args.public_repo, bucket, counter, args.shell_mode, args.dual_bound)
                   for bucket in buckets]
        for job in as_completed(pending):
            results = job.result()
            output.extend(results)
            for result in results:
                print(result["source"], result["unitary_order"], "vertices", result["vertices"], flush=True)
            checkpoint = args.output.with_suffix(".tmp")
            checkpoint.write_text(json.dumps(sorted(output, key=lambda row: row["witness_id"]), default=int) + "\n")
            checkpoint.replace(args.output)
    print("Representatives", len(output), "from", len(rows), flush=True)


if __name__ == "__main__":
    main()
