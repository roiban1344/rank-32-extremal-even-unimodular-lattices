"""Find rootless fixed components whose normalized duals have roots."""

import argparse
import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form


def norm_eight(gram, pilot, reduction, counter, shell):
    points = shell(gram, 8, pilot, reduction, counter)
    matrix = np.asarray(gram.tolist(), dtype=np.int64)
    selected = np.zeros(len(points), dtype=bool)
    for start in range(0, len(points), 16384):
        chunk = points[start:start + 16384]
        selected[start:start + len(chunk)] = np.sum(chunk * pilot["checked_matmul"](chunk, matrix), axis=1) == 8
    return points[selected]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("public", type=Path)
    parser.add_argument("candidates", type=Path)
    parser.add_argument("enumerator", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--per-source", type=int, default=80)
    parser.add_argument("--prefilter", action="store_true",
                        help="exclude rooted neighbors using the complete primal norm-eight shell")
    args = parser.parse_args()
    public = args.public.resolve()
    sys.path[:0] = [str(public / "verify/prime3_12_8"), str(Path(__file__).resolve().parent)]
    from component_groups import make_checks, reference, shell, transporter, unitary_group
    from check_extremal_fixed import graph

    pilot, reduction = make_checks(public)
    require = pilot["require"]
    enum = args.enumerator.resolve()
    rows = json.loads(args.candidates.read_text())
    rows = sorted(rows, key=lambda r: (r["center_hint"] != 7776, -r["center_hint"]))
    rng = np.random.default_rng(20261223)
    found = []
    graphs = []
    for row in rows:
        Q = Matrix(row["gram"])
        D = 3 * Q.inv()
        array_D = np.asarray(D.tolist(), dtype=np.int64)
        candidates = norm_eight(D, pilot, reduction, enum, shell)
        rng.shuffle(candidates)
        if args.prefilter:
            # In the original primal coordinates the neighboring lattice is
            # {y/2 : y = 0 or Dv mod 2, and v^T y = 0 mod 4}. A new root
            # therefore comes from a primal norm-eight vector of parity Dv.
            powers = 2 ** np.arange(20, dtype=np.int64)
            points = norm_eight(Q, pilot, reduction, enum, shell)
            keys = (points % 2) @ powers
            permutation = np.argsort(keys)
            points, keys = points[permutation], keys[permutation]
            print(row["source"], len(points), "primal norm-eight vectors", flush=True)
        inspected = 0
        filtered = 0
        seen = set()
        for point in candidates:
            v = Matrix(point.tolist())
            a = v.T * D
            residue = v.applyfunc(lambda x: x % 2)
            key = tuple(residue), (a * ((v - residue) / 2))[0] % 2
            if key in seen:
                continue
            seen.add(key)
            if args.prefilter:
                parity = int((point @ array_D % 2) @ powers)
                lo, hi = np.searchsorted(keys, parity, side="left"), np.searchsorted(keys, parity, side="right")
                if np.any(points[lo:hi] @ point % 4 == 0):
                    filtered += 1
                    continue
            p = next(k for k, x in enumerate(a) if x % 2)
            B = eye(20)
            for k in range(20):
                B[p, k] = 2 if k == p else a[k] % 2
            T = hermite_normal_form((2 * B).row_join(v)) / 2
            ND = T.T * D * T
            F = 3 * ND.inv()
            require(abs(T.det()) == 1 and F.det() == 3**6 and all(x.is_Integer for x in F)
                    and all(F[i, i] % 2 == 0 for i in range(20)), "Neighbor is outside the fixed genus")
            inspected += 1
            if not len(shell(F, 2, pilot, reduction, enum)):
                require(len(shell(ND, 2, pilot, reduction, enum)) > 0, "Neighbor dual has no root")
                local = graph(ND, pilot, reduction, enum)
                for old in graphs:
                    if len(old[2]) == len(local[2]) and transporter(old, reference(old), local, pilot)(local[4]) is not None:
                        break
                else:
                    order, _ = unitary_group(local, pilot)
                    graphs.append(local)
                    found.append({"source": row["source"], "neighbor_vector": point.tolist(), "gram": F.tolist(),
                                  "normalized_dual": ND.tolist(), "fixed_order": order})
                    args.output.write_text(json.dumps(found, default=int) + "\n")
                    print("New non-extremal-only component", row["source"], order, flush=True)
                    if len(found) == 2:
                        return
            if inspected == args.per_source:
                break
        print(row["source"], "rooted by the prefilter", filtered, "neighbors tested", inspected,
              "new components", len(found), flush=True)
    raise ValueError(f"Found only {len(found)} of the two required components")


if __name__ == "__main__":
    main()
