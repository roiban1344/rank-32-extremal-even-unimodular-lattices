"""公開 P2 の二つの Gram から P1 の位数3の一型を検算する。"""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import isqrt, prod
from pathlib import Path
import runpy

import numpy as np
from sympy import GF, Matrix, ZZ, eye
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp
from sympy.polys.matrices import DomainMatrix


ROOT = Path(__file__).resolve().parents[1]
LABELS = {
    "32.23328.1": (3, 4),
    "32.839808.1": (1, 3),
}
TYPE = "3-(9,14)-7"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def integer_ldlt(gram, determinant):
    """Fraction-free symmetric elimination with positive leading minors."""
    dimension = len(gram)
    require(gram == list(map(list, zip(*gram))), "Gram 行列が対称でない")
    require(all(gram[i][i] % 2 == 0 for i in range(dimension)), "格子が偶でない")
    upper = [row[:] for row in gram]
    minors = [1]
    for i in range(dimension):
        pivot = upper[i][i]
        require(pivot > 0, "Gram 行列が正定値でない")
        for j in range(i + 1, dimension):
            for k in range(i + 1, dimension):
                entry = pivot * upper[j][k] - upper[i][j] * upper[i][k]
                upper[j][k], remainder = divmod(entry, minors[-1])
                require(remainder == 0, "分数なし消去の割り切れ方が不正")
        minors.append(pivot)
    require(minors[-1] == determinant, "Gram 行列式が不一致")
    return minors, upper


def enumerate_short(data, bound):
    """Enumerate one vector per opposite pair, omitting zero, using exact bounds."""
    minors, upper = data
    vector = [0] * len(upper)

    def visit(i, budget, nonzero):
        if i < 0:
            if nonzero:
                yield tuple(vector)
            return
        offset = sum(a * x for a, x in zip(upper[i][i + 1:], vector[i + 1:], strict=True))
        pivot = minors[i + 1]
        scaled_budget = budget * minors[i]
        radius = isqrt(scaled_budget)
        lower = -((radius + offset) // pivot)
        if not nonzero:
            # The last nonzero coordinate is positive for the chosen sign.
            lower = max(lower, 0)
        for coordinate in range(lower, (radius - offset) // pivot + 1):
            vector[i] = coordinate
            remaining, remainder = divmod(scaled_budget - (offset + pivot * coordinate)**2, pivot)
            require(remainder == 0 and remaining >= 0, "短ベクトルの探索境界が不正")
            yield from visit(i - 1, remaining, nonzero or coordinate != 0)

    yield from visit(len(upper) - 1, minors[-1] * bound, False)


def discriminant_group_order():
    """Count orthonormal bases for a quadratic space of dimension 7 over GF(3)."""
    # In odd dimension the two discriminant square classes differ by scaling,
    # which preserves the orthogonal group. Use a form with all diagonal entries 1.
    counts = [1, 2, 0]
    order = counts[1]
    for _ in range(1, 7):
        counts = [counts[a] + 2 * counts[(a - 1) % 3] for a in range(3)]
        order *= counts[1]
    return order


def max_absolute_entry(matrix):
    return max(int(matrix.max()), -int(matrix.min()))


def checked_matmul(a, b):
    # 入力の最大絶対値だけから、積和の int64 幅を検査する。
    bound = a.shape[-1] * max_absolute_entry(a) * max_absolute_entry(b)
    require(bound <= np.iinfo(np.int64).max, "int64 の積和を超える")
    return a @ b


def generated_group(row, verify, rng):
    G = verify["mat"](row["gram"])
    gens = [verify["mat"](g) for g in row["generators"]]
    pr = row["presentation"]
    require(pr["kind"] == "pc", "P2 補題2.1 の表示が必要")
    require(all(verify["is_int_matrix"](g) for g in row["generators"] + pr["generators"]), "生成元が非整数")
    Ginv = verify["inverse_integer"](G)
    pc = verify["check_pc"](row, G, Ginv, gens, pr)
    require(all(pc[key] for key in ("preserve", "shape", "holds", "words")), "表示または行列が不整合")

    # 正規形の全候補が一つの行ベクトルに相異なる像を与えれば、上界に達する。
    seed = rng.integers(0, 101, size=(1, 32), dtype=np.int64)
    images = seed
    for g, order in zip(pr["generators"], pr["relative_orders"], strict=True):
        powers = [images]
        reduced = np.asarray(g, dtype=np.int64) % 101
        for _ in range(1, order):
            powers.append(checked_matmul(powers[-1], reduced) % 101)
        images = np.concatenate(powers)
    keys = np.ascontiguousarray(images.astype("uint8")).view("V32").ravel()
    order = len(np.unique(keys))
    require(order == len(images) == pc["bound"], "正規形の位数の上界と下界が不一致")
    return G, verify["Group"](G, Ginv, pr["generators"]), order, seed[0].tolist()


def shell_orbits(shell, generators, orbit_labels=None):
    lookup = {row.tobytes(): i for i, row in enumerate(shell)}
    require(len(lookup) == len(shell), "最小殻に重複がある")
    unseen = set(lookup)
    for i, row in enumerate(shell):
        key = row.tobytes()
        if key not in unseen:
            continue
        unseen.remove(key)
        if orbit_labels is not None:
            orbit_labels[i] = i
        todo = shell[i:i + 1]
        size = 1
        while len(todo):
            found = []
            for g in generators:
                for image in checked_matmul(todo, g):
                    k = image.tobytes()
                    require(k in lookup, "作用が最小殻を保たない")
                    if k in unseen:
                        unseen.remove(k)
                        if orbit_labels is not None:
                            orbit_labels[lookup[k]] = i
                        found.append(image)
            todo = np.asarray(found, dtype=np.int64)
            size += len(found)
        yield i, size
    require(not unseen, "最小殻の軌道が不足")


def local_gram(shell, dual, i):
    selected = checked_matmul(dual, shell[i]) == 2
    return shell[selected], checked_matmul(dual[selected], shell[selected].T)


def triangle_incidence(gram):
    adjacency = gram == 2
    masks = [int.from_bytes(bits, "little") for bits in np.packbits(adjacency, axis=1, bitorder="little")]
    edges = zip(*np.where(np.triu(adjacency, k=1)))
    incidence = [0] * len(gram)
    for i, j in edges:
        common = (masks[i] & masks[j]).bit_count()
        incidence[i] += common
        incidence[j] += common
    require(all(x % 2 == 0 for x in incidence), "三角形の頂点への付随数が不整合")
    return np.asarray(incidence, dtype=np.int64) // 2


def refine(edges, colors, expected=None):
    trace = []
    while True:
        previous = int(colors.max()) + 1
        pairs = edges * previous + colors
        signatures = np.ascontiguousarray(np.column_stack((colors, np.sort(pairs, axis=1))), dtype=np.int32)
        keys = signatures.view(np.dtype((np.void, signatures.strides[0]))).ravel()
        unique, colors, counts = np.unique(keys, return_inverse=True, return_counts=True)
        if expected is not None or len(counts) < len(edges):
            # ハッシュの不一致は同じ分割でないことの証拠。葉の判定では元の Gram を比較する。
            fingerprint = hashlib.sha256(unique).digest(), tuple(counts.tolist())
            if expected is not None and (len(trace) >= len(expected) or fingerprint != expected[len(trace)]):
                return None
            trace.append(fingerprint)
        if len(counts) == previous or len(counts) == len(edges):
            if expected is not None and len(trace) != len(expected):
                return None
            return colors, counts, trace


def reference_chain(gram, incidence):
    """根付き Gram グラフの分割を細分し、選んだ頂点を順に固定する。"""
    _, colors = np.unique(incidence, return_inverse=True)
    edges = gram - gram.min()
    chain = []
    while True:
        colors, counts, trace = refine(edges, colors)
        if len(counts) == len(gram):
            return edges, chain, colors
        # この時点で固定した頂点を保つ自己同型は、同じセル内にしか点を送れない。
        label = min((int(k) for k in np.flatnonzero(counts > 1)), key=lambda k: (counts[k], k))
        chain.append((label, int(counts[label]), trace))
        colors[np.flatnonzero(colors == label)[0]] = len(counts)


def exact_root_stabilizer(local, gram, incidence):
    """根の近傍の全等長置換を検査し、整数格子に伸びるものを数える。"""
    edges, chain, reference = reference_chain(gram, incidence)
    # 最終段の照合では分割の指紋を使わず、相異なる色が決める置換を検査する。
    mod_basis = DomainMatrix.from_Matrix(Matrix(local.T.tolist())).convert_to(GF(3))
    _, pivots = mod_basis.rref()
    require(len(pivots) == local.shape[1], "近傍が有理ベクトル空間を張らない")
    basis = Matrix(local[list(pivots)].tolist())
    denominator = abs(int(basis.det()))
    numerator = np.asarray((denominator * basis.inv()).tolist(), dtype=np.int64)
    _, colors = np.unique(incidence, return_inverse=True)
    visits = 0

    def visit(colors, depth):
        nonlocal visits
        visits += 1
        if depth == len(chain):
            refined, counts, _ = refine(edges, colors)
            if len(counts) != len(local):
                return 0
            permutation = np.argsort(refined)[reference]
            if not np.array_equal(gram, gram[np.ix_(permutation, permutation)]):
                return 0
            image = local[permutation[list(pivots)]]
            return int(np.all(checked_matmul(numerator, image) % denominator == 0))
        label, _, trace = chain[depth]
        result = refine(edges, colors, trace)
        if result is None:
            return 0
        refined, counts, _ = result
        total = 0
        for i in np.flatnonzero(refined == label):
            anchored = refined.copy()
            anchored[i] = len(counts)
            total += visit(anchored, depth + 1)
        return total

    return visit(colors, 0), visits


def rank_mod3(matrix):
    return DomainMatrix.from_Matrix(matrix).convert_to(GF(3)).rank()


def certified_type(row, G, group, order, multiply):
    a, e = LABELS[row["label"]]
    h = group.power(a, e)
    columns = Matrix(h).T
    I = eye(32)
    require(columns != I and columns**3 == I and columns.trace() == 5, "位数3の証人が不正")
    conjugates = [h]
    seen = {h}
    for x in conjugates:
        for g, inverse in zip(group.m, group.inv, strict=True):
            y = multiply(multiply(g, x), inverse)
            if y not in seen:
                seen.add(y)
                conjugates.append(y)
    q, rem = divmod(order, len(seen))
    require(rem == 0, "共役類の大きさが生成群位数を割らない")

    G = Matrix(G)
    fixed = integral_kernel(columns - I)
    moving = integral_kernel(I + columns + columns**2)
    require((fixed.cols, moving.cols) == (14, 18), "成分の階数が不一致")
    fixed_gram = fixed.T * G * fixed
    moving_gram = moving.T * G * moving
    require(fixed.T * G * moving == Matrix.zeros(14, 18), "成分が直交しない")
    change = fixed.row_join(moving)
    dets = [int(fixed_gram.det()), int(moving_gram.det())]
    index = abs(int(change.det()))
    require(dets == [3**7, 3**7] and index == 3**7, "判別式の位数または貼り合わせの指数が不一致")

    # Z^32 の標準基底の F⊕K 座標から、実際の剰余類のグラフを読む。
    quotient = 3 * change.inv()
    require(all(x.is_Integer for x in quotient), "貼り合わせの指数群の指数が3を超える")
    require(rank_mod3(quotient) == rank_mod3(quotient[:14, :]) == rank_mod3(quotient[14:, :]) == 7,
            "各判別群への射影が同型にならない")
    summary = {
        "witness_pc_index": a,
        "witness_power": e,
        "fixed_rank": fixed.cols,
        "moving_rank": moving.cols,
        "component_determinants": dets,
        "gluing_index": index,
        "class_size_in_generated_group": len(seen),
        "centralizer_order_in_generated_group": q,
        "inverse_conjugate_in_generated_group": group.power(a, 2 * e) in seen,
    }
    return summary, [component_data(basis, G, columns) for basis in (fixed, moving)]


def integral_kernel(matrix):
    diagonal, left, right = smith_normal_decomp(matrix, domain=ZZ)
    require(left * matrix * right == diagonal, "Smith 変換が不一致")
    require(abs(left.det()) == abs(right.det()) == 1, "Smith 変換が非ユニモジュラー")
    rank = sum(diagonal[i, i] != 0 for i in range(diagonal.rows))
    basis = right[:, rank:]
    require(matrix * basis == Matrix.zeros(matrix.rows, basis.cols), "整数核の基底が不正")
    return basis


def component_data(basis, G, action):
    reduced = hermite_normal_form(basis).T.lll().T
    change = basis.gauss_jordan_solve(reduced)[0]
    require(all(x.is_Integer for x in change) and abs(change.det()) == 1, "成分の基底変換が不正")
    on_component = reduced.gauss_jordan_solve(action * reduced)[0]
    require(all(x.is_Integer for x in on_component), "成分上の作用が非整数")
    return reduced, reduced.T * G * reduced, on_component


def component_graph(gram, action, determinant=3**7):
    data = integer_ldlt(gram.tolist(), determinant)
    half = np.asarray(list(enumerate_short(data, 4)), dtype=np.int64)
    shell = np.concatenate((half, -half))
    gram_rows = checked_matmul(shell, np.asarray(gram.tolist(), dtype=np.int64))
    edges = 2 * checked_matmul(gram_rows, shell.T)
    lookup = {row.tobytes(): i for i, row in enumerate(shell)}
    for i, image in enumerate(checked_matmul(shell, np.asarray(action.T.tolist(), dtype=np.int64))):
        edges[i, lookup[image.tobytes()]] += 1
    return shell, edges


def component_isometry(first, second):
    basis_a, gram_a, h_a = first
    basis_b, gram_b, h_b = second
    source, edges_a = component_graph(gram_a, h_a)
    target, edges_b = component_graph(gram_b, h_b)
    require(len(source) == len(target), "成分の殻の大きさが不一致")
    colors = np.zeros(len(source), dtype=np.int64)
    edges_a_shifted, chain, reference = reference_chain(edges_a, colors)
    edges_b_shifted = edges_b - edges_a.min()
    domain = DomainMatrix.from_Matrix(Matrix(source.T.tolist())).to_field()
    _, pivots = domain.rref()
    require(len(pivots) == gram_a.rows, "四殻が成分の有理空間を張らない")
    inverse_basis = Matrix(source[list(pivots)].tolist()).inv()

    def visit(colors, depth):
        if depth == len(chain):
            refined, counts, _ = refine(edges_b_shifted, colors)
            if len(counts) != len(target):
                return None
            permutation = np.argsort(refined)[reference]
            if not np.array_equal(edges_a_shifted, edges_b_shifted[np.ix_(permutation, permutation)]):
                return None
            T = (inverse_basis * Matrix(target[permutation[list(pivots)]].tolist())).T
            if not all(x.is_Integer for x in T) or abs(T.det()) != 1:
                return None
            require(T.T * gram_b * T == gram_a and T * h_a == h_b * T, "成分を結ぶ整数等長写像が不整合")
            return T
        label, _, trace = chain[depth]
        result = refine(edges_b_shifted, colors, trace)
        if result is None:
            return None
        refined, counts, _ = result
        for i in np.flatnonzero(refined == label):
            anchored = refined.copy()
            anchored[i] = len(counts)
            candidate = visit(anchored, depth + 1)
            if candidate is not None:
                return candidate
        return None

    T = visit(colors, 0)
    require(T is not None, "成分を結ぶ整数等長写像が得られない")
    return {key: [[int(x) for x in row] for row in M.tolist()] for key, M in (
        ("source_basis", basis_a), ("target_basis", basis_b), ("map", T))}


def verify_lattice(row, verify, rng):
    label, raw = row["label"], row["gram"]
    require(verify["is_int_matrix"](raw), "Gram が非整数")
    data = integer_ldlt(raw, 1)
    require(next(enumerate_short(data, 2), None) is None, "根を検出した")
    half = np.asarray(list(enumerate_short(data, 4)), dtype=np.int64)
    require(len(half) == 73440, "最小直線の個数が不一致")
    shell = np.concatenate((half, -half))
    dual = checked_matmul(shell, np.asarray(raw, dtype=np.int64))
    require(32 * max_absolute_entry(shell) * max_absolute_entry(dual) <= np.iinfo(np.int64).max,
            "ノルムの積和が int64 を超える")
    require(np.all((shell * dual).sum(axis=1) == 4), "最小殻にノルム4以外のベクトルがある")
    G, group, subgroup_order, seed = generated_group(row, verify, rng)
    generators = np.asarray(group.m, dtype=np.int64)
    profile = Counter()
    orbit_data = []
    orbit_labels = np.empty(len(shell), dtype=np.int64)
    orbits = list(shell_orbits(shell, generators, orbit_labels))
    global_triangles = np.empty(len(shell), dtype=np.int64)
    for i, size in orbits:
        local, gram = local_gram(shell, dual, i)
        incidence = triangle_incidence(gram)
        signature, rem = divmod(int(incidence.sum()), 3)
        require(rem == 0, "三角形の頂点数の和が3で割り切れない")
        profile[signature] += size
        global_triangles[orbit_labels == i] = signature
        orbit_data.append((i, signature, incidence))

    # 根付きグラフの安定化群を上から抑え、根の候補は全最小殻の不変量から抑える。
    upper = None
    best = None
    for i, signature, incidence in sorted(orbit_data, key=lambda r: (profile[r[1]], r[0])):
        local, gram = local_gram(shell, dual, i)
        if rank_mod3(Matrix(local.tolist())) != 32:
            continue
        neighbors = checked_matmul(dual, shell[i]) == 2
        colors = np.unique(np.column_stack((incidence, global_triangles[neighbors])),
                           axis=0, return_inverse=True)[1]
        _, chain, _ = reference_chain(gram, colors)
        factors = [factor for _, factor, _ in chain]
        guess = profile[signature] * prod(factors)
        require(guess >= subgroup_order, "全群の上界が生成群の位数を下回る")
        if upper is None or guess < upper["order"]:
            upper = {"root": shell[i].tolist(), "order": guess,
                     "root_candidates": profile[signature], "root_stabilizer_factors": factors}
            best = local, gram, colors
        if guess == subgroup_order:
            break
    require(upper is not None, "根付きグラフで有効な全群の上界が得られない")
    if upper["order"] > subgroup_order:
        print(label, "provisional bound", upper["order"], "checking the root stabilizer", flush=True)
        stabilizer, visits = exact_root_stabilizer(*best)
        tightened = upper["root_candidates"] * stabilizer
        require(subgroup_order <= tightened <= upper["order"], "根付きの厳密な上界が不整合")
        upper.update(order=tightened, integral_root_stabilizer=stabilizer, stabilizer_search_nodes=visits)
    result = {"label": label, "rootless": True, "norm4_witness": half[0].tolist(),
              "minimal_vectors": len(shell), "generated_group_order": subgroup_order,
              "normal_form_vector_mod_101": seed, "lattice_automorphism_upper_bound": upper,
              "full_group_verified": subgroup_order == upper["order"],
              "minimal_vector_orbit_sizes_in_generated_group": sorted(size for _, size, _ in orbit_data),
              "local_triangle_profile": sorted(profile.items())}
    type_summary, components = certified_type(row, G, group, subgroup_order, verify["matmul"])
    result.update(type_summary)
    print(label, "generated", subgroup_order, "upper bound", upper["order"], "centralizer",
          result["centralizer_order_in_generated_group"], flush=True)
    return result, components


def compute():
    require(__debug__, "検査を有効にして実行する")
    verify = runpy.run_path(str(ROOT / "verify/verify_p2.py"))
    rng = np.random.default_rng(20261221)
    with (ROOT / "data/largest-groups.jsonl").open() as stream:
        rows = [r for r in map(json.loads, stream) if r["label"] in LABELS]
    rows.sort(key=lambda r: r["aut"])
    require(len(rows) == len(LABELS) and {r["label"] for r in rows} == LABELS.keys(), "対象ラベルの集合が不一致")
    checked = [verify_lattice(row, verify, rng) for row in rows]
    results, components = zip(*checked, strict=True)
    require(results[0]["local_triangle_profile"] != results[1]["local_triangle_profile"], "非等長性の証拠が得られない")

    cert = json.loads((ROOT / "certificates/odd-prime-masses.json").read_text())
    case = next(t for t in cert["types"] if t["type"] == TYPE)
    pair, = case["pairs"]
    require((case["p"], case["z"], case["f"], case["s"]) == (3, 9, 14, 7), "位数3の型が不一致")
    centralizers = [r["centralizer_order_in_generated_group"] for r in results]
    require(sorted(centralizers) == sorted(pair["stabilizers"]), "C8 の安定化群位数と不一致")
    require(all(r["generated_group_order"] == row["aut"] for r, row in zip(results, rows, strict=True)),
            "公表された群位数と不一致")
    lhs = sum(Fraction(1, c) for c in centralizers)
    orthogonal_order = discriminant_group_order()
    require(orthogonal_order == case["order_O_q"], "判別形式の直交群位数が不一致")
    rhs = Fraction(orthogonal_order, int(pair["aut_F"]) * int(pair["aut_Z"]))
    require(lhs == rhs == Fraction(case["extremal_mass"]), "C8 の質量と不一致")
    isometries = {name: component_isometry(a, b)
                  for name, a, b in zip(("F", "Z"), *components, strict=True)}
    out = {"type": TYPE, "distinct_lattices": True, "lattices": results,
           "component_isometries": isometries, "recorded_mass_identity": str(lhs)}
    out["component_lists_recomputed"] = False
    require(all(r["full_group_verified"] for r in results), "全自己同型群の位数の上界が未確定")
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(compute(), indent=2) + "\n")


if __name__ == "__main__":
    main()
