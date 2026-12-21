"""Rootless masses of Eisenstein genera (P1 Appendix D.4.1–D.4.4, C16).

``mu_empty(z, s)`` sums the inclusion–exclusion formula over the root
systems. The subtype and unitary-order tables are obtained from the
explicit E8 root lattice, and the masses are returned as exact Fractions.
"""

import itertools
from fractions import Fraction as Fr
from functools import lru_cache
from math import factorial

# ---------- counting over finite fields / 有限体の上の数え上げ ----------

def gl_order(q, k):
    """|GL_k(F_q)|.

    |GL_k(F_q)|。"""
    r = 1
    for i in range(k):
        r *= q ** k - q ** i
    return r


def order_O(n, det):
    """The order of the orthogonal group of the quadratic space over F_3 of dimension n and determinant det = +-1 (1 for n = 0).

    F_3 上の (次元 n, 行列式 det = +-1) の 2 次空間の直交群の位数。n = 0 は 1。"""
    q = 3
    if n == 0:
        assert det == 1
        return 1
    if n % 2:
        m = (n - 1) // 2
        r = 2 * q ** (m * m)
        for i in range(1, m + 1):
            r *= q ** (2 * i) - 1
        return r
    m = n // 2
    tau = (-1) ** m * det
    r = 2 * q ** (m * (m - 1)) * (q ** m - tau)
    for i in range(1, m):
        r *= q ** (2 * i) - 1
    return r


def sing(n, det):
    """The number of nonzero singular vectors of (n, det).

    (n, det) の 0 でない特異ベクトルの数。"""
    q = 3
    if n == 0:
        return 0
    if n % 2:
        return q ** (n - 1) - 1
    m = n // 2
    tau = (-1) ** m * det
    return (q ** m - tau) * (q ** (m - 1) + tau)


def space_exists(n, det):
    """Whether the space (n, det) exists.

    空間 (n, det) があるか。"""
    return n > 0 or det == 1


def emb_singular(n, det, e):
    """The number of ordered e-tuples in (n, det) that are linearly independent and totally singular.

    (n, det) の中の、1 次独立で全特異な e 個の順序付き組の数。"""
    r = 1
    for i in range(e):
        if n - 2 * i < 0:
            return 0
        r *= 3 ** i * sing(n - 2 * i, det * (-1) ** i)
    return r


def emb_type(e, f, phi, n, det):
    """The number of isometric injections into (n, det) of the space of type (radical e, nondegenerate part (f, phi)).

    型 (根基 e, 非退化部 (f, phi)) の空間から (n, det) への等長な単射の数。"""
    if f > n:
        return 0
    n1, det1 = n - f, det * phi
    if not space_exists(n1, det1):
        return 0
    return Fr(order_O(n, det), order_O(n1, det1)) * emb_singular(n1, det1, e)


def aut_type(e, f, phi):
    """The order of the group of the space of type (e, f, phi).

    型 (e, f, phi) の空間の群の位数。"""
    return gl_order(3, e) * 3 ** (e * f) * order_O(f, phi)


def count_subspaces(e, f, phi, n, det):
    """The number of subspaces of type (e, f, phi) in (n, det).

    (n, det) の中の、型 (e, f, phi) の部分空間の数。"""
    r = emb_type(e, f, phi, n, det) / aut_type(e, f, phi)
    assert Fr(r).denominator == 1, (e, f, phi, n, det, r)
    return int(r)


def isotropic_F3(n, det, k):
    """The number of totally singular subspaces of dimension k in (n, det).

    (n, det) の k 次元の全特異部分空間の数。"""
    return count_subspaces(k, 0, 1, n, det)


def iso_herm(n):
    """The number of nonzero isotropic vectors of the hermitian space of dimension n over F_4.

    F_4 上の n 次元エルミート空間の 0 でない等方ベクトルの数。"""
    if n <= 0:
        return 0
    return (2 ** n - (-1) ** n) * (2 ** (n - 1) - (-1) ** (n - 1))


def isotropic_F4(n, k):
    """The number of totally isotropic subspaces of dimension k of the hermitian space of dimension n over F_4.

    F_4 上の n 次元エルミート空間の k 次元の全等方部分空間の数。"""
    r = 1
    for i in range(k):
        r *= 4 ** i * iso_herm(n - 2 * i)
    r = Fr(r, gl_order(4, k))
    assert r.denominator == 1
    return int(r)


def u_order_F2(m):
    """|U_m(F_2)|.

    |U_m(F_2)|。"""
    r = 2 ** (m * (m - 1) // 2)
    for i in range(1, m + 1):
        r *= 2 ** i - (-1) ** i
    return r


# ---------- masses / 質量 ----------

@lru_cache(maxsize=None)
def bernoulli_numbers(n):
    """The Bernoulli numbers B_0, ..., B_n (B_1 = -1/2).

    Bernoulli 数 B_0, ..., B_n（B_1 = -1/2）。"""
    B = [Fr(0)] * (n + 1)
    B[0] = Fr(1)
    from math import comb
    for m in range(1, n + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    if n >= 1:
        B[1] = Fr(-1, 2)
    return B


def bernoulli_poly(n, x):
    """The Bernoulli polynomial B_n(x).

    Bernoulli 多項式 B_n(x)。"""
    from math import comb
    B = bernoulli_numbers(n)
    return sum(comb(n, k) * B[k] * x ** (n - k) for k in range(n + 1))


def l_abs(j):
    """|L(1-j, chi^j)| with chi = chi_{-3}: for odd j, L(1-j, chi) = -B_{j,chi}/j; for even j, zeta(1-j) = -B_j/j.

    |L(1-j, chi^j)|（chi = chi_{-3}）。j 奇は L(1-j, chi) = -B_{j,chi}/j、j 偶は zeta(1-j) = -B_j/j。"""
    if j % 2:
        Bj = 3 ** (j - 1) * (bernoulli_poly(j, Fr(1, 3)) - bernoulli_poly(j, Fr(2, 3)))
        return abs(Bj / j)
    return abs(bernoulli_numbers(j)[j] / j)


def mass_std(N):
    """2^{-N} prod_{j=1}^N |L(1-j, chi^j)|.

    2^{-N} prod_{j=1}^N |L(1-j, chi^j)|。"""
    r = Fr(1, 2 ** N)
    for j in range(1, N + 1):
        r *= l_abs(j)
    return r


def lambda_2(a, b):
    """The local factor at 2: u_{a+b} / (u_a u_b).

    2 での局所因子：u_{a+b} / (u_a u_b)。"""
    def u(m):
        r = 1
        for i in range(1, m + 1):
            r *= 2 ** i - (-1) ** i
        return r
    return Fr(u(a + b), u(a) * u(b))


def lambda_3(N, s, tau):
    """The local factor at 3 (with the Tamagawa number 2).

    3 での局所因子（玉河数 2 を含む）。"""
    q = 3

    def pr(l):
        r = 1
        for i in range(1, l + 1):
            r *= q ** (2 * i) - 1
        return r
    g0 = pr(N // 2)                 # the same form for SO_N (N odd) and Sp_N (N even) / SO_N（N 奇）も Sp_N（N 偶）も同じ形
    sp = pr((N - s) // 2)
    if s == 0:
        o = 1
    elif s % 2:
        o = 2 * pr((s - 1) // 2)
    else:
        o = 2 * (q ** (s // 2) - tau) * pr(s // 2 - 1)
    return 2 * Fr(g0, sp * o)


def genus_ok(N, s, b):
    """Whether the genus (N, s, b) exists.

    種 (N, s, b) があるか。"""
    if N < 0 or s < 0 or b < 0 or s > N or b > N or (N - s) % 2:
        return False
    m = (N - s) // 2
    if s == 0 and (-1) ** (m + b) != 1:
        return False
    return True


@lru_cache(maxsize=None)
def mass_K(N, s, b):
    """The mass of the genus (N, s, b), or 0 if there is no such genus.

    種 (N, s, b) の質量。無ければ 0。"""
    if not genus_ok(N, s, b):
        return Fr(0)
    if N == 0:
        return Fr(1)
    tau = (-1) ** (N // 2 + b) if N % 2 == 0 else 0
    return mass_std(N) * lambda_3(N, s, tau) * lambda_2(N - b, b)


def det_K(N, s, b):
    """The determinant det R_s = (-1)^{m + b} of D_3(K).

    D_3(K) の行列式 det R_s = (-1)^{m + b}。"""
    return (-1) ** ((N - s) // 2 + b)


# ---------- A(T) ----------

@lru_cache(maxsize=None)
def glue_terms(N, s, dW, detW, b):
    """A_prim(T'): T' has rank z - N, D_3(T') = (dW, detW), and D_2(T') has dimension b over F_4.

    A_prim(T') の値。T' は階数 z - N、D_3(T') = (dW, detW)、D_2(T') の F_4 次元 b。"""
    if b > N:
        return Fr(0)
    total = Fr(0)
    for dimH in range(0, dW + 1):
        sK = s - dW + 2 * dimH
        if not genus_ok(N, sK, b):
            continue
        mK = mass_K(N, sK, b)
        dK = det_K(N, sK, b)
        # the type of H: radical e, nondegenerate part (f, phi), e + f = dimH / H の型：根基 e、非退化部 (f, phi)、e + f = dimH
        sub = 0
        for e in range(0, dimH + 1):
            f = dimH - e
            for phi in ((1,) if f == 0 else (1, -1)):
                cnt = count_subspaces(e, f, phi, dW, detW)
                if cnt == 0:
                    continue
                # anti-isometry: embed H with the sign of its form changed into D_3(K)
                # 反等長：H の形の符号を変えたものを D_3(K) に埋める
                phi_neg = phi * (-1) ** f
                emb = emb_type(e, f, phi_neg, sK, dK)
                sub += cnt * emb
        total += mK * u_order_F2(b) * sub
    return total


@lru_cache(maxsize=None)
def A_of(z, s, T):
    """A_{z,s}(T) = sum_Z r(T, Z) / |U(Z)|, T = (a, b, c, d).

    A_{z,s}(T) = sum_Z r(T, Z) / |U(Z)|。T = (a, b, c, d)。"""
    a, b, c, d = T
    n = a + 2 * b + 3 * c + 4 * d
    N = z - n
    if N < 0:
        return Fr(0)
    dW0, detW0 = a + c, (-1) ** c
    total = Fr(0)
    for k2 in range(0, b // 2 + 1):
        n2 = isotropic_F4(b, k2)
        if n2 == 0:
            continue
        for k3 in range(0, dW0 // 2 + 1):
            n3 = isotropic_F3(dW0, detW0, k3)
            if n3 == 0:
                continue
            dW, detW = dW0 - 2 * k3, detW0 * (-1) ** k3
            total += n2 * n3 * glue_terms(N, s, dW, detW, b - 2 * k2)
    return total


# ---------- the tables of root lattices (with explicit roots) / ルート格子の表（ルートを明示） ----------

def e8_roots():
    """The roots of E_8 = {x in O^4 : x mod pi in the tetracode}, h(x, y) = (1/3) sum x_i conj(y_i); x is a list of 8 integers (pairs (p, q) = p + q omega).

    E_8 = {x in O^4 : x mod pi がテトラコードに入る}、h(x, y) = (1/3) sum x_i conj(y_i) のルート。x は (p, q) = p + q omega の組（長さ 8 の整数列）。"""
    units = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]   # 1, omega, omega^2, -1, -omega, -omega^2

    def mod_pi(u):   # p + q omega mod pi: omega = 1 / p + q omega mod pi：omega = 1
        return (u[0] + u[1]) % 3

    pi = (1, 2)      # pi = 1 + 2 omega = sqrt(-3)

    def mul(u, v):   # (a + b omega)(c + d omega) = (ac - bd) + (ad + bc - bd) omega
        return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0] - u[1] * v[1])

    # the tetracode (the [4,2,3] code over F_3) / テトラコード（F_3 の [4,2,3] 符号）
    words = set()
    for x, y in itertools.product(range(3), repeat=2):
        words.add((x, y, (x + y) % 3, (x + 2 * y) % 3))
    roots = []
    zero = (0, 0)
    for i in range(4):
        for u in units:
            v = [zero] * 4
            v[i] = mul(pi, u)
            roots.append(tuple(c for t in v for c in t))
    for w in words:
        if sum(1 for x in w if x) != 3:
            continue
        choices = []
        for x in w:
            if x == 0:
                choices.append([zero])
            else:
                choices.append([u for u in units if mod_pi(u) == x])
        for v in itertools.product(*choices):
            roots.append(tuple(c for t in v for c in t))
    assert len(roots) == 240, len(roots)
    return roots


def herm3(x, y):
    """The Z[omega]-coordinates of 3 h(x, y); (a + b omega) conj(c + d omega) = (a + b omega)((c - d) - d omega).

    3 h(x, y) の Z[omega] の座標。(a + b omega) conj(c + d omega) = (a + b omega)((c - d) - d omega)。"""
    p = q = 0
    for i in range(0, 8, 2):
        a, b, c, d = x[i], x[i + 1], y[i], y[i + 1]
        u0, u1 = c - d, -d
        p += a * u0 - b * u1
        q += a * u1 + b * u0 - b * u1
    return p, q


def omega_mul(x):
    """omega x.

    omega x。"""
    out = []
    for i in range(0, 8, 2):
        a, b = x[i], x[i + 1]
        out += [-b, a - b]     # omega (a + b omega) = -b + (a - b) omega
    return tuple(out)


def lines_of(roots):
    """Split the roots into lines (a representative of each line and its 6 vectors +-omega^i r).

    ルートを直線に分ける（各直線の代表と +-omega^i の 6 本）。"""
    seen = {}
    reps = []
    for r in roots:
        if r in seen:
            continue
        idx = len(reps)
        reps.append(r)
        x = r
        for _ in range(3):
            seen[x] = idx
            seen[tuple(-c for c in x)] = idx
            x = omega_mul(x)
    return reps, seen


def hermite_rows(vectors):
    """An echelon form (rows with their pivot columns) of the Z-lattice spanned by integer vectors (plain Euclidean elimination).

    整数ベクトルの張る Z-格子の階段形（行とピボットの列）。素朴な Euclid の消去。"""
    rows = [list(v) for v in vectors]
    out = []
    ncol = len(rows[0])
    for col in range(ncol):
        cur = [r for r in rows if r[col] != 0]
        rest = [r for r in rows if r[col] == 0]
        while len(cur) > 1:
            cur.sort(key=lambda r: abs(r[col]))
            p = cur[0]
            nxt = [p]
            for r in cur[1:]:
                q = r[col] // p[col]
                r2 = [x - q * y for x, y in zip(r, p)]
                if r2[col] != 0:
                    nxt.append(r2)
                elif any(r2):
                    rest.append(r2)
            cur = nxt
        if cur:
            out.append((col, cur[0]))
        rows = rest
    return out


def in_lattice(rows, v):
    """Whether v lies in the lattice of the echelon form rows.

    v が階段形 rows の格子に入るか。"""
    v = list(v)
    for col, p in rows:
        if v[col] % p[col]:
            return False
        q = v[col] // p[col]
        if q:
            v = [x - q * y for x, y in zip(v, p)]
    return not any(v)


class RootTable:
    """All sub-O-lattices generated by roots of an irreducible O-root lattice.

    既約な O-ルート格子の、ルートで生成される部分 O-格子の全部を列挙する。"""

    def __init__(self, reps):
        self.reps = reps
        self.n = len(reps)
        self.orth = [[herm3(reps[i], reps[j]) == (0, 0) for j in range(self.n)] for i in range(self.n)]

    def closure(self, S):
        """All lines of roots in the O-lattice spanned by S.

        S の張る O-格子に入るルートの直線の全部。"""
        S = sorted(S)
        if not S:
            return frozenset()
        rows = hermite_rows([self.reps[i] for i in S] + [omega_mul(self.reps[i]) for i in S])
        out = set(S)
        for j in range(self.n):
            if j not in out and in_lattice(rows, self.reps[j]):
                out.add(j)
        return frozenset(out)

    def type_of(self, S):
        """The type (a, b, c, d) of a closed set.

        閉じた集合の型 (a, b, c, d)。"""
        S = list(S)
        idx = {x: i for i, x in enumerate(S)}  # noqa: F841
        par = list(range(len(S)))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for i, j in itertools.combinations(range(len(S)), 2):
            if not self.orth[S[i]][S[j]]:
                par[find(i)] = find(j)
        sizes = {}
        for i in range(len(S)):
            sizes[find(i)] = sizes.get(find(i), 0) + 1
        t = {1: 0, 4: 0, 12: 0, 40: 0}
        for sz in sizes.values():
            t[sz] += 1
        return (t[1], t[4], t[12], t[40])

    def enumerate_closed(self):
        seen = {frozenset()}
        layer = [frozenset()]
        while layer:
            new = []
            for S in layer:
                for j in range(self.n):
                    if j in S:
                        continue
                    C = self.closure(set(S) | {j})
                    if C not in seen:
                        seen.add(C)
                        new.append(C)
            layer = new
        return seen

    def poly(self):
        P = {}
        for S in self.enumerate_closed():
            t = self.type_of(S)
            P[t] = P.get(t, 0) + 1
        return P


def unitary_order(reps):
    """|U| by counting the tuples of images of an O-basis of roots.

    ルートの O-基底の像の組を数えて |U| を求める。"""
    # all roots / ルート全部
    all_roots = []
    for r in reps:
        x = r
        for _ in range(3):
            all_roots.append(x)
            all_roots.append(tuple(-c for c in x))
            x = omega_mul(x)
    # Take greedily a tuple of roots that spans everything over O (an orthogonal tuple need not span, so add
    # roots not yet in the lattice spanned so far). We do not check that the tuple of images keeps the Gram
    # matrix of all roots; since the tuple spans, it determines the isometry, and equal Gram matrices extend
    # to an isometry.
    # 全体を O 上で張るルートの組を貪欲に取る（直交する組では全体を張らないことがあるので、既に張った格子に
    # 入らないルートを足す。像の組が全ルートの Gram を保つかまでは確かめないが、張っているので組が等長写像を
    # 一意に決め、Gram が一致すれば等長写像に延びる）。
    basis = []
    rows = []
    for r in reps:
        if rows and in_lattice(rows, r):
            continue
        basis.append(r)
        rows = hermite_rows([b for x in basis for b in (x, omega_mul(x))])
    assert all(in_lattice(rows, r) for r in reps)
    import numpy as np
    k = len(basis)
    enc = lambda u: (u[0] + 50) * 101 + (u[1] + 50)  # noqa: E731
    gram = [[enc(herm3(basis[i], basis[j])) for j in range(k)] for i in range(k)]
    # the table of Gram values between all roots (encoded as integers); r is a candidate image of basis vector i
    # 全ルートの間の Gram の表（整数に符号化）。r は i 番目の基底の像の候補
    H = np.array([[enc(herm3(r, x)) for x in all_roots] for r in all_roots], dtype=np.int64)
    roots_all = np.arange(len(all_roots))

    def rec(i, mask):
        # mask: the candidates that agree in the Gram matrix with the images chosen so far. When the spanning
        # tuple is not O-independent (k > rank), the images are still determined by the Gram matrix, so count as is.
        # mask は「これまでに選んだ像と Gram が合う」候補。張る組が O-独立でないとき（k > 階数）も、Gram の一致で
        # 像が決まるので、そのまま数える
        if i == k - 1:
            return int(np.count_nonzero(mask))
        total = 0
        for r in roots_all[mask]:
            m2 = np.ones(len(all_roots), dtype=bool)
            for prev_j, prev_val in zip(rec.stack, rec.vals[i + 1]):
                m2 &= H[prev_j] == prev_val
            m2 &= H[r] == gram[i][i + 1]
            rec.stack.append(r)
            total += rec(i + 1, m2)
            rec.stack.pop()
        return total
    rec.stack = []
    rec.vals = [[gram[j][i] for j in range(i)] for i in range(k)]
    return rec(0, np.ones(len(all_roots), dtype=bool)), basis, None


_tables = None


def tables():
    """For the 4 irreducible root lattices: the tables of subtypes P[Y][T], c(Y) and |U(Y)|.

    既約なルート格子 4 個の、部分型の表 P[Y][T] と c(Y)、|U(Y)|。"""
    global _tables
    if _tables is not None:
        return _tables
    E8 = e8_roots()
    # every root has norm 1 (for h), and the inner products lie in Z[omega]/pi
    # 全部のルートのノルムが 1（h）であることと、内積が Z[omega]/pi に入ること
    for r in E8[:5]:
        assert herm3(r, r) == (3, 0)
    reps8, _ = lines_of(E8)
    assert len(reps8) == 40
    # take A2, D4, E6 inside E8 / A2, D4, E6 を E8 の中に取る
    T8 = RootTable(reps8)
    closed8 = T8.enumerate_closed()
    bytype = {}
    for S in closed8:
        bytype.setdefault(T8.type_of(S), []).append(S)
    P8 = {t: len(v) for t, v in bytype.items()}  # noqa: F841
    D4set = bytype[(0, 1, 0, 0)][0]
    E6set = bytype[(0, 0, 1, 0)][0]
    A2set = bytype[(1, 0, 0, 0)][0]
    irreducibles = {
        (1, 0, 0, 0): [reps8[i] for i in A2set],
        (0, 1, 0, 0): [reps8[i] for i in D4set],
        (0, 0, 1, 0): [reps8[i] for i in E6set],
        (0, 0, 0, 1): reps8,
    }
    P = {}
    U = {}
    for Y, reps in irreducibles.items():
        TY = RootTable(reps)
        P[Y] = TY.poly()
        order, basis, idx = unitary_order(reps)
        U[Y] = order
    c = {}
    for Y in sorted(irreducibles, key=lambda t: t[0] + 2 * t[1] + 3 * t[2] + 4 * t[3]):
        tot = 0
        for T, cnt in P[Y].items():
            if T == Y:
                assert cnt == 1
                continue
            tot += cnt * c_of(T, c)
        c[Y] = -tot
    _tables = dict(P=P, U=U, c=c)
    return _tables


def c_of(T, c):
    """c(T) as the product over the irreducible components.

    c(T) を既約成分の積で。"""
    r = 1
    for i, e in zip(((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)), T):
        if e:
            r *= c[i] ** e
    return r


IRR = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def U_of(T, U):
    """|U(T)| = prod |U(Y)|^e e!.

    |U(T)| = prod |U(Y)|^e e!。"""
    r = 1
    for Y, e in zip(IRR, T):
        r *= U[Y] ** e * factorial(e)
    return r


def all_types(z):
    """All types (a, b, c, d) of rank at most z.

    階数 z 以下の型 (a, b, c, d) の全部。"""
    out = []
    for d in range(z // 4 + 1):
        for c in range((z - 4 * d) // 3 + 1):
            for b in range((z - 4 * d - 3 * c) // 2 + 1):
                for a in range(z - 4 * d - 3 * c - 2 * b + 1):
                    out.append((a, b, c, d))
    return out


def mu_empty(z, s):
    """The rootless mass mu_empty(z, s).

    ルート無しの質量 mu_empty(z, s)。"""
    tb = tables()
    tot = Fr(0)
    for T in all_types(z):
        A = A_of(z, s, T)
        if A:
            tot += c_of(T, tb["c"]) * A / U_of(T, tb["U"])
    return tot
