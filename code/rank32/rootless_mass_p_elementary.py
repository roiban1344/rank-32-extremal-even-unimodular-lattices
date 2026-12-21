"""Rootless masses of even p-elementary genera (P1 Appendix D.4.6, C17).

The root systems and local embedding counts are computed by inclusion–exclusion.
``mu_empty`` returns an exact Fraction. The root coefficients use the same
ADE root calculations as C11 and are computed in memory.
"""

import itertools
import math
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from functools import lru_cache
from math import comb, factorial, gcd

from . import hermitian_mass_gaussian as hm

# ---------------------------------------------------------------- data of the irreducible root lattices / 既約なルート格子のデータ


def det_irr(Y):
    """The determinant of the irreducible root lattice Y = (t, n).

    既約なルート格子 Y = (t, n) の行列式。"""
    t, n = Y
    if t == "A":
        return n + 1
    if t == "D":
        return 4
    return {6: 3, 7: 2, 8: 1}[n]


def factor(n):
    """The factorisation {p: e} of a positive integer.

    正の整数の素因数分解 {p: e}。"""
    out = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def mod2(x):
    """A rational number reduced to [0, 2).

    有理数を [0, 2) に直す。"""
    x = Fr(x)
    return x - 2 * (x // 2) if x >= 2 or x < 0 else x


def irr_disc(Y):
    """The discriminant form of Y, prime by prime: {p: list of blocks}.
        p = 2: ('C', e, u) (Z/2^e, q = u/2^e mod 2, u mod 2^{e+1}), ('P', 1, 'U'/'V') (2-elementary planes);
        p odd: ('C', e, x) (Z/p^e, q = x/p^e mod 2, x an even representative mod 2 p^e).

    Y の判別式の形を素数ごとに返す：{p: ブロックの列}。
        p = 2：('C', e, u)（Z/2^e, q = u/2^e mod 2, u mod 2^{e+1}）、('P', 1, 'U'/'V')（2-初等の平面）
        p が奇数：('C', e, x)（Z/p^e, q = x/p^e mod 2, x は偶数の代表 mod 2 p^e）"""
    t, n = Y
    out = {}
    if t == "A":
        N = n + 1
        for p, e in factor(N).items():
            g = N // p ** e
            q = mod2(Fr(g * g * n, N))
            out[p] = [("C", e, int(q * p ** e))]
    elif t == "D":
        if n % 2:
            out[2] = [("C", 2, int(mod2(Fr(n, 4)) * 4))]
        else:
            m = n // 2
            if m % 4 == 0:
                out[2] = [("P", 1, "U")]
            elif m % 4 == 2:
                out[2] = [("P", 1, "V")]
            else:
                u = 1 if m % 4 == 1 else 3
                out[2] = [("C", 1, u), ("C", 1, u)]
    else:
        if n == 6:
            out[3] = [("C", 1, 4)]
        elif n == 7:
            out[2] = [("C", 1, 3)]
    return out


def legendre(a, p):
    """The Legendre symbol (a / p).

    Legendre 記号 (a / p)。"""
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def jacobi2(u):
    """(u | 2): +1 when u = +-1 mod 8.

    (u | 2)：u = +-1 mod 8 のとき +1。"""
    return 1 if u % 8 in (1, 7) else -1


# ---------------------------------------------------------------- quadratic spaces over finite fields (p odd); det is a Legendre symbol +-1
# ---------------------------------------------------------------- 有限体の 2 次空間（p は奇数）。det はルジャンドル記号の値 +-1


def order_O(p, n, det):
    """|O(n, det)| for the quadratic space over F_p (p odd) of dimension n and determinant class det.

    F_p（p は奇数）上の次元 n・行列式の類 det の 2 次空間の直交群の位数。"""
    if n == 0:
        assert det == 1
        return 1
    if n % 2:
        m = (n - 1) // 2
        r = 2 * p ** (m * m)
        for i in range(1, m + 1):
            r *= p ** (2 * i) - 1
        return r
    m = n // 2
    tau = legendre(-1, p) ** m * det
    r = 2 * p ** (m * (m - 1)) * (p ** m - tau)
    for i in range(1, m):
        r *= p ** (2 * i) - 1
    return r


def sing(p, n, det):
    """The number of nonzero singular vectors of (n, det) over F_p.

    F_p 上の (n, det) の 0 でない特異ベクトルの数。"""
    if n <= 0:
        return 0
    if n % 2:
        return p ** (n - 1) - 1
    m = n // 2
    tau = legendre(-1, p) ** m * det
    return (p ** m - tau) * (p ** (m - 1) + tau)


def emb_singular(p, n, det, e):
    """The number of ordered bases of totally singular subspaces of dimension e in (n, det).

    (n, det) の e 次元の全特異部分空間の、順序つきの基底の数。"""
    r = 1
    lm = legendre(-1, p)
    for i in range(e):
        if n - 2 * i <= 0:
            return 0
        r *= p ** i * sing(p, n - 2 * i, det * lm ** i)
    return r


def gl_order(q, k):
    """|GL_k(F_q)|.

    |GL_k(F_q)|。"""
    r = 1
    for i in range(k):
        r *= q ** k - q ** i
    return r


def emb_type(p, e, f, phi, n, det):
    """The number of isometric injections of a space of type (radical e, non-degenerate part (f, phi)) into (n, det).

    型（根基 e、非退化部 (f, phi)）の空間から (n, det) への等長な単射の数。"""
    if f > n:
        return 0
    n1, det1 = n - f, det * phi
    if n1 == 0 and det1 != 1:
        return 0
    return Fr(order_O(p, n, det), order_O(p, n1, det1)) * emb_singular(p, n1, det1, e)


def aut_type(p, e, f, phi):
    """The order of the automorphism group of a space of type (e, f, phi).

    型 (e, f, phi) の空間の自己同型群の位数。"""
    return gl_order(p, e) * p ** (e * f) * order_O(p, f, phi)


def count_subspaces(p, e, f, phi, n, det):
    """The number of subspaces of type (e, f, phi) in (n, det) over F_p.

    F_p 上の (n, det) の中の型 (e, f, phi) の部分空間の数。"""
    r = Fr(emb_type(p, e, f, phi, n, det)) / aut_type(p, e, f, phi)
    assert r.denominator == 1, (p, e, f, phi, n, det, r)
    return int(r)


def isotropic(p, n, det, k):
    """The number of totally isotropic subspaces of dimension k in (n, det) over F_p.

    F_p 上の (n, det) の k 次元の全等方部分空間の数。"""
    return count_subspaces(p, k, 0, 1, n, det)


def vector_counts_F3(n, det):
    """The numbers of vectors of (n, det) over F_3 by the value of Q: [Q=0, Q=1, Q=2].

    F_3 上の (n, det) のベクトルの数を Q の値ごとに：[Q=0, Q=1, Q=2]。"""
    c = [1, 0, 0]
    diag = [1] * (n - 1) + ([1 if det == 1 else 2] if n >= 1 else [])
    for a in diag:
        new = [0, 0, 0]
        for x in range(3):
            for v in range(3):
                new[(v + a * x * x) % 3] += c[v]
        c = new
    return c


# ---------------------------------------------------------------- p = 2: closed formulas for the 2-elementary part / 2-初等の部分の閉じた式

def I2_even(r, tau, c):
    """The number of totally singular subspaces of dimension c in the quadratic space over F_2 of even rank r and type tau.

    F_2 上の階数 r（偶数）・型 tau の 2 次空間の、c 次元の全特異部分空間の数。"""
    if c == 0:
        return 1
    m = r // 2
    if c > m:
        return 0
    num = 1
    for i in range(c):
        num *= (2 ** (m - i) - tau) * (2 ** (m - i - 1) + tau) if m - i >= 1 else 0
    den = 1
    for i in range(c):
        den *= 2 ** (i + 1) - 1
    v = Fr(num, den)
    assert v.denominator == 1
    return int(v)


def I2_odd(r, c):
    """The number of totally singular subspaces of dimension c for rank r = 2m + 1 (non-defective).

    階数 r = 2m + 1（非欠陥）の c 次元の全特異部分空間の数。"""
    if c == 0:
        return 1
    m = (r - 1) // 2
    if c > m:
        return 0
    num = 1
    for i in range(c):
        num *= 2 ** (2 * (m - i)) - 1
    den = 1
    for i in range(c):
        den *= 2 ** (i + 1) - 1
    v = Fr(num, den)
    assert v.denominator == 1
    return int(v)


def tau_from_sigma(sigma):
    """The type +-1 of an even 2-elementary form from sigma mod 8 (0 or 4).

    sigma mod 8（0 か 4）から偶な 2-初等の形の型 +-1 を返す。"""
    s = sigma % 8
    assert s in (0, 4), sigma
    return 1 if s == 0 else -1


def stat_elementary(E):
    """Statistics {(c, delta'): count} of the isotropic subspaces of the 2-elementary type E = (rho, delta, sigma mod 8); sigma of C^perp/C is unchanged.

    2-初等の型 E = (rho, delta, sigma mod 8) の等方部分空間の統計 {(c, delta'): 個数}。C^perp/C の sigma は変わらない。"""
    rho, delta, sigma = E
    sigma %= 8
    out = {}
    if delta == 0:
        tau = tau_from_sigma(sigma)
        for c in range(rho // 2 + 1):
            n = I2_even(rho, tau, c)
            if n:
                out[(c, 0)] = n
        return out
    if rho % 2:
        s_c = 1 if sigma in (1, 5) else -1
        tau = tau_from_sigma(sigma - s_c)
        for c in range((rho - 1) // 2 + 1):
            n = I2_even(rho - 1, tau, c)
            if n:
                out[(c, 1)] = n
        return out
    if sigma % 4 == 2:
        for c in range((rho - 2) // 2 + 1):
            n = I2_odd(rho - 1, c)
            if n:
                out[(c, 1)] = n
        return out
    tau = tau_from_sigma(sigma)
    for c in range(rho // 2 + 1):
        if c >= 1:
            n = I2_even(rho - 2, tau, c - 1)
            if n:
                out[(c, 0)] = out.get((c, 0), 0) + n
        if c <= (rho - 2) // 2:
            n = 2 ** c * I2_even(rho - 2, tau, c)
            if n:
                out[(c, 1)] = out.get((c, 1), 0) + n
    return out


def diag_of(E):
    """The diagonal form (a, b) = <1/2>^a <3/2>^b of E with delta = 1.

    delta = 1 の E の対角形 (a, b) = <1/2>^a <3/2>^b。"""
    rho, delta, sigma = E
    assert delta == 1
    for a in range(rho + 1):
        b = rho - a
        if (a - b - sigma) % 8 == 0:
            return a, b
    raise ValueError(E)


def add_E(E1, E2):
    """The orthogonal sum of two 2-elementary types.

    2 つの 2-初等の型の直交和。"""
    return (E1[0] + E2[0], max(E1[1], E2[1]), (E1[2] + E2[2]) % 8)


def e_classes(E):
    """Classes of elements of E: (count, q (Fraction), small blocks that carry the representative, its coordinates, the rest of E).
        The classes are the orbits of O(q) (the value of q, and whether the element is characteristic).

    E の元の類：(個数, q (Fraction), 代表を置く小さいブロックの列, 代表の座標, 残りの E)。
        類は O(q) の軌道（q の値と、特性元かどうか）で分けた。"""
    rho, delta, sigma = E
    out = [(1, Fr(0), [], [], E)]
    if rho == 0:
        return out
    if delta == 0:
        tau = tau_from_sigma(sigma)
        m = rho // 2
        n0 = (2 ** m - tau) * (2 ** (m - 1) + tau) if m >= 1 else 0
        n1 = 2 ** rho - 1 - n0
        if tau == 1 or m >= 2:
            plane = ("P", 1, "U")
            rest = (rho - 2, 0, sigma)
            if n0:
                out.append((n0, Fr(0), [plane], [(1, 0)], rest))
            out.append((n1, Fr(1), [plane], [(1, 1)], rest))
        else:
            plane = ("P", 1, "V")
            rest = (0, 0, 0)
            out.append((n1, Fr(1), [plane], [(1, 0)], rest))
        return out
    a, b = diag_of(E)
    # generating function: x^{2q} mod x^4 - 1 / 生成関数：x^{2q} mod x^4 - 1
    poly = [1, 0, 0, 0]
    for _ in range(a):
        poly = [poly[i] + poly[(i - 1) % 4] for i in range(4)]
    for _ in range(b):
        poly = [poly[i] + poly[(i - 3) % 4] for i in range(4)]
    poly[0] -= 1
    qc = (a + 3 * b) % 4
    poly[qc] -= 1  # the characteristic element (all ones) / 特性元（全部 1）
    for k in range(4):
        if poly[k] <= 0:
            continue
        best = None
        for i in range(a + 1):
            for j in range(b + 1):
                if (i, j) in ((0, 0), (a, b)):
                    continue
                if (i + 3 * j) % 4 == k and (best is None or i + j < sum(best)):
                    best = (i, j)
        assert best is not None, (E, k, poly)
        i, j = best
        blocks = [("C", 1, 1)] * i + [("C", 1, 3)] * j
        coords = [1] * (i + j)
        rest_a, rest_b = a - i, b - j
        rest = (rest_a + rest_b, 1 if rest_a + rest_b else 0, (rest_a - rest_b) % 8)
        out.append((poly[k], Fr(k, 2), blocks, coords, rest))
    blocks = [("C", 1, 1)] * a + [("C", 1, 3)] * b
    out.append((1, Fr(qc, 2), blocks, [1] * (a + b), (0, 0, 0)))
    return out


# ---------------------------------------------------------------- p = 2: blocks / ブロック

def inv_odd(u, mod):
    """The inverse of an odd u modulo mod.

    奇数 u の mod を法とする逆元。"""
    return pow(u, -1, mod)


def block_q(block, x):
    """q of an element x (tuple of coordinates) of a block, a rational number in [0, 2).

    ブロックの元 x（座標の組）の q（[0, 2) の有理数）。"""
    if block[0] == "C":
        _, e, u = block
        return mod2(Fr(x * x * u, 2 ** e))
    _, e, kind = block
    i, j = x
    if kind == "U":
        return mod2(Fr(2 * i * j, 2 ** e))
    # dual of V(2^e): (1/3) [[2, -1], [-1, 2]] / 2^e, with 1/3 taken 2-adically
    # V(2^e) の双対：(1/3) [[2, -1], [-1, 2]] / 2^e。1/3 は 2 進で扱う
    val = 2 * (i * i - i * j + j * j) * inv_odd(3, 2 ** (e + 2))
    return mod2(Fr(val, 2 ** e))


def block_elements(block):
    """The elements of a block.

    ブロックの元の全体。"""
    n = 2 ** block[1]
    if block[0] == "C":
        return list(range(n))
    return list(itertools.product(range(n), repeat=2))


def block_order(block, x):
    """The order of the element x of a block.

    ブロックの元 x の位数。"""
    n = 2 ** block[1]
    if block[0] == "C":
        return n // gcd(x, n) if x % n else 1
    i, j = x
    a = n // gcd(i, n) if i % n else 1
    b = n // gcd(j, n) if j % n else 1
    return max(a, b)


def block_bil(block, x, y):
    """The bilinear form b(x, y) mod 1 on a block.

    ブロックの双線形形式 b(x, y) mod 1。"""
    if block[0] == "C":
        _, e, u = block
        return Fr(x * y * u, 2 ** e) % 1
    _, e, kind = block
    i, j = x
    k, l = y
    if kind == "U":
        return Fr(i * l + j * k, 2 ** e) % 1
    val = (2 * i * k + 2 * j * l - i * l - j * k) * inv_odd(3, 2 ** (e + 2))
    return Fr(val, 2 ** e) % 1


@lru_cache(maxsize=None)
def block_classes(block):
    """Orbits of the automorphism group of a block: [(representative, size, order, q)], the class of 0 first.

    ブロックの自己同型群の軌道：[(代表, 個数, 位数, q)]。0 の類が先頭。"""
    els = block_elements(block)
    n = 2 ** block[1]
    if block[0] == "C":
        gens = [(g,) for g in range(n) if g % 2 and block_q(block, g) == block_q(block, 1)]
        act = [lambda x, g=g[0]: (x * g) % n for g in gens]
    else:
        e1, e2 = (1, 0), (0, 1)
        q1, q2 = block_q(block, e1), block_q(block, e2)
        b12 = block_bil(block, e1, e2)
        imgs = []
        for a in els:
            if block_order(block, a) != n or block_q(block, a) != q1:
                continue
            for c in els:
                if block_order(block, c) != n or block_q(block, c) != q2 or block_bil(block, a, c) != b12:
                    continue
                imgs.append((a, c))
        act = [lambda x, im=im: ((x[0] * im[0][0] + x[1] * im[1][0]) % n, (x[0] * im[0][1] + x[1] * im[1][1]) % n) for im in imgs]
    seen = set()
    out = []
    for x in els:
        if x in seen:
            continue
        orb = {f(x) for f in act}
        seen |= orb
        out.append((x, len(orb), block_order(block, x), block_q(block, x)))
    zero = 0 if block[0] == "C" else (0, 0)
    out.sort(key=lambda t: (t[0] != zero, t[2]))
    return out


def block_gram(block):
    """An integral Gram matrix of a block. C: [2^e w], w the positive representative of the 2-adic inverse of u.

    ブロックの格子の Gram 行列（整数）。C：[2^e w]、w は u の 2 進の逆元の正の代表。"""
    if block[0] == "C":
        _, e, u = block
        w = inv_odd(u % 2 ** (e + 1), 2 ** (e + 1)) if e >= 1 else 1
        return [[2 ** e * w]]
    _, e, kind = block
    if kind == "U":
        return [[0, 2 ** e], [2 ** e, 0]]
    return [[2 ** (e + 1), 2 ** e], [2 ** e, 2 ** (e + 1)]]


def v2(x):
    """The 2-adic valuation of a rational number.

    有理数の 2 進付値。"""
    x = Fr(x)
    if x == 0:
        return 10 ** 6
    n, d = x.numerator, x.denominator
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    while d % 2 == 0:
        d //= 2
        v -= 1
    return v


def jordan2(G):
    """The Jordan decomposition of an even symmetric matrix over Z_(2); returns the blocks with e >= 1.

    Z_(2) 上の偶な対称行列の Jordan 分解。e >= 1 のブロックの列を返す。"""
    G = [[Fr(x) for x in row] for row in G]
    blocks = []
    n = len(G)
    while n:
        best = None
        for i in range(n):
            for j in range(i, n):
                v = v2(G[i][j])
                if i == j:
                    if best is None or v < best[0] or (v == best[0] and best[1] != best[2]):
                        best = (v, i, j)
                elif best is None or v < best[0]:
                    best = (v, i, j)
        v, i, j = best
        if i == j:
            piv = G[i][i]
            e = v
            w = piv / 2 ** e
            if e >= 1:
                wi = (w.numerator * inv_odd(w.denominator % 2 ** (e + 1), 2 ** (e + 1))) % 2 ** (e + 1)
                blocks.append(("C", e, inv_odd(wi, 2 ** (e + 1))))
            else:
                raise ValueError("odd diagonal entry")
            idx = [k for k in range(n) if k != i]
            H = [[G[a][b] - G[a][i] * G[i][b] / piv for b in idx] for a in idx]
            G = H
            n -= 1
        else:
            a0, b0, c0 = G[i][i], G[i][j], G[j][j]
            e = v
            det = a0 * c0 - b0 * b0
            if e >= 1:
                aa, cc = a0 / 2 ** (e + 1), c0 / 2 ** (e + 1)
                # oddness is decided by the numerator in Z_(2) / 奇数かどうかは Z_(2) の分子で判定する
                odd = (aa.numerator % 2 == 1) and (cc.numerator % 2 == 1)
                blocks.append(("P", e, "V" if odd else "U"))
            idx = [k for k in range(n) if k not in (i, j)]
            H = []
            for a in idx:
                row = []
                for b in idx:
                    # G_ab - (G_ai, G_aj) [[a0, b0], [b0, c0]]^{-1} (G_ib, G_jb)^t
                    x, y = G[a][i], G[a][j]
                    p, q = G[i][b], G[j][b]
                    row.append(G[a][b] - (c0 * x * p - b0 * x * q - b0 * y * p + a0 * y * q) / det)
                H.append(row)
            G = H
            n -= 2
    return blocks


@lru_cache(maxsize=None)
def glue_small(blocks, coords, beta, zb):
    """The 2-part blocks of the discriminant of the overlattice of S + beta made with the element g = (coords, zb).

    S と beta の直和の元 g = (coords, zb) で作る上格子の、判別式の 2 部分のブロック。"""
    all_blocks = list(blocks) + [beta]
    all_coords = list(coords) + [zb]
    r = sum(1 if b[0] == "C" else 2 for b in all_blocks)
    G = [[Fr(0)] * r for _ in range(r)]
    g = [Fr(0)] * r
    pos = 0
    for b, x in zip(all_blocks, all_coords):
        Gb = block_gram(b)
        if b[0] == "C":
            G[pos][pos] = Fr(Gb[0][0])
            # x times the dual generator v/(2^e w) / 双対の生成元 v/(2^e w) の x 倍
            g[pos] = Fr(x, Gb[0][0])
            pos += 1
        else:
            a11, a12, a22 = Gb[0][0], Gb[0][1], Gb[1][1]
            G[pos][pos], G[pos][pos + 1], G[pos + 1][pos], G[pos + 1][pos + 1] = Fr(a11), Fr(a12), Fr(a12), Fr(a22)
            d = a11 * a22 - a12 * a12
            i, j = x
            g[pos] = Fr(a22 * i - a12 * j, d)
            g[pos + 1] = Fr(-a12 * i + a11 * j, d)
            pos += 2
    # replace one basis vector by g (over Z_(2)): the coordinate of least valuation
    # 基底の 1 本を g に置き換える（Z_(2) で）：付値の最も小さい座標
    piv = min(range(r), key=lambda i: v2(g[i]))
    B = [[Fr(int(i == j)) for j in range(r)] for i in range(r)]
    B[piv] = g
    Gn = [[sum(B[a][i] * G[i][k] * B[c][k] for i in range(r) for k in range(r) if G[i][k] != 0) for c in range(r)] for a in range(r)]
    return tuple(jordan2(Gn))


def merge_blocks(E, new_blocks):
    """Moves the blocks of exponent 1 into the 2-elementary type E; returns (E, the other blocks).

    指数 1 のブロックを 2-初等の型 E に移す。(E, 残りのブロック) を返す。"""
    out = []
    for b in new_blocks:
        if b[1] == 1:
            if b[0] == "C":
                E = add_E(E, (1, 1, 1 if b[2] % 4 == 1 else 3 * 5 % 8 if False else (1 if b[2] % 4 == 1 else 7)))
            else:
                E = add_E(E, (2, 0, 0 if b[2] == "U" else 4))
        else:
            out.append(b)
    return E, out


def add_cyclic(dist, beta):
    """Adds the cyclic block beta to dist = {(E, cyc): {logC: count}}.

    dist = {(E, cyc): {logC: 個数}} に巡回ブロック beta を足す。"""
    new = defaultdict(lambda: defaultdict(int))
    e_b = beta[1]
    for (E, cyc), cs in dist.items():
        # j = 0
        key0 = (E, tuple(sorted(cyc + (beta,))))
        for c, n in cs.items():
            new[key0][c] += n
        groups = sorted(Counter(cyc).items())
        for j in range(1, e_b + 1):
            zb = 2 ** (e_b - j)
            qz = block_q(beta, zb)
            order_max = 2 ** j

            def rec(gi, q, cnt, touched, coords, left):
                if gi == len(groups):
                    yield q, cnt, touched, coords, left
                    return
                blk, m = groups[gi]
                classes = [c for c in block_classes(blk) if c[2] <= order_max]

                def comp(ci, m_left, q, cnt, touched, coords):
                    if ci == len(classes) - 1 if False else ci == len(classes):
                        if m_left == 0:
                            yield q, cnt, touched, coords
                        return
                    rep, size, _, qc = classes[ci]
                    for k in range(m_left + 1):
                        yield from comp(ci + 1, m_left - k, q + k * qc, cnt * comb(m_left, k) * size ** k,
                                        touched + ((blk,) * k if ci else ()), coords + ((rep,) * k if ci else ()))
                for q2, cnt2, t2, co2 in comp(0, m, q, cnt, touched, coords):
                    # the number taken from the class 0 (the zero element) = m - the moved ones / 第 0 類（0 の元）の個数 = m - 動かしたもの
                    used = len(t2) - len(touched)
                    yield from rec(gi + 1, q2, cnt2, t2, co2, left + (blk,) * (m - used))
            for q_n, cnt_n, touched, coords, left in rec(0, Fr(0), 1, (), (), ()):
                for n_e, q_e, e_blocks, e_coords, E_rest in e_classes(E):
                    if mod2(q_n + q_e + qz) != 0:
                        continue
                    res = glue_small(tuple(touched) + tuple(e_blocks), tuple(coords) + tuple(e_coords), beta, zb)
                    E2, extra = merge_blocks(E_rest, res)
                    key = (E2, tuple(sorted(tuple(left) + tuple(extra))))
                    for c, n in cs.items():
                        new[key][c + j] += n * cnt_n * n_e
    return {k: dict(v) for k, v in new.items()}


_stat2 = {}


def stat2(E0, cyc):
    """Statistics {(E', cyc'): {logC: count}} of the isotropic subgroups of D_2 = E0 + cyc (orthogonal sum).

    D_2 = E0 と cyc の直交和の等方部分群の統計 {(E', cyc'): {logC: 個数}}。"""
    cyc = tuple(sorted(cyc, reverse=True))
    key = (E0, cyc)
    if key in _stat2:
        return _stat2[key]
    if not cyc:
        d = defaultdict(lambda: defaultdict(int))
        for (c, delta2), n in stat_elementary(E0).items():
            d[((E0[0] - 2 * c, delta2, E0[2]), ())][c] += n
        res = {k: dict(v) for k, v in d.items()}
    else:
        res = add_cyclic(stat2(E0, cyc[:-1]), cyc[-1])
    _stat2[key] = res
    return res


# ---------------------------------------------------------------- p = 2: local factors / 局所因子

def s_hat(p, d, eps):
    """prod_{i<l} (1 - p^{-2i})^{-1} (1 - eps p^{-l})^{-1} (d = 2l); for odd d without the last factor.

    d = 2l のとき prod_{i<l} (1 - p^{-2i})^{-1} (1 - eps p^{-l})^{-1}。d が奇数なら最後の因子は無い。"""
    if d == 0:
        return Fr(1)
    s = (d + 1) // 2
    r = Fr(1)
    for i in range(1, s):
        r /= 1 - Fr(1, p ** (2 * i))
    if d % 2 == 0:
        r /= 1 - eps * Fr(1, p ** s)
    return r


def order_O2(r, tau):
    """|O(q)| for the even 2-elementary form of rank r and type tau over F_2.

    F_2 上の階数 r・型 tau の偶な 2-初等の形の直交群の位数。"""
    if r == 0:
        return 1
    l = r // 2
    v = 2 * 2 ** (l * (l - 1)) * (2 ** l - tau)
    for i in range(1, l):
        v *= 4 ** i - 1
    return v


def sing2(r, tau):
    """The number of nonzero singular vectors of (r, tau) over F_2.

    F_2 上の (r, tau) の 0 でない特異ベクトルの数。"""
    m = r // 2
    if m <= 0:
        return 0
    return (2 ** m - tau) * (2 ** (m - 1) + tau)


def inj2(n, rho, delta, eta, d, eps_L):
    """The number of isometric injections (T'/2T', Q) -> (L/2L, Q).

    (T'/2T', Q) -> (L/2L, Q) の等長な単射の数。"""
    a2 = n - rho
    if a2 < 0 or a2 % 2:
        return 0
    rest = d - a2
    if rest < 0:
        return 0
    if delta == 0:
        tau = eps_L * eta
        if rest == 0 and tau != 1:
            return 0
        if rho > rest // 2 + 0 and rho > 0 and rest // 2 < rho:
            return 0
        val = Fr(order_O2(d, eps_L), order_O2(rest, tau))
        for i in range(rho):
            val *= 2 ** i * sing2(rest - 2 * i, tau)
        return val
    # delta = 1: W_0 (type +) + <r> + Rad_0 (orthogonal sum) / W_0（型 +）、<r>、Rad_0 の直交和
    if rest == 0:
        return 0
    tau = eps_L
    m = rest // 2
    val = Fr(order_O2(d, eps_L), order_O2(rest, tau))
    val *= 2 ** (2 * m - 1) - tau * 2 ** (m - 1)
    for i in range(rho - 1):
        val *= 2 ** i * (4 ** (m - 1 - i) - 1)
    return val


def block_eps(b):
    """The sign eps of a block.

    ブロックの符号 eps。"""
    if b[0] == "C":
        return jacobi2(b[2])
    return 1 if b[2] == "U" else -1


def invariants2(state, omega):
    """(rho, delta, eta) of a state.

    状態の (rho, delta, eta)。"""
    E, cyc = state
    rho = E[0] + sum(1 if b[0] == "C" else 2 for b in cyc)
    delta = E[1]
    eta = 1
    if delta == 0:
        eta = jacobi2(omega)
        if E[0]:
            eta *= tau_from_sigma(E[2])
        for b in cyc:
            eta *= block_eps(b)
    return rho, delta, eta


def psi2_sum(E0, cyc, omega, n, d, N, eps_L):
    """sum_C 2^{-logC (N-1)} * 2^n * 2 m_2(L) alpha_{2,prim} (the factor 2^{v(det T)(N-1)/2} is multiplied outside).

    sum_C 2^{-logC (N-1)} * 2^n * 2 m_2(L) alpha_{2,prim}（2^{v(det T)(N-1)/2} は外で掛ける）。"""
    tot = Fr(0)
    pre = Fr(2 ** n) * s_hat(2, d, eps_L) * Fr(1, 2 ** d) * Fr(1, 2 ** (d * n - n * (n + 1) // 2))
    for state, cs in stat2(E0, cyc).items():
        rho, delta, eta = invariants2(state, omega)
        I = inj2(n, rho, delta, eta, d, eps_L)
        if not I:
            continue
        for c, cnt in cs.items():
            tot += cnt * Fr(1, 2) ** (c * (N - 1)) * I if N >= 1 else cnt * I
    return tot * pre


def count_C2_lagrangian(E0, cyc):
    """The number of C with D_2(T_C) = 0.

    D_2(T_C) = 0 になる C の数。"""
    tot = 0
    for (E, c2), cs in stat2(E0, cyc).items():
        if E[0] == 0 and not c2:
            tot += sum(cs.values())
    return tot


# ---------------------------------------------------------------- odd primes p != 3 / 奇素数 p != 3

def psi_odd_sum(p, e0, detR0, u, n, d, N, delta_L):
    """sum_C p^{-k(N-1)} * 2 m_p(L) alpha_{p,prim} (the factor p^{e0 (N-1)/2} is multiplied outside).

    sum_C p^{-k(N-1)} * 2 m_p(L) alpha_{p,prim}（p^{e0 (N-1)/2} は外で掛ける）。"""
    lm = legendre(-1, p)
    s = d // 2
    eps = lm ** s * delta_L if d % 2 == 0 else 0
    pre = s_hat(p, d, eps) * Fr(1, p ** (d * n - n * (n + 1) // 2))
    tot = Fr(0)
    for k in range(e0 // 2 + 1):
        cnt = isotropic(p, e0, detR0, k)
        if not cnt:
            continue
        e = e0 - 2 * k
        rW = n - e
        detW = u * detR0 * lm ** k
        rest = d - rW
        if rest < 0:
            continue
        detrest = delta_L * detW
        if rest == 0 and (detrest != 1 or e):
            continue
        inj = Fr(order_O(p, d, delta_L), order_O(p, rest, detrest)) * emb_singular(p, rest, detrest, e)
        if not inj:
            continue
        tot += cnt * Fr(1, p) ** (k * (N - 1)) * inj if N >= 1 else cnt * inj
    return tot * pre


# ---------------------------------------------------------------- p = 3

def phi_of(d, s):
    """The Jordan sign phi of F (1^{phi(d-s)} 3^{phi s}).

    F の Jordan の符号 phi（1^{phi(d-s)} 3^{phi s}）。"""
    if s == 0:
        return 1
    return 1 if (d + 2 * s) % 8 == 0 else -1


def M3(n, delta):
    """The diagonal factor of Conway and Sloane at p = 3.

    Conway と Sloane の対角因子（p = 3）。"""
    if n == 0:
        return Fr(1)
    s = (n + 1) // 2
    r = Fr(1, 2)
    for i in range(1, s):
        r /= 1 - Fr(1, 9 ** i)
    if n % 2 == 0:
        r /= 1 - (-1) ** s * delta * Fr(1, 3 ** s)
    return r


def m3_K(N, n3, n9, delta3, delta9, u):
    """2 m_3(K) as (rational part, twice the exponent of the half-integral power of 3), or None.

    2 m_3(K) を（有理数の部分, 3 の半整数冪の指数の 2 倍）で返す。無ければ None。"""
    n1 = N - n3 - n9
    if n1 < 0:
        return None
    if n3 == 0 and delta3 != 1:
        return None
    if n9 == 0 and delta9 != 1:
        return None
    delta1 = u * delta3 * delta9
    if n1 == 0 and delta1 != 1:
        return None
    twice = n1 * n3 + 2 * n1 * n9 + n3 * n9
    return 2 * M3(n1, delta1) * M3(n3, delta3) * M3(n9, delta9), twice


def h_types(w, detw, h):
    """The types (e, f, phi) of the subspaces of dimension h, with their numbers in (n, det).

    次元 h の部分空間の型 (e, f, phi) と、(n, det) の中のその個数。"""
    out = []
    for e in range(h + 1):
        f = h - e
        for phi in ((1,) if f == 0 else (1, -1)):
            c = count_subspaces(3, e, f, phi, w, detw)
            if c:
                out.append((e, f, phi, c))
    return out


def anti_sum(w, detw, h, sB, dB, weight=None):
    """sum_{H in (w, detw), dim H = h} #{anti-isometric injections H -> (sB, dB)}.

    sum_{H in (w, detw), dim H = h} #{H -> (sB, dB) の反等長の単射}。"""
    tot = 0
    for e, f, phi, c in h_types(w, detw, h):
        emb = emb_type(3, e, f, phi * (-1) ** f, sB, dB)
        tot += c * emb
    return tot


def g_pairs(a, w, detw, sB, dB):
    """#{(v', y')}: pairs of elements of order 9 of A = <v> + W and B = <y> + W_B with q(v') + q(y') = 0; q(v) = 2a/9, a_K(y) = -a.

    #{(v', y')}：A = <v> + W、B = <y> + W_B の位数 9 の元の組で q(v') + q(y') = 0 のもの。q(v) = 2a/9、y の a_K = -a。"""
    NW = vector_counts_F3(w, detw)  # by the value of Q / Q の値ごと
    NB = vector_counts_F3(sB, dB)
    # q(w) = Q/3 = 2c/3, c = 2Q mod 3
    cW = [0, 0, 0]
    cB = [0, 0, 0]
    for Q in range(3):
        cW[(2 * Q) % 3] += NW[Q]
        cB[(2 * Q) % 3] += NB[Q]
    V = [0] * 9
    Y = [0] * 9
    for i in (1, 2, 4, 5, 7, 8):
        for c in range(3):
            V[(i * i * a + 3 * c) % 9] += cW[c]
            Y[(-i * i * a + 3 * c) % 9] += cB[c]
    return sum(V[t] * Y[(-t) % 9] for t in range(9))


def stat3(a2_blocks, w, detw):
    """Statistics of C_3: [(k', a', w', det', logC, count)]; a2_blocks is the list of a of the Z/9 blocks (q = 2a/9).

    C_3 の統計：[(k', a', w', det', logC, 個数)]。a2_blocks は Z/9 のブロックの a の列（q = 2a/9）。"""
    k = len(a2_blocks)
    out = []
    if k == 0:
        for c in range(w // 2 + 1):
            n = isotropic(3, w, detw, c)
            if n:
                out.append((0, (), w - 2 * c, detw * (-1) ** c, c, n))
        return out
    if k == 1:
        a = a2_blocks[0]
        for c in range(w // 2 + 1):
            n = isotropic(3, w, detw, c)
            if not n:
                continue
            out.append((0, (), w - 2 * c, detw * (-1) ** c, c + 1, n))
            out.append((1, (a,), w - 2 * c, detw * (-1) ** c, c, n * 3 ** c))
        return out
    return stat3_brute(a2_blocks, w, detw)


def stat3_brute(a_list, w, detw):
    """Full enumeration when there are several Z/9: q(x) = sum 2 a_i x_i^2 / 9 + sum 2 c_j y_j^2 / 3.

    Z/9 が複数のときの全列挙：q(x) = sum 2 a_i x_i^2 / 9 + sum 2 c_j y_j^2 / 3。"""
    k = len(a_list)
    diag = [1] * (w - 1) + ([1 if detw == 1 else 2] if w >= 1 else [])
    # Q = diag[j] y_j^2, q = Q/3
    mods = [9] * k + [3] * w

    def q(x):
        v = Fr(0)
        for i in range(k):
            v += Fr(2 * a_list[i] * x[i] * x[i], 9)
        for j in range(w):
            v += Fr(4 * diag[j] * x[k + j] * x[k + j], 3)  # q = 4Q/3 (even numerator) / 偶数の分子
        return mod2(v)

    def bil(x, y):
        v = Fr(0)
        for i in range(k):
            v += Fr(2 * a_list[i] * x[i] * y[i], 9)
        for j in range(w):
            v += Fr(diag[j] * x[k + j] * y[k + j], 3)
        return v % 1
    els = list(itertools.product(*[range(m) for m in mods]))
    iso = [x for x in els if any(x) and q(x) == 0]

    def add(x, y):
        return tuple((a + b) % m for a, b, m in zip(x, y, mods))

    def span(gens):
        S = {tuple([0] * len(mods))}
        frontier = list(S)
        while frontier:
            nxt = []
            for s in frontier:
                for g in gens:
                    t = add(s, g)
                    if t not in S:
                        S.add(t)
                        nxt.append(t)
            frontier = nxt
        return frozenset(S)
    zero = frozenset({tuple([0] * len(mods))})
    seen = {zero}
    stack = [zero]
    while stack:
        C = stack.pop()
        for x in iso:
            if x in C:
                continue
            if all(bil(x, y) == 0 for y in C):
                D = span(list(C) + [x])
                if D not in seen:
                    seen.add(D)
                    stack.append(D)
    tally = Counter()
    for C in seen:
        perp = [x for x in els if all(bil(x, y) == 0 for y in C)]
        Cset = C
        # data of the quotient: the elements of order 9, the rank of order 3, the class of a of the Z/9 part, det of W
        # 商の情報：位数 9 の元の数、位数 3 の階数、Z/9 部分の a の類、W の det
        # the elements of the quotient (representatives) / 商の元（代表）
        reps = {}
        for x in perp:
            key = min(add(x, c) for c in Cset)
            reps[key] = x
        qsize = len(reps)
        order9 = [x for x in reps.values() if tuple((3 * c) % m for c, m in zip(x, mods)) not in Cset and any((3 * c) % m for c, m in zip(x, mods))]
        # k' is the rank of 3 Q / k' は 3 Q の階数
        three = {min(add(tuple((3 * c) % m for c, m in zip(x, mods)), c2) for c2 in Cset) for x in reps.values()}
        # |3Q| = 3^{k'} (the exponent of Q is at most 9, so Q = (Z/9)^{k'} + (Z/3)^{w'})
        # |3Q| = 3^{k'}（Q の指数は 9 以下なので Q = (Z/9)^{k'} + (Z/3)^{w'}）
        kp = round(math.log(len(three), 3))
        assert 3 ** kp == len(three) and qsize % 9 ** kp == 0, (len(three), qsize)
        # invariants: the quotient is (Z/9)^{k'} + F_3^{w'} (orthogonal sum) / 不変量：商 = (Z/9)^{k'} と F_3^{w'} の直交和
        wp = 0
        v = qsize // 9 ** kp
        while v > 1:
            v //= 3
            wp += 1
        # the form is fixed by the class of a of the Z/9 part and det of W; decided by the fingerprint of the distribution of q
        # 形は Z/9 の a の類と W の det で決まる。q の分布の指紋で決める
        fp = Counter(q(x) for x in reps.values())
        tally[(kp, wp, tuple(sorted(fp.items())), int(math.log(len(C), 3) + 0.5))] += 1
    # turn the fingerprints into (a', det') / 指紋を (a', det') に直す
    out = []
    for (kp, wp, fp, logC), n in tally.items():
        found = None
        cls = set()
        a_opts = list(itertools.product((1, 2), repeat=kp)) if kp else [()]
        for al in a_opts:
            if tuple(sorted(al)) != al:
                continue
            for dt in ((1, -1) if wp else (1,)):
                if _fingerprint(al, wp, dt) == fp:
                    found = (al, dt)
                    cls.add((delta9_of(al), dt))
        assert found is not None, (kp, wp, fp)
        assert len(cls) == 1, (kp, wp, fp, cls)  # all candidates with this fingerprint have the same form / 指紋が合う候補は、どれも同じ形
        out.append((kp, found[0], wp, found[1], logC, n))
    return out


def _fingerprint(al, w, dt):
    """The distribution of q on (Z/9)^k + F_3^w with the given a and det.

    与えられた a と det の (Z/9)^k + F_3^w 上の q の分布。"""
    diag = [1] * (w - 1) + ([1 if dt == 1 else 2] if w >= 1 else [])
    mods = [9] * len(al) + [3] * w
    c = Counter()
    for x in itertools.product(*[range(m) for m in mods]):
        v = Fr(0)
        for i, a in enumerate(al):
            v += Fr(2 * a * x[i] * x[i], 9)
        for j in range(w):
            v += Fr(4 * diag[j] * x[len(al) + j] * x[len(al) + j], 3)
        c[mod2(v)] += 1
    return tuple(sorted(c.items()))


def delta9_of(a_tuple):
    """The determinant class of the Z/9 part (product of the Legendre symbols of 2a, q = 2a/9).

    Z/9 部分の行列式の類（q = 2a/9 の 2a のルジャンドル記号の積）。"""
    r = 1
    for a in a_tuple:
        r *= legendre(2 * a, 3)
    return r


def terms3(kp, a_t, w, detw, s, N, phi, u):
    """sum mult * 2 m_3(K) for the 3-part of T', as {parity of the half-integral power: rational number}.

    T' の 3 部分についての sum mult * 2 m_3(K) を {半整数冪の偶奇: 有理数} で返す。"""
    out = {0: Fr(0), 1: Fr(0)}

    def add_term(mult, n3, n9, d3, d9):
        if not mult:
            return
        r = m3_K(N, n3, n9, d3, d9, u)
        if r is None:
            return
        val, tw = r
        par = tw % 2
        out[par] += mult * val * Fr(3) ** ((tw - par) // 2)

    if kp == 0:
        for h in range(w + 1):
            sB = s - w + 2 * h
            if sB < 0 or sB > N:
                continue
            d3 = phi * detw * (-1) ** h
            if sB == 0 and d3 != 1:
                continue
            add_term(anti_sum(w, detw, h, sB, d3), sB, 0, d3, 1)
        return out
    if kp == 1:
        a = a_t[0]
        d9K = -delta9_of(a_t)
        # lambda = 0: 3v -> +-3y, H_1 in W, 3^h choices of mu / 3v -> +-3y、H_1 in W、mu が 3^h 通り
        for h in range(w + 1):
            sB = s - 2 - w + 2 * h
            if sB < 0 or sB + 1 > N:
                continue
            d3 = phi * detw * (-1) ** (1 + h)
            if sB == 0 and d3 != 1:
                continue
            add_term(2 * 3 ** h * anti_sum(w, detw, h, sB, d3), sB, 1, d3, d9K)
        # lambda != 0: Gamma contains (v', y') of order 9; the rest is a graph between v'^perp and y'^perp
        # Gamma が位数 9 の (v', y') を含む。残りは v'^perp と y'^perp の間のグラフ
        for h in range(w + 1):
            sB = s - w + 2 * h
            if sB < 0 or sB + 1 > N:
                continue
            d3 = phi * detw * (-1) ** h
            if sB == 0 and d3 != 1:
                continue
            pairs = g_pairs(a, w, detw, sB, d3)
            g = Fr(pairs, 6)
            add_term(g * anti_sum(w, detw, h, sB, d3) / 3 ** h, sB, 1, d3, d9K)
        return out
    if kp == 2:
        # only Gamma-bar = 0 is implemented (gamma is an anti-isometry 3A -> 3B, |O_2| choices); stop if other terms are needed
        # Gamma-bar = 0 だけを実装する（gamma は 3A -> 3B の反等長、|O_2| 通り）。ほかの項が要るなら止める
        sB0 = s - 4 - w
        for h in range(1, w + 3):
            sB = s - 4 - w + 2 * h
            if 0 <= sB <= N - 2:
                raise NotImplementedError(f"a term with two Z/9 and Gamma-bar != 0 is needed: s={s}, N={N}, w={w}, h={h}")
        if 0 <= sB0 <= N - 2:
            d3 = phi * detw
            if not (sB0 == 0 and d3 != 1):
                dform = delta9_of(a_t)
                tau = (-1) * dform  # the form <a, a'> of rank 2 over F_3, from its discriminant / F_3 の 2 次元の形 <a, a'>：判別から
                add_term(order_O(3, 2, dform), sB0, 2, d3, dform)
        return out
    raise NotImplementedError("three or more Z/9")


# ---------------------------------------------------------------- L-values / L 値

_bern = {}


def bernoulli_numbers(n):
    """The Bernoulli numbers B_0, ..., B_n.

    Bernoulli 数 B_0, ..., B_n。"""
    if n in _bern:
        return _bern[n]
    B = [Fr(0)] * (n + 1)
    B[0] = Fr(1)
    for m in range(1, n + 1):
        B[m] = -sum(comb(m + 1, k) * B[k] for k in range(m)) / (m + 1)
    _bern[n] = B
    return B


def bernoulli_poly(n, x):
    """The Bernoulli polynomial B_n(x).

    Bernoulli 多項式 B_n(x)。"""
    B = bernoulli_numbers(n)
    return sum(comb(n, k) * B[k] * x ** (n - k) for k in range(n + 1))


def kronecker(D, n):
    """The Kronecker symbol (D | n) (n > 0).

    Kronecker 記号 (D | n)（n > 0）。"""
    if n == 0:
        return 1 if abs(D) == 1 else 0
    r = 1
    v = 0
    while n % 2 == 0:
        n //= 2
        v += 1
    if v:
        if D % 2 == 0:
            return 0
        r *= (1 if D % 8 in (1, 7) else -1) ** v
    # Jacobi
    a = D % n
    res = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                res = -res
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            res = -res
        a %= n
    return r * res if n == 1 else 0


def fundamental_disc(D):
    """The fundamental discriminant of Q(sqrt(D)).

    Q(sqrt(D)) の基本判別式。"""
    s = 1 if D > 0 else -1
    m = abs(D)
    for p, e in factor(m).items():
        if e % 2 == 0:
            m //= p ** e
        else:
            m //= p ** (e - 1)
    d = s * m
    return d if d % 4 == 1 else 4 * d


@lru_cache(maxsize=None)
def std_rational(N, D0):
    """The rational part of c_inf(N) zeta(2)...zeta(2s-2) L(N/2, chi_{D0}) (without sqrt(f)).

    c_inf(N) zeta(2)...zeta(2s-2) L(N/2, chi_{D0}) の有理数の部分（sqrt(f) を除く）。"""
    r = Fr(2)
    for j in range(1, N + 1):
        if j % 2 == 0:
            r *= factorial(j // 2 - 1)
        else:
            k = (j - 1) // 2
            r *= Fr(factorial(2 * k), 4 ** k * factorial(k))
    s = (N + 1) // 2
    for j in range(1, s):
        B = bernoulli_numbers(2 * j)[2 * j]
        r *= abs(B) * 2 ** (2 * j) / (2 * factorial(2 * j))
    if N % 2 == 0 and N > 0:
        k = N // 2
        f = abs(D0)
        if f == 1:
            Bk = abs(bernoulli_numbers(k)[k])
        else:
            Bk = abs(f ** (k - 1) * sum(kronecker(D0, a) * bernoulli_poly(k, Fr(a, f)) for a in range(1, f + 1) if gcd(a, f) == 1))
        r *= Fr(1, 2) * (Fr(2, f)) ** k * Bk / factorial(k)
    return r


# ---------------------------------------------------------------- A(T)

class Type:
    """The local data of a root lattice T (filled by make_type).

    ルート格子 T の局所のデータ（make_type が埋める）。"""
    __slots__ = ("key", "n", "det", "E0", "cyc", "odd", "a9", "w", "detw", "u3", "omega", "aut", "c", "S")


_type_cache = {}


def make_type(key):
    """The local data of the root lattice with key = ((Y, m), ...).

    key = ((Y, m), ...) のルート格子の局所のデータ。"""
    if key in _type_cache:
        return _type_cache[key]
    t = Type()
    t.key = key
    n = 0
    det = 1
    E0 = (0, 0, 0)
    cyc = []
    odd = defaultdict(list)
    a9 = []
    w3 = []
    aut = 1
    for Y, m in key:
        n += Y[1] * m
        det *= det_irr(Y) ** m
        aut *= hm.aut_real(Y) ** m * factorial(m)
        disc = irr_disc(Y)
        for _ in range(m):
            for p, bl in disc.items():
                for b in bl:
                    if p == 2:
                        if b[0] == "P":
                            E0 = add_E(E0, (2, 0, 0 if b[2] == "U" else 4))
                        elif b[1] == 1:
                            E0 = add_E(E0, (1, 1, 1 if b[2] % 4 == 1 else 7))
                        else:
                            cyc.append(b)
                    elif p == 3:
                        if b[1] == 1:
                            w3.append(b[2] % 3)
                        else:
                            assert b[1] == 2
                            a9.append(((b[2] // 2) % 9))
                    else:
                        assert b[1] == 1, ("Z/p^2", Y)
                        odd[p].append(b[2] % p)
    t.n, t.det, t.E0, t.cyc = n, det, E0, tuple(cyc)
    t.aut = aut
    t.a9 = tuple(a9)
    t.w = len(w3)
    detw = 1
    for x in w3:
        detw *= legendre(x, 3)
    t.detw = detw
    d = det
    v3 = 0
    while d % 3 == 0:
        d //= 3
        v3 += 1
    t.u3 = legendre(d, 3)
    od = det
    while od % 2 == 0:
        od //= 2
    t.omega = od % 8
    t.odd = {}
    for p, xs in odd.items():
        v = 0
        dd = det
        while dd % p == 0:
            dd //= p
            v += 1
        detR = 1
        for x in xs:
            detR *= legendre(x, p)
        t.odd[p] = (len(xs), detR, legendre(dd, p))
    t.S = sorted(set([2, 3]) | set(t.odd.keys()))
    _type_cache[key] = t
    return t


_A_cache = {}


def A_value(key, d, s, kind="F"):
    """A(T) = sum_L r(T, L) / |Aut L|. kind = "F": the genus (d, s); kind = "K": the genus K (rank d - 1, discriminant Z/2 (q = 1/2) + v^perp); an integer kind: A_value_p.

        K is counted on the side of F: (L, iota) and (F, T + <6> -> F, r/3 in F^#) correspond one to one with equal
        stabilisers (s_r in Aut F removes the sign of r). So A_K(T) counts the embeddings of T'' = T + <6> into F, and for
        p != 3 the formula for T'' is used as it is; the isotropic subgroups of D_2(T'') = D_2(T) + <3/2> automatically
        contain the gluings r/2 + t mixed with the 2-part of T. At p = 3, F_3 = <6> + L_3, so T is embedded into L_3
        ((d-1, s-1), sign -phi, unit class -1).

    A(T) = sum_L r(T, L) / |Aut L|。kind = "F"：種 (d, s)。kind = "K"：種 K（階数 d - 1、判別式 Z/2 (q = 1/2) + v^perp）。整数の kind：A_value_p。

        K は F の側で数える：(L, iota) と (F, T + <6> -> F, r/3 in F^#) は 1 対 1 で、固定部分群も等しい（s_r in Aut F が r の符号を消す）。
        よって A_K(T) は T'' = T + <6> を F に埋める数で、p != 3 は T'' の式をそのまま使う。D_2(T'') = D_2(T) + <3/2> の等方部分群には
        r/2 + t の形（T の 2 部分と混ざる貼り合わせ）が自動で入る。p = 3 は F_3 = <6> + L_3 なので、L_3（(d-1, s-1)、符号 -phi、単数の類 -1）への T の埋め込み。"""
    ck = (key, d, s, kind)
    if ck in _A_cache:
        return _A_cache[ck]
    if isinstance(kind, int):
        v = A_value_p(key, d, s, kind)
        _A_cache[ck] = v
        return v
    t = make_type(key)
    if kind == "F":
        N = d - t.n
        E0, omega, n2t, v2extra = t.E0, t.omega, t.n, 0
        s3, phi3, u3 = s, phi_of(d, s), t.u3
        det_std = 3 ** s * t.det
        extra_unit = lambda p: 1
    else:
        assert s >= 1
        N = d - 1 - t.n
        E0, omega, n2t, v2extra = add_E(t.E0, (1, 1, 7)), (t.omega * 3) % 8, t.n + 1, 1
        s3, phi3, u3 = s - 1, -phi_of(d, s), -t.u3
        det_std = 2 * 3 ** (s - 1) * t.det
        extra_unit = lambda p: legendre(6, p)
    if N < 0:
        return Fr(0)
    eps_L = (-1) ** s
    # statistics of C at p = 3 / p = 3 の C の統計
    st3 = stat3(t.a9, t.w, t.detw)
    if N == 0:
        n3 = sum(cnt for kp, a_t, wp, dtp, logC, cnt in st3 if kp == 0 and wp == s3 and dtp == phi3)
        n2 = count_C2_lagrangian(E0, t.cyc)
        no = 1
        for p, (e0, detR, u) in t.odd.items():
            no *= isotropic(p, e0, detR, e0 // 2) if e0 % 2 == 0 else 0
        v = Fr(n2 * n3 * no)
        _A_cache[ck] = v
        return v
    # p != 3
    val = Fr(1)
    twice = defaultdict(int)  # twice the half-integral exponents, by prime / 素数ごとの半整数冪の 2 倍
    v2det = v2extra
    dd = t.det
    while dd % 2 == 0:
        dd //= 2
        v2det += 1
    twice[2] += v2det * (N - 1)
    val *= psi2_sum(E0, t.cyc, omega, n2t, d, N, eps_L)
    if val == 0:
        _A_cache[ck] = Fr(0)
        return Fr(0)
    for p, (e0, detR, u) in t.odd.items():
        delta_L = legendre(3 ** s, p)
        val *= psi_odd_sum(p, e0, detR, u * extra_unit(p), n2t, d, N, delta_L)
        twice[p] += e0 * (N - 1)
        if val == 0:
            _A_cache[ck] = Fr(0)
            return Fr(0)
    # p = 3
    tot = {0: Fr(0), 1: Fr(0)}
    for kp, a_t, wp, dtp, logC, cnt in st3:
        r = terms3(kp, a_t, wp, dtp, s3, N, phi3, u3)
        tot[0] += cnt * r[0]
        tot[1] += cnt * r[1]
    assert tot[0] == 0 or tot[1] == 0, (key, d, s, tot)
    par = 1 if tot[1] else 0
    v3val = tot[par]
    if v3val == 0:
        _A_cache[ck] = Fr(0)
        return Fr(0)
    twice[3] += par
    val *= v3val
    # G
    if N % 2:
        D0 = 1
    else:
        D0 = fundamental_disc((-1) ** (N // 2) * det_std)
    val *= std_rational(N, D0) if N >= 2 else Fr(1)
    if N >= 2:
        s_ = (N + 1) // 2
        for p in t.S:
            for i in range(1, s_):
                val *= 1 - Fr(1, p ** (2 * i))
            if N % 2 == 0:
                val *= 1 - kronecker(D0, p) * Fr(1, p ** (N // 2))
        if N % 2 == 0:
            for p, e in factor(abs(D0)).items():
                twice[p] += e
    # collect the half-integral powers / 半整数冪をまとめる
    r = Fr(1)
    for p, tw in twice.items():
        assert tw % 2 == 0, (key, d, s, dict(twice))
        r *= Fr(p) ** (tw // 2)
    val *= r
    _A_cache[ck] = val
    return val


def Mp(p, n, delta):
    """The diagonal factor of Conway and Sloane at an odd prime p.

    Conway と Sloane の対角因子（奇素数 p）。"""
    if n == 0:
        return Fr(1)
    s = (n + 1) // 2
    r = Fr(1, 2)
    for i in range(1, s):
        r /= 1 - Fr(1, p ** (2 * i))
    if n % 2 == 0:
        r /= 1 - legendre(-1, p) ** s * delta * Fr(1, p ** s)
    return r


def A_value_p(key, d, s, p0):
    """A(T) for the p0-elementary genus (kind = p0, p0 != 3). Only Z/p0 occurs for p0 (rank < 24); p = 3 is unimodular and Z/9 is allowed.

    p0 != 3 の p0-初等の種（kind = p0）の A(T)。p0 では Z/p0 だけが現れる範囲（階数 < 24）。p = 3 はユニモジュラーとして Z/9 も扱う。"""
    t = make_type(key)
    N = d - t.n
    if N < 0:
        return Fr(0)
    phi = 1 if s == 0 else (1 if (d + s * (p0 - 1)) % 8 == 0 else -1)
    eps_L = jacobi2(p0 ** s)
    e0p, detRp, up = t.odd.get(p0, (0, 1, legendre(t.det, p0) if t.det % p0 else 1))
    st3 = stat3(t.a9, t.w, t.detw)
    has3 = bool(t.w or t.a9)
    primes_other = [p for p in t.odd if p != p0]
    lm0 = legendre(-1, p0)
    if N == 0:
        np0 = 0
        for c in range(e0p // 2 + 1):
            w2, dt2 = e0p - 2 * c, detRp * lm0 ** c
            if w2 == s and dt2 == phi:
                np0 += isotropic(p0, e0p, detRp, c)
        n2 = count_C2_lagrangian(t.E0, t.cyc)
        n3 = sum(cnt for kp, a_t, wp, dtp, logC, cnt in st3 if kp == 0 and wp == 0)
        no = 1
        for p in primes_other:
            e0, detR, u = t.odd[p]
            no *= isotropic(p, e0, detR, e0 // 2) if e0 % 2 == 0 else 0
        return Fr(n2 * n3 * no * np0)
    val = Fr(1)
    twice = defaultdict(int)
    v2det = 0
    dd = t.det
    while dd % 2 == 0:
        dd //= 2
        v2det += 1
    twice[2] += v2det * (N - 1)
    val *= psi2_sum(t.E0, t.cyc, t.omega, t.n, d, N, eps_L)
    if val == 0:
        return Fr(0)
    for p in primes_other:
        e0, detR, u = t.odd[p]
        delta_L = legendre(p0 ** s, p)
        val *= psi_odd_sum(p, e0, detR, u, t.n, d, N, delta_L)
        twice[p] += e0 * (N - 1)
        if val == 0:
            return Fr(0)
    if has3:
        # p = 3 is unimodular: the primitive density depends only on T'/3T' (radical of dimension k' + w')
        # p = 3 はユニモジュラー：原始的な密度は T'/3T' だけで決まる（根基の次元 = k' + w'）
        delta_L = legendre(p0 ** s, 3)
        eps = (-1) ** (d // 2) * delta_L if d % 2 == 0 else 0
        pre = s_hat(3, d, eps) * Fr(1, 3 ** (d * t.n - t.n * (t.n + 1) // 2))
        tot = Fr(0)
        for kp, a_t, wp, dtp, logC, cnt in st3:
            e = kp + wp
            rest = d - (t.n - e)
            if rest < 0:
                continue
            detW = t.u3 * dtp * delta9_of(a_t)
            detrest = delta_L * detW
            if rest == 0 and (detrest != 1 or e):
                continue
            inj = Fr(order_O(3, d, delta_L), order_O(3, rest, detrest)) * emb_singular(3, rest, detrest, e)
            if inj:
                tot += cnt * Fr(1, 3) ** (logC * (N - 1)) * inj
        val *= tot * pre
        twice[3] += (t.w + 2 * len(t.a9)) * (N - 1)
        if val == 0:
            return Fr(0)
    # p0
    tot = {0: Fr(0), 1: Fr(0)}
    for c in range(e0p // 2 + 1):
        cnt = isotropic(p0, e0p, detRp, c)
        if not cnt:
            continue
        w2, dt2 = e0p - 2 * c, detRp * lm0 ** c
        for h in range(w2 + 1):
            sB = s - w2 + 2 * h
            if sB < 0 or sB > N:
                continue
            d3 = phi * dt2 * lm0 ** h
            if sB == 0 and d3 != 1:
                continue
            n1 = N - sB
            d1 = up * d3
            if n1 == 0 and d1 != 1:
                continue
            mult = 0
            for e, f, ph, cc in [(e, h - e, ph, count_subspaces(p0, e, h - e, ph, w2, dt2)) for e in range(h + 1) for ph in ((1,) if h == e else (1, -1))]:
                if cc:
                    mult += cc * emb_type(p0, e, f, ph * lm0 ** f, sB, d3)
            if not mult:
                continue
            tw = n1 * sB
            par = tw % 2
            tot[par] += cnt * mult * 2 * Mp(p0, n1, d1) * Mp(p0, sB, d3) * Fr(p0) ** ((tw - par) // 2)
    assert tot[0] == 0 or tot[1] == 0
    par = 1 if tot[1] else 0
    if not tot[par]:
        return Fr(0)
    twice[p0] += par
    val *= tot[par]
    D0 = 1 if N % 2 else fundamental_disc((-1) ** (N // 2) * p0 ** s * t.det)
    val *= std_rational(N, D0) if N >= 2 else Fr(1)
    if N >= 2:
        s_ = (N + 1) // 2
        S = set([2, p0]) | set(t.odd.keys()) | ({3} if has3 else set())
        for p in S:
            for i in range(1, s_):
                val *= 1 - Fr(1, p ** (2 * i))
            if N % 2 == 0:
                val *= 1 - kronecker(D0, p) * Fr(1, p ** (N // 2))
        if N % 2 == 0:
            for p, e in factor(abs(D0)).items():
                twice[p] += e
    r = Fr(1)
    for p, tw in twice.items():
        assert tw % 2 == 0, (key, d, s, dict(twice))
        r *= Fr(p) ** (tw // 2)
    return val * r


# ---------------------------------------------------------------- tables of root systems / ルート系の表

def all_types(rmax):
    """The keys of all root systems of rank <= rmax.

    階数 rmax 以下の全てのルート系のキー。"""
    out = []
    for T in hm.ade_types_upto(rmax):
        out.append(hm._t_key(T))
    return out


@lru_cache(maxsize=None)
def c_irr(Y):
    """The Möbius value of an irreducible root lattice."""
    t, n = Y
    if t == "A":
        return Fr((-1) ** n * factorial(n))
    if t == "D":
        return hm._egf_coeff_vals(max(n, 4))[1][n]
    return Fr(hm.c_exceptional(n))


def c_of(key):
    """The Moebius value c(T) = prod c(Y)^m.

    Moebius の値 c(T) = prod c(Y)^m。"""
    r = Fr(1)
    for Y, m in key:
        r *= c_irr(Y) ** m
    return r


def mu_empty(d, s, kind="F"):
    """mu_empty = sum_T c(T) A(T) / |Aut T| for the genus (d, s, kind).

    種 (d, s, kind) の mu_empty = sum_T c(T) A(T) / |Aut T|。"""
    tot = Fr(0)
    for key in all_types(d - 1 if kind == "K" else d):
        c = c_of(key)
        if not c:
            continue
        A = A_value(key, d, s, kind)
        if A:
            tot += c * A / make_type(key).aut
    return tot
