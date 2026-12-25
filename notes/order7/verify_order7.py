"""Check of the description of the extremal lattices of rank 32 with an automorphism of order 7
by the sublattices F and Z (notes/order7/THEOREM.md).

Input: the directory of the release asset database-v2.tar.gz, unpacked (--db), and
data/largest-groups.jsonl of this repository (--largest). One core, about a minute.
Requires Python 3.12, numpy and cypari2 (pip install cypari2).

Convention for matrices: columns; g maps the coordinate vector x to g x, and g^T G g = G.
F = ker(h - 1), Z = ker(Phi_7(h)), both taken as primitive sublattices of L with matkerint.
G_Z, the centralizer of h|_Z in Aut Z (G_Z = U(Z) of [P1, §4.1.1]), is computed with PARI qfauto
on the pair of forms [G_Z, G_Z h_Z] (the transformations that preserve G_Z and commute with h_Z;
the commutation of the generators is checked as well).

Steps:
 1. Read the Gram matrices and generators of Aut L of the 13 lattices; check g^T G g = G.
 2. Classes of elements of order 7 in Aut L: by enumerating the group when |Aut L| <= 20000;
    for the larger groups one element of order 7 is formed from products of the generators
    (the mass identity of step 5 shows that there are no further classes).
 3. For each (L, h), construct F and Z and compute rank, det, minimum, |Aut F|, |U(Z)|;
    check that the F are isometric and the Z Hermitian-isometric (qfisom on pairs of forms).
 4. Count |Stab(phi)|, phi the gluing, inside Aut F x U(Z) from F, Z and the glue of L alone
    (without the group data of Aut L); |Stab(phi)| = |C(h)| by [P1, Prop. 4.1(iii)].
 5. For each Z check sum 1/|Stab| = |O(q_F)| / (|Aut F| |U(Z)|) ([P1, (4.1)]).
"""
import argparse, gzip, json, random, sys
from collections import Counter
from fractions import Fraction as Fr
import numpy as np
import cypari2

LABELS = ['32.48126558103142400.1', '32.91321742131200.1', '32.16911433728.1', '32.74317824.1',
          '32.44040192.1', '32.1548288.1', '32.322560.1', '32.16128.1', '32.4032.1', '32.2016.1',
          '32.896.1', '32.672.1', '32.224.1']
ORDER_O_QF = 225792          # |O(q_F)| = |GO_4^+(7)| = 2 * 7^2 * (7^2 - 1)^2 ([P1, Lemma 2.1(i)], certificate order_O_q)
AUT_F = 2304
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)
I32 = np.eye(32, dtype=np.int64)


def M(a):
    return pari.matrix(len(a), len(a[0]), [int(x) for r in a for x in r])


def npm(m):
    r, c = int(pari.matsize(m)[0]), int(pari.matsize(m)[1])
    return np.array([[int(m[i, j]) for j in range(c)] for i in range(r)], dtype=np.int64)


def enum(gens, n):
    I = np.eye(n, dtype=np.int64); seen = {I.tobytes(): I}; fr = [I]
    while fr:
        nf = []
        for x in fr:
            for g in gens:
                y = g @ x; b = y.tobytes()
                if b not in seen:
                    seen[b] = y; nf.append(y)
        fr = nf
    return list(seen.values())


def solve_mod7(A, b):
    """A m = b mod 7 (A has independent columns mod 7)."""
    A = [list(map(int, r)) for r in A % 7]; n = len(A); k = len(A[0])
    aug = [A[i] + [int(b[i]) % 7] for i in range(n)]; r = 0
    for c in range(k):
        p = next(i for i in range(r, n) if aug[i][c] % 7)
        aug[r], aug[p] = aug[p], aug[r]; inv = pow(aug[r][c], 5, 7)
        aug[r] = [x * inv % 7 for x in aug[r]]
        for i in range(n):
            if i != r and aug[i][c]:
                f = aug[i][c]; aug[i] = [(x - f * y) % 7 for x, y in zip(aug[i], aug[r])]
        r += 1
    assert all(aug[i][k] == 0 for i in range(r, n))
    return np.array([aug[i][k] for i in range(k)])


def rank7(m):
    return int(pari.matrank(M(m.tolist()) * pari.Mod(1, 7)))


def load(db, largest):
    idx = {}
    for l in gzip.open(f'{db}/index.jsonl.gz', 'rt'):
        a = json.loads(l)
        if a[0] in LABELS: idx[a[0]] = a
    out = {}
    byfile = {}
    for lab, (_, f, n) in idx.items(): byfile.setdefault(f, {})[n] = lab
    for f, m in byfile.items():
        for i, line in enumerate(gzip.open(f'{db}/{f}', 'rt')):
            if i in m:
                r = json.loads(line); u = r['gram']; G = [[0] * 32 for _ in range(32)]; k = 0
                for a in range(32):
                    for b in range(a, 32): G[a][b] = G[b][a] = u[k]; k += 1
                out[r['label']] = {'gram': G, 'gens': [[g[32 * a:32 * a + 32] for a in range(32)] for g in r['generators']]}
    for l in open(largest):
        d = json.loads(l)
        if d['label'] in out:
            assert d['gram'] == out[d['label']]['gram']
            out[d['label']]['p2'] = [c for c in d['profile']['action_on_L']['classes'] if c['order'] == 7]
    assert set(out) == set(LABELS)
    return out


def classes_of_order7(lab, d):
    G = np.array(d['gram'], dtype=np.int64); gens = [np.array(g, dtype=np.int64) for g in d['gens']]
    for g in gens: assert (g.T @ G @ g == G).all()
    N = int(lab.split('.')[1])
    if N <= 20000:
        els = enum(gens, 32); assert len(els) == N
        o7 = {x.tobytes(): x for x in els if not (x == I32).all() and (np.linalg.matrix_power(x, 7) == I32).all()}
        invs = [np.round(np.linalg.inv(y)).astype(np.int64) for y in els]
        rem = set(o7); res = []
        while rem:
            b = rem.pop(); x = o7[b]
            cl = {(yi @ x @ y).tobytes() for y, yi in zip(els, invs)}
            rem -= cl
            res.append({'h': x, 'class_size': len(cl), 'centralizer_from_group': N // len(cl), 'method': 'enumeration'})
        return res, len(o7)
    rng = random.Random(1)
    while True:
        x = I32.copy()
        for _ in range(30): x = x @ rng.choice(gens)
        y = x.copy(); o = None
        for k in range(1, 5000):
            if (y == I32).all(): o = k; break
            y = y @ x
        if o and o % 7 == 0:
            h = np.linalg.matrix_power(x, o // 7); break
    assert len(d['p2']) == 1
    return [{'h': h, 'class_size': d['p2'][0]['size'], 'centralizer_from_group': d['p2'][0]['centralizer'],
             'method': 'random element; one class by the profile of the second paper'}], None


def components(Gl, h):
    G = M(Gl); hp = M(h.tolist()); Id = pari.matid(32)
    BF = pari.matkerint(hp - Id)
    P = Id
    for i in range(1, 7): P = P + hp**i
    BZ = pari.matkerint(P)
    GF = BF.mattranspose() * G * BF; GZ = BZ.mattranspose() * G * BZ
    hZ = pari.matsolve(BZ.mattranspose() * BZ, BZ.mattranspose() * hp * BZ); assert BZ * hZ == hp * BZ
    return G, BF, BZ, GF, GZ, hZ


def stabilizer_order(G, BF, BZ, GF, GZ, hZ):
    cF = npm(7 * (GF**-1) * BF.mattranspose() * G) % 7     # F^#/F-coordinates (times 7) of the basis of L
    cZ = npm(7 * (GZ**-1) * BZ.mattranspose() * G) % 7
    cols = []
    for t in range(32):
        if rank7(cF[:, cols + [t]]) == len(cols) + 1: cols.append(t)
        if len(cols) == 4: break
    U, V = cF[:, cols], cZ[:, cols]                        # phi(u_i) = v_i
    for t in range(32):                                    # L/(F+Z) is the graph of phi
        assert ((V @ solve_mod7(U, cF[:, t]) - cZ[:, t]) % 7 == 0).all()
    AF = pari.qfauto(GF, [1, 0]); AU = pari.qfauto([GZ, GZ * hZ], [1, 0])
    eF = enum([npm(g) for g in AF[1]], 8); eU = enum([npm(g) for g in AU[1]], 24)
    assert len(eF) == int(AF[0]) and len(eU) == int(AU[0])
    cnt = Counter(tuple(((b @ V) % 7).flatten()) for b in eU)
    s = 0
    for a in eF:                                           # (a, b) in Stab  <=>  b phi(u_i) = phi(a u_i)
        AUm = (a @ U) % 7
        m = np.stack([solve_mod7(U, AUm[:, i]) for i in range(4)], axis=1)
        s += cnt.get(tuple(((V @ m) % 7).flatten()), 0)
    commute = all(g * hZ == hZ * g and g.mattranspose() * GZ * g == GZ for g in AU[1])
    return s, int(AF[0]), int(AU[0]), commute


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--db', required=True); ap.add_argument('--largest', required=True)
    ap.add_argument('--out', default='results.json'); a = ap.parse_args()
    data = load(a.db, a.largest)
    rows = []; F0 = None; Zrep = {}
    for lab in LABELS:
        cls, n7 = classes_of_order7(lab, data[lab])
        for j, c in enumerate(cls):
            G, BF, BZ, GF, GZ, hZ = components(data[lab]['gram'], c['h'])
            stab, autF, U, commute = stabilizer_order(G, BF, BZ, GF, GZ, hZ)
            r = {'label': lab, 'class': j, 'class_size': c['class_size'], 'method': c['method'],
                 'order7_elements': n7, 'centralizer_from_group': c['centralizer_from_group'], 'stab_from_gluing': stab,
                 'rank_F': int(pari.matsize(BF)[1]), 'det_F': int(pari.matdet(GF)), 'min_F': int(pari.qfminim(GF)[1]),
                 'kiss_F': int(pari.qfminim(GF, 4, 0)[0]), 'aut_F': autF,
                 'rank_Z': int(pari.matsize(BZ)[1]), 'det_Z': int(pari.matdet(GZ)), 'min_Z': int(pari.qfminim(GZ)[1]),
                 'kiss_Z': int(pari.qfminim(GZ, 4, 0)[0]), 'U_Z': U, 'U_Z_generators_commute_with_h': commute}
            if F0 is None:
                F0 = GF; r['F_7_modular'] = pari.qfisom(GF, 7 * GF**-1) != 0
            r['F_isometric_to_first'] = pari.qfisom(F0, GF) != 0
            if U not in Zrep:
                Zrep[U] = (GZ, hZ); r['Z_hermitian_isometric_to_rep'] = True; r['Z_rep'] = True
                r['galois_twists_isometric'] = [k for k in range(1, 7) if pari.qfisom([GZ, GZ * hZ], [GZ, GZ * hZ**k]) != 0]
                r['aut_Z_plain'] = int(pari.qfauto(GZ, [1, 0])[0])
            else:
                G0, h0 = Zrep[U]; r['Z_hermitian_isometric_to_rep'] = pari.qfisom([G0, G0 * h0], [GZ, GZ * hZ]) != 0
            print(json.dumps(r), flush=True); rows.append(r)
    reps = sorted(Zrep)
    cross = {f'{reps[i]}-{reps[j]}': pari.qfisom(Zrep[reps[i]][0], Zrep[reps[j]][0]) != 0
             for i in range(3) for j in range(i + 1, 3)}
    mass = {}
    for U in reps:
        st = [r['stab_from_gluing'] for r in rows if r['U_Z'] == U]
        lhs = sum(Fr(1, s) for s in st); rhs = Fr(ORDER_O_QF, AUT_F * U)
        mass[U] = {'stabilizers': sorted(st), 'lhs': str(lhs), 'rhs': str(rhs), 'equal': lhs == rhs}
    ok = (all(r['stab_from_gluing'] == r['centralizer_from_group'] and r['F_isometric_to_first'] and
              r['Z_hermitian_isometric_to_rep'] and r['U_Z_generators_commute_with_h'] and r['min_F'] == 4 and
              r['min_Z'] == 4 and r['det_F'] == r['det_Z'] == 7**4 and r['aut_F'] == AUT_F for r in rows)
          and all(m['equal'] for m in mass.values()) and not any(cross.values()) and reps == [1344, 4116, 8064])
    res = {'rows': rows, 'Z_plain_isometric_between_classes': cross, 'mass_identity': mass, 'all_checks': ok}
    with open(a.out, 'w') as f: json.dump(res, f, indent=1)
    print(json.dumps({'mass_identity': mass, 'Z_plain_isometric_between_classes': cross, 'all_checks': ok}))
    sys.exit(0 if ok else 1)


if __name__ == '__main__':
    main()
