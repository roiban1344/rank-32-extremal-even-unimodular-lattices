"""Check the isometries data/T_chen*.json between the lattices of H. Chen (data/chen*.json) and lattices of the
database: T^T G_chen T = G_db in integers, det T = ±1. Python 3 standard library only.
Usage: python3 check_chen.py <directory of the unpacked database-v2.tar.gz>"""
import gzip, json, sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parents[1] / 'data'
PAIRS = {1: '32.48126558103142400.1', 2: '32.48126558103142400.1', 3: '32.74317824.1', 4: '32.1548288.1'}

def gram_of(db, label):
    for l in gzip.open(db / 'index.jsonl.gz', 'rt'):
        lab, f, n = json.loads(l)
        if lab == label:
            break
    for i, l in enumerate(gzip.open(db / f, 'rt')):
        if i == n:
            u = json.loads(l)['gram']
            G = [[0] * 32 for _ in range(32)]; k = 0
            for a in range(32):
                for b in range(a, 32):
                    G[a][b] = G[b][a] = u[k]; k += 1
            return G

def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def det(M):
    M = [[Fraction(x) for x in r] for r in M]; n = len(M); d = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return 0
        if p != c:
            M[c], M[p] = M[p], M[c]; d = -d
        d *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            M[r] = [a - f * b for a, b in zip(M[r], M[c])]
    return d

db = Path(sys.argv[1])
ok = True
for k, label in PAIRS.items():
    A = json.load(open(HERE / f'chen{k}.json')); T = json.load(open(HERE / f'T_chen{k}.json'))
    B = gram_of(db, label)
    Tt = [list(r) for r in zip(*T)]
    good = mul(mul(Tt, A), T) == B and abs(det(T)) == 1
    print(f'Chen{k} -> {label}:', 'ok' if good else 'FAILED')
    ok &= good
sys.exit(0 if ok else 1)
