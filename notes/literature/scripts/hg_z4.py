"""Lattices of the codes D32,i (i = 1..80, generator matrices [I16 | M_i]) of M. Harada, arXiv:1104.3925, §3.3,
by Construction A4, and |Aut| with bliss. The input z4-32.txt is the file distributed on the author's web page
(not included in this repository). Usage: python3 hg_z4.py z4-32.txt outdir [i ...]"""
import json, sys, time
import numpy as np
import _paths  # noqa: F401
from rank32.bliss_automorphisms import Shell, automorphisms

def matrices(path):
    blocks, cur = [], []
    for line in open(path):
        line = line.strip().rstrip(',')
        if not line:
            if cur: blocks.append(cur); cur = []
            continue
        if line.startswith('0') or line[0].isdigit():
            cur.append([int(x) for x in line.split(',')])
    if cur: blocks.append(cur)
    return blocks

def gram(M):
    M = np.array(M, dtype=np.int64)
    B = np.zeros((32, 32), dtype=np.int64)
    B[:16, :16] = np.eye(16, dtype=np.int64); B[:16, 16:] = M
    B[16:, 16:] = 4*np.eye(16, dtype=np.int64)
    G4 = B @ B.T
    assert (G4 % 4 == 0).all()
    G = G4 // 4
    assert (np.diag(G) % 2 == 0).all()
    assert round(abs(np.linalg.det(G))) == 1
    return G.tolist()

if __name__ == '__main__':
    Ms = matrices(sys.argv[1]); out = sys.argv[2]
    assert len(Ms) == 80 and all(len(m) == 16 for m in Ms)
    idx = [int(a) for a in sys.argv[3:]] or range(1, 81)
    for i in idx:
        G = gram(Ms[i-1]); json.dump(G, open(f'{out}/D32_{i}.json', 'w'))
        t = time.time(); s = Shell(G, f'D32_{i}', threads=4); r = automorphisms(s)
        print(i, r['order'], round(time.time()-t), flush=True)
