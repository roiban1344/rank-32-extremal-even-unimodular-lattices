"""Gram matrices of the four bases of H. Chen, arXiv:1306.1432v8, §§12–13 (the V![...] of the TeX source).
Usage: python3 chen_gram.py <main.tex of the arXiv e-print> <output directory>
Scale: (sqrt(2)/3)^2 = 2/9 for the first two, (1/3)^2 = 1/9 for the last two (sqrt(2)/3 T32 and 1/3 T4_32 in the source)."""
import json, re, sys
from fractions import Fraction as F
tex, out = sys.argv[1], sys.argv[2]
lines = open(tex, errors='replace').read().split('\n')
starts = [1286, 1481, 1677, 1819]          # line of v1 in the TeX source of v8
scales = [F(2, 9), F(2, 9), F(1, 9), F(1, 9)]
for k, (s, sc) in enumerate(zip(starts, scales), 1):
    seg = '\n'.join(lines[s - 1:s + 400])
    vs = {}
    for n, b in re.findall(r'v(\d+)\s*:=\s*V\s*!\s*\[([^\]]*)\]', seg, re.S):
        n = int(n)
        if n in vs: break
        vs[n] = [F(x) for x in re.sub(r'[\s\\$]', '', b).split(',')]
        if n == 32: break
    V = [vs[i] for i in range(1, 33)]
    G = [[sc * sum(a * b for a, b in zip(u, v)) for v in V] for u in V]
    assert all(x.denominator == 1 for r in G for x in r)
    json.dump([[int(x) for x in r] for r in G], open(f'{out}/chen{k}.json', 'w'))
    print(k, 'written')
