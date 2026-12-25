"""Compute |Aut| of each Gram matrix (JSON) with bliss. Usage: python3 aut.py a.json [b.json ...]"""
import json, sys, time
import _paths  # noqa: F401
from rank32.bliss_automorphisms import Shell, automorphisms
for path in sys.argv[1:]:
    G = json.load(open(path))
    t = time.time(); s = Shell(G, path, threads=4)
    r = automorphisms(s)
    print(path, r['order'], round(time.time()-t), flush=True)
    json.dump(r, open(path.removesuffix('.json') + '-aut.json', 'w'))
