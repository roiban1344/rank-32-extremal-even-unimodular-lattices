"""Search an integral isometry between two Gram matrices (JSON) with bliss; if found, save T with T^T A T = B.
Usage: python3 iso.py a.json b.json T_out.json"""
import json, sys
import _paths  # noqa: F401
from rank32.bliss_automorphisms import Shell, isometry
a, b, out = sys.argv[1:4]
r = isometry(Shell(json.load(open(a)), a, threads=4), Shell(json.load(open(b)), b, threads=4))
print(a, b, r['isometric'], r.get('reason'), flush=True)
if r['isometric']:
    json.dump(r['transform'], open(out, 'w'))
