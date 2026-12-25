"""Search isometries for pairs [i, label] (JSON list) between D32_i.json and <label>.json; save T_D32_i.json."""
import json,sys
import _paths
from rank32.bliss_automorphisms import Shell, isometry
for a,b in json.load(open(sys.argv[1])):
    A=f'D32_{a}.json'
    r=isometry(Shell(json.load(open(A)),A,threads=2),Shell(json.load(open(b+'.json')),b,threads=2))
    print(a,b,r['isometric'],flush=True)
    if r['isometric']: json.dump(r['transform'],open(f'T_D32_{a}.json','w'))
