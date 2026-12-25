"""Write the Gram matrix and the generators of Aut L of the given labels from the database in GAP format.
Usage: python3 extract.py label ..."""
import json,gzip,sys,os
from _paths import DB
labels=set(sys.argv[1:])
idx={}
for l in gzip.open(os.path.join(DB,'index.jsonl.gz'),'rt'):
    lab,f,n=json.loads(l)
    if lab in labels: idx.setdefault(f,{})[n]=lab
for f,m in idx.items():
    for i,l in enumerate(gzip.open(os.path.join(DB,f),'rt')):
        if i in m:
            r=json.loads(l); lab=r['label']; assert lab==m[i]
            gens=[[g[32*a:32*a+32] for a in range(32)] for g in r['generators']]
            with open(lab+'.g','w') as o:
                o.write('GENS:=%s;;\n'%json.dumps(gens))
                u=r['gram']; G=[[0]*32 for _ in range(32)]; k=0
                for a in range(32):
                    for b in range(a,32): G[a][b]=G[b][a]=u[k]; k+=1
                o.write('gram:=%s;;\n'%json.dumps(G))
print('ok')
