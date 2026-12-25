"""Gram matrix of the lattice of the extremal Type II Z4-code with residue code RM(1,5) and torsion code RM(3,5)
([Har11, Prop. 3.7]) by Construction A4; writes z4rm.json."""
import itertools, json
import numpy as np
# RM(r,5): evaluations of monomials of degree<=r on F2^5
pts=list(itertools.product([0,1],repeat=5))
def rm(r):
    rows=[]
    for d in range(r+1):
        for S in itertools.combinations(range(5),d):
            rows.append([int(all(p[i] for i in S)) for p in pts])
    return rows
R1=rm(1); R3=rm(3)
gens=[r for r in R1]+[[2*x for x in r] for r in R3]+[[4 if i==j else 0 for i in range(32)] for j in range(32)]
# Hermite normal form over Z by integer row reduction
M=[list(r) for r in gens]
def hnf(M):
    M=[r[:] for r in M]; n=len(M[0]); out=[]; 
    rows=M
    for c in range(n):
        piv=[r for r in rows if r[c]!=0]
        rest=[r for r in rows if r[c]==0]
        while len(piv)>1:
            piv.sort(key=lambda r:abs(r[c]))
            p=piv[0]; new=[p]
            for r in piv[1:]:
                q=r[c]//p[c]; r2=[a-q*b for a,b in zip(r,p)]
                (new if r2[c]!=0 else rest).append(r2)
            piv=new
        if piv:
            p=piv[0]
            if p[c]<0: p=[-a for a in p]
            out.append(p)
        rows=rest
    return out
B=hnf(M); assert len(B)==32
B=np.array(B,dtype=object)
G=(B.dot(B.T))
assert all(x%4==0 for x in G.flat)
G=[[int(x)//4 for x in r] for r in G]
print('even',all(G[i][i]%2==0 for i in range(32)))
json.dump(G,open('z4rm.json','w')); open('z4rm.g','w').write('GRAM:=%s;;\n'%json.dumps(G))
