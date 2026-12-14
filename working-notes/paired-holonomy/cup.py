"""Mod-two simplicial cup products on a triangulated Klein bottle Q."""
from itertools import product, combinations
from collections import Counter
from math import comb

for n in (4,5,8,11):
    # Unit square in grid units n, horizontal period n, reflected vertical seam.
    def lift(x,y):
        a,y0=divmod(y,n)
        b,x0=divmod((-1)**a*x,n)
        return (x0,y0),(a%2,b%2)
    edges={}
    counts=Counter()
    faces=set()
    for x,y in product(range(n),repeat=2):
        p,q,r,s=lift(x,y),lift(x+1,y),lift(x+1,y+1),lift(x,y+1)
        for tri in ((p,q,r),(p,r,s)):
            tri=sorted(tri)
            faces.add(tuple(v for v,_ in tri))
            for (v,g),(w,h) in combinations(tri,2):
                value=tuple(i^j for i,j in zip(g,h))
                assert v<w and edges.setdefault((v,w),value)==value
                counts[v,w]+=1
    assert len(faces)==2*n*n and set(counts.values())=={2}
    for a,b,c in faces:
        assert all(edges[a,b][i]^edges[b,c][i]==edges[a,c][i] for i in (0,1))
    def cup(i,j):
        return sum(edges[a,b][i]*edges[b,c][j] for a,b,c in faces)%2
    table=[cup(i,j) for i,j in product(range(2),repeat=2)]
    assert table==[0,1,1,1]
    w=[(comb(m+2,2)*cup(1,1)+(m+2)*cup(0,1))%2 for m in (1,3,5)]
    assert w==[0,1,0]
    print(len(faces),'triangles: aa ab ba bb',table,'w2 for m=1,3,5',w)
