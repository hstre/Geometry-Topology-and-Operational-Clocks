"""Count even/odd tensor components directly, then remove two trivial axes algebraically."""
from itertools import combinations as choose,combinations_with_replacement as symmetric
from math import prod
def count(v,p):
    return sum(prod(a) for a in choose(v,p))
for r,parity,expect in [(1,-1,(28,-28)),(1,1,(28,28)),(2,1,(16,0))]:
    v=[-1]*r+[1]*(9-r)
    t=sum(prod(a) for a in symmetric(v,2))-1
    c=parity*count(v,3)
    assert (t,c)==expect
    w=v+[1,1]
    assert sum(prod(a) for a in symmetric(w,2))-2*sum(w)==t
    assert parity*(count(w,3)-2*count(w,2)+3*sum(w)-4)==c
    print('negative axes, parity, traces, projected bosonic modes',r,parity,t,c,(128+t+c)//2)
