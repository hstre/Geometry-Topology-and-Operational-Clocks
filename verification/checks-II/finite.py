"""Python 3.9+, standard library. Run without -O."""
from math import gcd
from itertools import product
from collections import Counter
if not __debug__:
    raise RuntimeError("Enable assertions")
for e,s in product(range(2),repeat=2):
    # Determinantal divisors of the two relations on a,b. d is free.
    a,b,c,d=0,2,2*e,-s
    g=gcd(a,b,c,d)
    det=abs(a*d-b*c)
    inv=tuple(x for x in (g,det//g) if x>1)
    assert inv=={(0,0):(2,), (0,1):(), (1,0):(2,2),(1,1):(4,)}[e,s]
    print('twist',e,s,'free rank',2-e,'torsion',inv)

# Normalized bar chains mod 2 in C2 x Z, via the classifying map
# RP3 x S1 -> RP-infinity x S1. R = projective loop, U = circle.
R,U=(1,0),(0,1)
def add(a,b):
    return ((a[0]+b[0])%2,a[1]+b[1])
cycles=[[(R,R,R)],[(R,R,U),(R,U,R),(U,R,R)]]
for chain in cycles:
    bd=Counter()
    for a,b,c in chain:
        for edgepair in [(b,c),(add(a,b),c),(a,add(b,c)),(a,b)]:
            if (0,0) not in edgepair:
                bd[edgepair]+=1
    assert all(v%2==0 for v in bd.values())
tri=0
for N in range(1,65):
    # Every pair of adjacent edge labels and first-edge sign.
    for a,i,j in product(range(2),range(N),range(N)):
        z=i+(-1)**a*j
        k=z%N
        carry=(z-k)//N
        if N%2==0:
            # Binary lift differs from the original by twice a cochain.
            correction=i//2+(-1)**a*(j//2)-k//2
            assert ((i+a)*j-(N//2)*carry+correction)%2==0
        h=N
        while h%2==0:
            h//=2
        p=N//h
        # Cochains can differ by coboundary of floor(q/p).
        small=(i%p+(-1)**a*(j%p)-k%p)//p
        assert small==h*carry-(i//p+(-1)**a*(j//p)-k//p)
        tri+=1
    if N%2: continue
    for A in [0,1]:
        def q(g):
            return N//2*g[A]
        def obs(a,b,c):
            v=q(b)+(-1)**(A*b[0])*q(c)-q(add(b,c))
            assert v%N==0
            return a[0]*(v//N)%2
        pair=[sum(obs(*triple) for triple in chain)%2 for chain in cycles]
        assert pair==[1-A,A]
        assert q((1,1))%p==p//2
        if p>2: assert q((1,1))%(p//2)==0
        if N in [2,4,6,8]:
            print('N',N,'A=t' if A else 'A=0','B=t','pairings',pair)
print('Passed',tri,'signed triangle tests. Both cycles checked for even N through 64.')

# Independent checks on the spin test spaces.
# Multiply normal forms f^v b^i a^j d^l in the infinite group.
def mul(g,h,k):
    v,i,j,l=g
    V,I,J,L=h
    return (v+(-1)**((j+l)%2)*V,
            i+(-1)**(j%2)*(I+k*(l%2)*(J%2)),
            j+(-1)**(l%2)*J,l+L)
def carry(g,h,k):
    return ((-1)**(g[3]%2)*h[0]+g[0]-mul(g,h,k)[0])//2
for k in (0,1):
    for g,h in product(product(range(-1,2),repeat=4),repeat=2):
        gh=mul(g,h,k)
        assert (g[1]+h[1]-gh[1]-k*g[3]*h[2])%2==0
        assert (carry(g,h,k)-g[2]*h[0])%2==0
    print('k =',k,'signed integral fiber carry and shear identity passed')
# Explicit normalized bar 2-cycle in <a,d> for k=0, from da=a^-1 d.
a,d,ai=(0,0,1,0),(0,0,0,1),(0,0,-1,0)
C=[(d,a),(ai,d),(ai,a)]
bd=Counter()
for g,h in C:
    bd.update([g,h,mul(g,h,0)])
assert all(n%2==0 or not any(g) for g,n in bd.items())
assert sum(g[3]*h[2] for g,h in C)%2==1
print('k = 0 Klein-bottle bar cycle pairs to one with t alpha')
# Crossed homomorphisms via actual relator words, sign only on d.
def deriv(word,u):
    v=0
    sign=1
    for ch in word:
        s=-1 if ch.lower()=='d' else 1
        v+=sign*u['fabd'.index(ch.lower())]*(1 if ch.islower() else -s)
        sign*=s
    return v
rels=['abAb','daD aB'.replace(' ',''),'dbDB','afAf','bfBF','dfDf']
for N in range(1,17):
    valid={u for u in product(range(N),repeat=4) if all(deriv(w,u)%N==0 for w in rels)}
    assert valid=={(f,a,0,d) for f,a,d in product(range(N),repeat=3) if 2*f%N==0}
print('M1 twisted crossed homomorphisms enumerated for N=1..16')
