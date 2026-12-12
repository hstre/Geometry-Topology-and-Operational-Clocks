"""Additional finite checks. No external dependencies. Run without -O."""
from itertools import product
if not __debug__:
    raise RuntimeError("Enable assertions")

def transport(a,b,n,d):
    return ((-1)**a*n,d^(b*(n%2)))

def orbit_tests():
    for a,b,c,e,n,d in product(range(2),range(2),range(2),range(2),range(-8,9),range(2)):
        assert transport(a,b,*transport(c,e,n,d))==transport(a^c,b^e,n,d)
        assert transport(a,b,*transport(a,b,n,d))==(n,d)
    assert {transport(0,b,1,0) for b in (0,1)}=={(1,0),(1,1)}
    flip=lambda x,y:(x^1,y^1)
    write=lambda x,y:(x,y^1)
    pairs=list(product(range(2),repeat=2))
    orbits={frozenset((p,flip(*p))) for p in pairs}
    assert len(orbits)==2
    for p in pairs:
        obs=lambda t:t[0]^t[1]
        assert obs(flip(*p))==obs(p)
        assert obs(write(*p))!=obs(p)
        assert flip(*write(*p))==write(*flip(*p))
    print("Independent transports compose. One odd label has one orbit. Paired labels give two orbits.")

# RP3 x S1 cellular cochains with an actual integral sign differential.
# Basis indexed by (RP degree,circle degree). Mod 2 product has t^4=s^2=0.
def cells(p):
    return [(i,p-i) for i in range(4) if p-i in (0,1)]
def delta(p,v,A):
    a,b=A
    out={x:0 for x in cells(p+1)}
    for (i,j),n in zip(cells(p),v):
        if i<3:out[i+1,j]+=n*(1+(-1)**(a+i+1))
        if j==0:out[i,1]+=n*(-1)**i*((-1)**b-1)
    return tuple(out.values())
def cup(p,B,v):
    terms=dict(zip(cells(p),v))
    return tuple((B[0]*terms.get((i-1,j),0)+B[1]*terms.get((i,j-1),0))%2
                 for i,j in cells(p+1))
def redker(p,A):
    # All entries of the differential are 0 or +/-2. The two columns
    # are either unrelated, zero or equal up to sign where they overlap.
    return {tuple(x%2 for x in v) for v in product((-1,0,1),repeat=len(cells(p)))
            if not any(delta(p,v,A))}
def tests():
    t=(1,0); zero=(0,0)
    assert cells(2)==[(1,1),(2,0)] and cells(3)==[(2,1),(3,0)]
    for A,F in [(t,(1,0)),(zero,(0,1))]:
        assert not any(delta(2,F,A))
        assert any(cup(2,t,F)) and not any(cup(2,zero,F))
        assert tuple(2*x for x in F) in {delta(1,w,A) for w in product((-1,0,1),repeat=2)}
    for A,B in product(product(range(2),repeat=2),repeat=2):
        im1={cup(1,B,x) for x in redker(1,A)}
        im2={cup(2,B,x) for x in redker(2,A)}
        b2=(0,B[0])
        d20=b2 not in im1
        d21=(B[0],0) not in im2
        if B==A or B==zero:assert not d20 and not d21
        if A==zero and B==t:
            assert d20 and d21 and len(im1)==2
        print(A,B,"predicted nonzero d2 in p=0,1:",d20,d21)
    # This evaluates the proposed formula, not a proof of spectral naturality.

if __name__=="__main__":
    orbit_tests()
    tests()
    print("All added checks passed.")
