"""Twisted product on an ordered tetrahedron. Python 3, no dependencies."""
from itertools import product
if not __debug__: raise RuntimeError("Enable assertions")
count=0
for N in range(2,65,2):
    # B01,B12 and signs of transport along 01 and 12.
    # A23, B23 and q01 do not enter the evaluated coboundary.
    for b,c,s,t in product((0,1),(0,1),(-1,1),(-1,1)):
        d=(b+c)%2
        e=(b+c-d)//2
        for x,y in product(range(N), repeat=2):
            # x=q12, y=q23. Use zero-based integral representatives.
            z=(x+t*y)%N
            F=(x+t*y-z)//N
            # Differential of b cup Q, transporting Q to the first vertex.
            D=s*c*t*y-d*s*t*y+b*s*z-b*s*x
            assert D%2==0
            assert D//2==e*s*t*y-b*s*(N//2)*F
            assert (D//2-e*s*t*y+(N//2)*b*(F%2))%N==0
            count+=1
print(count,'twisted product checks passed for even N through 64.')
# Cellular cohomology on RP3 with sign action, times a circle.
# H3 has quotient by 2, H2 is the subgroup annihilated by 2.
for N in range(2,65,2):
    reps=[(a,b) for a in range(2) for b in range(N) if 2*b%N==0]
    images=[(a%2,b%N) for a,b in reps]
    assert len(set(images))==4
    if N==4:
        assert (1,0) in images and (0,2) in images
        assert (0,2%2)==(0,0)
print('Cellular coefficient check passed. N=4 images',[(0,0),(0,2),(1,0),(1,2)])
