"""Finite samples of exact group-cochain identities in the companion note."""
from itertools import product
if not __debug__: raise RuntimeError("Enable assertions")
# Normal form f^v b^i a^j d^l, where f is the extra circle of M1.
def mul(g,h):
    v,i,j,l=g
    V,I,J,L=h
    return (v+(-1)**((j+l)%2)*V,
            i+(-1)**(j%2)*(I+(l%2)*(J%2)),
            j+(-1)**(l%2)*J,l+L)
def lift(g,h):
    return g[3]*h[0]+2*g[1]*h[0]
def d(g,h,k):
    return (-1)**(g[3]%2)*lift(h,k)-lift(mul(g,h),k)+lift(g,mul(h,k))-lift(g,h)
S=list(product(range(-1,2),repeat=4))
for g,h in product(S,repeat=2):
    assert (lift(g,h)-g[3]*h[0])%2==0
    assert (g[1]+h[1]-mul(g,h)[1]-g[3]*h[2])%2==0
    for N in range(4,65,4):
        assert (2*(N//4)*lift(g,h)-(N//2)*g[3]*h[0])%N==0
for g,h,k in product(S,repeat=3):
    assert d(g,h,k)%4==0
print(len(S)**3,'group triples passed the twisted Z4 lift check.')
# Wang image by direct enumeration in the dual basis.
for k in (0,1):
    image={(a^(a^(k*b)),b^b) for a,b in product(range(2),repeat=2)}
    assert ((1,0) in image)==bool(k)
    print('k =',k,'Wang image',sorted(image))
