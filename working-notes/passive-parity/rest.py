"""Exact radar checks plus algebraic Einstein-tensor checks. Python 3."""
from math import *
from random import Random
rng=Random(72)
for _ in range(500):
    x,y,s,a,b,c=[rng.uniform(-1,1) for i in range(6)]
    # sectional components 0x,0Y,0s,xY,xs,Ys
    R=[x+y+s,-x+a+b,-y+a+c,-s+b+c]
    scalar=sum(R[1:])-R[0]
    assert isclose(R[2]-scalar/2,x+s-b,abs_tol=1e-14)
print('500 contractions passed')
for ds in (False,True):
    # Spatial unit sphere x time or unit de Sitter. At rest on t=0.
    # cos(d)=cos(L)^2, stable half-angle. de Sitter null equation
    # cosh(tau) cos(d)=1 from embedding inner product.
    radar=lambda d: asinh(tan(d)) if ds else d
    E=-1 if ds else 0
    print('de Sitter' if ds else 'static sphere')
    for L in [.08,.04,.02,.01]:
        D=radar(2*asin(sin(L)/sqrt(2)))
        r=radar(L)
        C=4*D**2-8*r**2
        K=-.75*C/r**4-2*E
        print(L,round(K,8))
        assert abs(K-1)<5*L**2
print('de Sitter 2 x flat plane')
for L in [.08,.04,.02,.01]:
    D=acosh(cosh(L)/cos(L))
    rx=asinh(tan(L))
    C=4*D**2-4*(rx**2+L**2)
    K=1-.75*C/((rx+L)/2)**4
    print(L,round(K,8))
    assert abs(K)<5*L**2
