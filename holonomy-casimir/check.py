"""Run python check.py. Free parity-even heat traces, no background flux."""
from itertools import product, combinations, combinations_with_replacement
from math import pi, prod, sqrt
import numpy as np
from scipy.integrate import quad

def chars(n, r):
    # Physical transverse representation, r reflected axes.
    v = [-1]*r + [1]*(n-r)
    g = sum(x*y for x,y in combinations_with_replacement(v,2))-1
    form = (-1)**r * sum(map(prod,combinations(v,3 if n==9 else 2)))
    return g, form

def close(x,y):
    np.testing.assert_allclose(x,y,atol=2e-11,rtol=2e-10)

def theta(L,t,shift=0,alt=False):
    m=np.arange(-80,81)
    return np.sum(np.exp(-t*(2*pi*(m+shift)/L)**2)*((-1.)**m if alt else 1))

def scalar_delta(Y,U,t):
    # Poisson images along the suspension and odd y modes
    m=np.arange(-80,81)
    return .5*np.exp(-t*(2*pi*(2*m+1)/Y)**2).sum()*U/sqrt(pi*t)*np.exp(-U**2*(m+.5)**2/t).sum()

def project(Y,Z,U,t):
    # Fourier projection on the four deck cosets, including fixed modes
    m,n,j=np.ogrid[-32:33,-32:33,-32:33]
    heat=np.exp(-t*pi**2*((2*m/Y)**2+(n/Z)**2+(j/U)**2))
    ans=np.zeros((2,3))
    for k,a,d in product(range(2),repeat=3):
        trace=1+(-1)**a+(-1)**d
        wt=heat*(m*a==0)*(n*d==0)*(-1.)**(n*a+d*(j+k*m))
        ans[k]+=wt.sum()/4*np.array([1,trace-1,(-1)**(a+d)])
    # subtracting the zero eigenspace is immaterial in the difference
    return ans[0]-ans[1]

def energy(D,U,images):
    def f(x):
        t=np.exp(x)
        if images:
            h=scalar_delta(1,U,t)
        else:
            m=np.arange(-160,161)
            h=.5*np.exp(-t*(2*pi*(2*m+1))**2).sum()*theta(2*U,t,alt=True)
        return -.5*sum(chars(D+1,1))*h/(4*pi*t)**(D/2)
    return quad(f,np.log(U*U/200),np.log(2),epsabs=1e-12,epsrel=1e-12)[0]

def eleven(Y,Z,U,T,t):
    # Y1 x T4, periodic spectators. Signed trace, not divided by volume.
    # Fourier method: translations shift fermion momenta in y and u.
    bos=theta(Y,t)*theta(2*Z,t)*theta(2*U,t)
    fer=theta(Y,t,.5)*theta(2*Z,t)*theta(2*U,t,.5)
    rot=theta(2*U,t,alt=True)
    spec=(128*(bos-fer)+16*rot)*prod(theta(L,t) for L in T)/4
    # Image method: odd sum of y and u translation numbers has weight 256.
    m=np.arange(-48,49)
    def gaussian(L,offset=0):
        return L/sqrt(4*pi*t)*np.exp(-(L*(m+offset))**2/(4*t))
    odd=(m[:,None]+m)%2
    trans=(gaussian(Y)[:,None]*gaussian(2*U)*odd).sum()*gaussian(2*Z).sum()
    img=(256*trans+16*gaussian(2*U,.5).sum())*prod(gaussian(L).sum() for L in T)/4
    close(spec,img)
    assert img>0
    return spec

def main():
    for n,r,expected in [(4,1,(3,0)),(5,1,(6,-2)),(9,0,(44,84)),(9,1,(28,-28)),(9,2,(16,0))]:
        assert chars(n,r)==expected
    # Explicit Pin+ generators in the two reflected directions
    a=np.diag([1,-1]); d=np.array([[0,1],[1,0]])
    for k,b in product([0,1],[-1,1]):
        assert np.array_equal(d@a@d,b**k*a)==(k==1 and b==-1)
    for Y,Z,U in [(1,.75,1.3),(1,.5,.5),(1.4,.91,.52)]:
        for t in [.015,.075]:
            h=scalar_delta(Y,U,t)
            close(project(Y,Z,U,t),[h,0,-h])
    for D,U in product([3,4],[.25,.5,1.]):
        x=energy(D,U,False)
        close(x,energy(D,U,True))
        assert x<0
        print('D=%d U=%.2f deltaV=%.9f'%(D,U,x))
    for t in [.025,.1,.4,2.,10.]:
        s=eleven(1,.75,.9,(1,1.1,.8,1.2),t)
        print('11D t=%.3f supertrace=%.8f'%(t,s))
    close(s,36.)
    print('Checks passed')
if __name__=='__main__':
    main()
