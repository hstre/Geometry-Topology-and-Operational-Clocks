"""Independent KK vs winding test. Full covering lengths, not radii."""
from itertools import combinations, combinations_with_replacement
from math import gamma, pi, prod
import numpy as np


sign=[-1]+[1]*8
grav=[a*b for a,b in combinations_with_replacement(sign,2)]
grav.remove(1)   # remove trace
form=[-prod(triple) for triple in combinations(sign,3)]
print("dimensions and traces",len(grav),len(form),sum(grav),sum(form))
assert (len(grav),len(form),sum(grav),sum(form))==(44,84,28,-28)
for q in range(-4,5):
    assert sum(1+(-1)**q*c for c in grav+form)==128
    assert -q-1!=q
print("wrong intrinsic parity would give",sum(grav)-sum(form))
assert sum(grav)-sum(form)==56

def integrals(x,shear,cut):
    # A1,B3 block has metric diag(lengths) @ corr @ diag(lengths).
    L=np.exp(x)*np.array([.99588175025]+[1.]*6)
    mat=np.array([[L[1]**2,shear*L[1]*L[6]],[shear*L[1]*L[6],L[6]**2]])
    inv=np.linalg.inv(mat)
    vol=L.prod()*np.sqrt(1-shear**2)
    modes=np.arange(-cut,cut+1)
    def sq(shift):
        m,n=np.meshgrid(modes+shift,modes)
        return inv[0,0]*m*m+2*inv[0,1]*m*n+inv[1,1]*n*n
    a,b=sq(0),sq(.5)
    ap=L[[0,2,3],None]
    per=L[[4,5],None]
    def kk(u):
        z=-pi*pi/u
        w=np.exp(z*(modes/per)**2).sum(1).prod()
        v=np.exp(z*(modes/ap)**2).sum(1).prod()*np.exp(z*a).sum()
        f=np.exp(z*((modes+.5)/ap)**2).sum(1).prod()*np.exp(z*b).sum()
        return u*w*(v-f)*pi**3.5/(2*gamma(5.5)*vol)
    m,n=np.meshgrid(modes,modes)
    r=mat[0,0]*m*m+2*mat[0,1]*m*n+mat[1,1]*n*n
    def winding(u):
        h=np.exp(-u*(ap*modes)**2)
        w=np.exp(-u*(per*modes)**2).sum(1).prod()
        v=np.exp(-u*r)
        ev=od=0.
        ev=1.
        for p,q in [(row[cut%2::2].sum(),row[1-cut%2::2].sum()) for row in h]:
            ev,od=ev*p+od*q,od*p+ev*q
        return u**4.5*w*(ev*v[m%2==1].sum()+od*v[m%2==0].sum())/gamma(5.5)
    def integrate(fun):
        a,b=np.polynomial.legendre.leggauss(48)
        return sum((q-p)/2*sum(w*fun((p+q+(q-p)*z)/2) for z,w in zip(a,b)) for p,q in [(0,.001),(.001,.01),(.01,.1),(.1,1),(1,8),(8,24),(24,48),(48,80)])
    return np.array([integrate(kk),integrate(winding)])/vol
for cut in [96,144]:
    vals=np.array([integrals(x,s,cut) for x,s in [(np.zeros(7),0),
        (np.array([.08,-.13,.14,.12,-.2,.03,.17]),0),(np.zeros(7),.2)]])
    print("cut",cut,"Z/volume",vals,"D",vals/vals[0],"worst relative",max(abs(vals[:,0]/vals[:,1]-1)))
    assert np.allclose(vals[:,0],vals[:,1],rtol=1e-8,atol=0)
