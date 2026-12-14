"""Fixed Fermi endpoints. Array order x,s,Y then rings xs,sY,Yx."""
import numpy as np
from math import *
def avg(x):
    return (x+np.roll(x,-1))/2
def read(E,K,d):
    return E/6-d,(4*avg(E)+K)/12-avg(d)
def invert(r,q):
    b=q-avg(r)
    T=4*b.sum()
    P=4*T/3+4*(r[0]+r[1]-2*r[2])-12*b[0]
    return np.array([T,P])
rng=np.random.default_rng(42)
for _ in range(1000):
    E,K,d=rng.normal(size=(3,3))
    K[2]+=E.sum()-K.sum()
    t,p=invert(*read(E,K,d))
    assert np.allclose([t,p],[E.sum(),E[0]+E[1]-K[0]+4*(2*d[2]-d[0]-d[1])])
print('1000 linear inversion and drift checks passed')
odd=read(np.array([0.,0.,1.]),np.array([1.,0.,0.]),np.zeros(3))
even=read(np.ones(3)/3,np.array([-1.,2.,2.])/3,np.zeros(3))
assert np.allclose(odd[1],even[1])
print('equal rings:',odd[1], 'T,P:',invert(*odd),invert(*even))
coeff=np.array([invert(i[:3],i[3:]) for i in np.eye(6)]).T
print('estimator weights',coeff)
print('unit noise gains',np.linalg.norm(coeff,axis=1))
for L in [.08,.04,.02,.01]:
    # Optical travel times in static unit sphere, static de Sitter patch, dS2 x R2.
    r=asinh(tan(L))
    sph=2*asin(sin(L)/sqrt(2))
    ds=2*asinh(tan(L)/sqrt(2))
    mix=acosh(cosh(L)/cos(L))
    shifts=(np.sqrt(2)*L/np.array([sph,ds,mix])-1)/L**2
    axial=(L/r-1)/L**2
    assert np.max(abs(shifts-[1/12,-1/4,-1/6]))<L**2
    assert abs(axial+1/6)<L**2
    print('L',L,'square shifts/L^2',shifts,'curved axial shift/L^2',axial)
c=299792458; scale=c**4/(8*pi*6.67430e-11)
for N in [1,100,10000,1000000]:
    L=1000.
    sd=1e-18/L/N
    u=3*scale*np.linalg.norm(coeff[1])*sd/L**2
    print('N, fractional sd, 3 sigma density, equivalent differential length for full signal',N,sd,u,L**3*u/(8*scale))
def D(r):
    return r[0]+r[1]-2*r[2]
def nested(r,q,h):
    t,p=invert(r,q)
    return t,p+4*((D(r)-D(h))/.75-D(r))
for _ in range(1000):
    E,K,d,mismatch=rng.normal(size=(4,3))
    K[2]+=E.sum()-K.sum()
    r,q=read(E,K,d)
    h=E/24-d-mismatch
    t,p=nested(r,q,h)
    assert np.allclose([t,p],[E.sum(),E[0]+E[1]-K[0]+16*D(mismatch)/3])
weights=np.array([nested(i[:3],i[3:6],i[6:]) for i in np.eye(9)]).T
print('1000 nested-array checks passed')
print('nested noise gains',np.linalg.norm(weights,axis=1))
print('nested threshold at 1e-27, 1km',3*scale*np.linalg.norm(weights[1])*1e-33)
