"""Coordinates x,y,s. Unit source strength. Normalized time-averaged stress."""
from scipy.special import hankel1
import numpy as np
from itertools import product
def wave(x,y,k,c):
    E=np.zeros(3,complex)
    B=E.copy()
    for a,h in [(1,1),(-1,c)]:
        r=np.hypot(x-a,y)
        E[2]+=-h*k*hankel1(0,k*r)/4
        B+=(-1j*h*k*hankel1(1,k*r)/(4*r))*np.array([y,a-x,0])
    return E,B
def stress(E,B):
    W=(np.outer(E,E.conj())+np.outer(B,B.conj())).real/2
    u=np.trace(W)/2
    return u,u-W[1,1],np.cross(E,B.conj())[1].real/2
for y,k,c in product([.1,1,5],[.5,2,10],[-1,1]):
    E,B=wave(0,y,k,c)
    for z in [0,1,1j,2-3j]:
        u,p,S=stress(E+z*B,B-z*E)
        assert abs(p/u-c)<1e-12
        if c<0: assert abs(S/u)<1e-12
        for v in [.2,.5,.9]:
            pair=[(u+v*v*p+sign*2*v*S)/(1-v*v) for sign in (-1,1)]
            assert abs(np.mean(pair)/u-(1+c*v*v)/(1-v*v))<1e-12
print('216 boost-pair checks passed')
print('k a = 2, y/a = 1. offset/a, even pressure/u, odd pressure/u')
for x in [0,.01,.05,.1,.2]:
    ratios=[]
    for c in [1,-1]:
        u,p,S=stress(*wave(x,1,2,c))
        ratios.append(round(p/u,7))
    print(x,*ratios)
