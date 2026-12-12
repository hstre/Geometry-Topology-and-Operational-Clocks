"""Regression checks for Two Photons II. Run with Python 3, NumPy and SymPy.
All grids and sign conventions are explicit. Assertions must be enabled.
"""
from itertools import product, combinations
from functools import reduce
from collections import Counter
import numpy as np
from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form

if not __debug__:
    raise RuntimeError("Run without -O")

def mapping_tori(k):
    # Rows are evaluated Fox derivatives, columns a,b,d.
    for sign in [1, -1]:
        rel = Matrix([[0,1+sign,0], [2*sign,-k,1-sign], [0,sign-1,0]])
        assert rel*Matrix([sign-1,0,sign-1]) == Matrix.zeros(3,1)
        diag = smith_normal_form(rel,domain=ZZ).diagonal()
        assert sorted(abs(i) for i in diag) == ([0,1,4] if k else [0,2,2])
    lifts = [(a,b,d) for a,b,d in product(range(4),repeat=3)
             if a%2==d%2==1 and b%2==0 and (2*a-k*b)%4==0]
    assert len(lifts)==4*k
    print('k',k,'Smith entries',list(diag),'orientation lifts',len(lifts))

def geometry(k):
    # Quarter coordinates y,z,u,w1,w2. Grid orbits count exact fixed points.
    def a(p):
        y,z,*q=p
        return (-y%4,(z+2)%4,*q)
    def h(p):
        y,z,*q=p
        return ((y+2*k)%4,-z%4,*[-v%4 for v in q])
    def shift(p):
        return tuple((x-s)%4 for x,s in zip(p,[k,1,0,0,0]))
    def orbit(p):
        return min(p,a(p),h(p),a(h(p)))
    pts=list(product(range(4),repeat=5))
    for p in pts:
        assert a(a(p))==h(h(p))==p and a(h(p))==h(a(p))
        assert shift(a(h(p)))==tuple(-x%4 for x in shift(p))
        y,z,*q=shift(p)
        assert shift(h(p))==((y+2*k)%4,(2-z)%4,*[-v%4 for v in q])
    fixed=[p for p in pts if a(h(p))==p]
    links=Counter(p[-2:] for p in set(map(orbit,fixed)))
    assert list(links.values())==[4]*4
    # h-fixed circles each contain four grid points and pair under a.
    circles=sum(h(p)==p for p in pts)//8
    assert circles==8*(1-k)
    print('k',k,'compact OM5',sum(links.values()),'A1 circles',circles)
    if k:
        branes=[p for p in pts if p[2]%2 and a(h(p))[:2]==p[:2]
                and p[-2:]==(0,0)]
        assert len(set(map(orbit,branes)))==2
        assert all(len({p,a(p),h(p),a(h(p))})==4 for p in branes)
        charges=[-1,1,-1,1]
        assert [sum(q*(1j)**(i*n) for i,q in enumerate(charges))
                for n in range(4)]==[0,0,-4,0]

def local_gauge():
    # Flat A on one tetrahedron is a vertex coboundary.
    edges=list(combinations(range(4),2))
    faces=list(combinations(range(4),3))
    def cob(e):
        return [e[i,j]^e[j,k]^e[i,k] for i,j,k in faces]
    parity=lambda t:sum(t)%2
    for bits in product(range(2),repeat=17):
        c=bits[:4]
        f=list(bits[4:7])
        f.append(parity(f))
        lam=dict(zip(edges,bits[7:13]))
        g=bits[13:]
        cp=[i^j for i,j in zip(c,g)]
        fp=[i^j for i,j in zip(f,cob(lam))]
        change=[g[i]*f[n]^((cp[i]^cp[j])*lam[j,k])
                for n,(i,j,k) in enumerate(faces)]
        assert parity(change)^((cp[0]^cp[1])*fp[3])==((c[0]^c[1])*f[3])
    print('local combinations checked',2**17,'including redundant frames')

def spinors():
    x=np.array([[0,1],[1,0]])
    y=np.array([[0,-1j],[1j,0]])
    z=np.diag([1,-1])
    eye=np.eye(2)
    E=np.eye(32,dtype=complex)
    g=[1j*reduce(np.kron,[z]*5)]+[reduce(np.kron,[z]*j+[s]+[eye]*(4-j))
                                 for j in range(5) for s in (x,y)]
    def mul(indices):
        return reduce(np.matmul,[g[i] for i in indices],E)
    a=g[8]
    h=mul((6,7,9,10))
    T=mul(range(6,11))
    P=(E+a)@(E+h)/4
    assert np.array_equal(a@h,T) and np.linalg.matrix_rank(P)==8
    # Coefficients in units of 1/12. Complementary flux components
    # are contracted before comparison with the projected result.
    D=[]
    trans=list(range(6,11))
    for j in trans:
        F=[i for i in trans if i!=j]
        sign=(-1)**(j-6)
        for m in range(11):
            spin=-E if m==j else (-1 if m<6 else 2)*mul([m,j])
            if m not in F:
                flux=sign*mul([m]+F)
            else:
                flux=-2*sign*(-1)**F.index(m)*mul([i for i in F if i!=m])
            assert np.array_equal(spin+flux,spin@(E-T))
            D.append(spin+flux)
    assert np.max(abs(np.array(D)@P))==0
    assert 32-np.linalg.matrix_rank(np.vstack(D))==16
    assert 32-np.linalg.matrix_rank(np.vstack(D+[E-a,E-h]))==8
    assert np.linalg.matrix_rank(np.vstack(D+[E-a,E+h]))==32
    print('complex Clifford test',len(D),'matrices, ranks give kernels 16 and 8')

if __name__=='__main__':
    for k in (0,1):
        mapping_tori(k)
        geometry(k)
    local_gauge()
    spinors()
    print('All assertions passed.')
