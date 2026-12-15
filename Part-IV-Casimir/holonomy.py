"""Direct physical polarization traces for orientation-reversing insertions."""
import numpy as np
from itertools import combinations,combinations_with_replacement
from functools import reduce
from scipy.linalg import block_diag,null_space
from math import cos,sin,pi
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
G=[reduce(np.kron,[Z]*j+[a]+[np.eye(2)]*(3-j)) for j in range(4) for a in [X,Y]]+[reduce(np.kron,[Z]*4)]
C=np.hstack(G)
P=null_space(C)
assert P.shape==(144,128)
def rot(a):return [[cos(a),-sin(a)],[sin(a),cos(a)]]
def spin(a,i):return cos(a/2)*np.eye(16)-sin(a/2)*G[i]@G[i+1]
triples=np.array(list(combinations(range(9),3)))
def check(a,b):
    R=block_diag(rot(a),rot(b),-1,np.eye(4))
    U=G[4]@spin(a,0)@spin(b,2)
    VP=np.kron(R,U)@P
    assert np.linalg.norm(C@VP)<1e-10
    rs=np.vdot(P,VP)
    grav=sum(R[i,i]*R[j,j]+(i!=j)*R[i,j]*R[j,i] for i,j in combinations_with_replacement(range(9),2))-1
    form=-np.linalg.det(R[triples[:,:,None],triples[:,None,:]]).sum()
    assert abs(rs)<1e-10 and abs(grav+form-(2*cos(a)-2*cos(b))**2)<1e-10
    return round(grav+form,10)
rng=np.random.default_rng(42)
for a,b in rng.uniform(-pi,pi,(100,2)):check(a,b)
angles=[0,pi/3,pi/2,2*pi/3,pi]
pairs=list(combinations_with_replacement(angles,2))+[(2*pi/n,2*pi*j/n) for n,j in [(5,2),(8,3),(10,3),(12,5)]]
values=sorted(set(check(a,b) for a,b in pairs))
print('100 continuous pairs and 19 lattice pairs passed. Values:',values)
assert values==[0,1,4,5,8,9,12,16]
for j in [1,2]:
    U=G[4]@spin(pi/2,0)@spin((j-1)*pi/2,2)
    assert np.allclose(np.linalg.matrix_power(U,4),(-1)**j*np.eye(16))
    print('quarter-turn planes',j,'trace',check(pi/2,(j-1)*pi/2),'fourth power',(-1)**j)
for s in [.01,.03,.1]:
    m=np.arange(-100,101)
    mom=np.sum(np.exp(-4*pi*pi*s*m*m)*np.cos(pi*m/2))
    img=np.sum(np.exp(-(m+.25)**2/(4*s)))/np.sqrt(4*pi*s)
    assert abs(mom-img)<1e-12 and img>0
    print('shifted unit circle',s,mom,img)
