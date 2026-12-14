"""Coordinates w1,w2,y,z,u,v. Affine translations in half periods."""
import numpy as np
from itertools import product
from functools import reduce
I=np.eye(6,dtype=int)
def mul(g,h):
 A,x=g; B,y=h
 return A@B,x+A@y
def inv(g):
 A,x=g
 return A.T,-A.T@x
def eq(g,h):
 assert all(np.array_equal(x,y) for x,y in zip(g,h))
def tr(j):
 return I,2*I[j]
b,z,u,v=map(tr,range(2,6))
a=np.diag([1,1,-1,1,1,1]),I[3]
eq(mul(a,a),z)
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
Y=1j*X@Z
G=[reduce(np.kron,[Z]*j+[m]+[np.eye(2)]*(4-j)) for j in range(5) for m in [X,Y]]
A=G[2]; H=G[0]@G[1]@G[3]@G[4]
J=np.eye(32)
assert np.allclose(A@H,H@A)
for M in [A,H]:assert np.allclose(M@M,J)
for i,j in product([-1,1],repeat=2):
 assert np.linalg.matrix_rank((J+i*A)@(J+j*H)/4)==8
print('four lift choices: invariant real dimension 8 (complexified rank)')
for k in (0,1):
 h=np.diag([-1,-1,1,-1,-1,1]),k*I[2]+I[5]
 eq(mul(h,h),mul((I,2*k*I[2]),v))
 eq(mul(mul(h,a),inv(h)),mul((I,2*k*I[2]),inv(a)))
 for g in [a,h]:
  for j in range(2,6):
   eq(mul(mul(g,tr(j)),inv(g)),(I,2*g[0]@I[j]))
 for g in [a,h,mul(a,h)]:
  # On a rectangular torus a half shift on an invariant coordinate rules out all fixed points.
  assert any(g[0][j,j]==1 and g[1][j]%2 for j in range(2,6))
 R=h[0][2:,2:]
 assert R[1,1]==-1 and round(np.linalg.det(R))*R[0,0]*R[1,1]==-1
 signs=[]
 for ey,ev in product([1,-1],repeat=2):
  if ey**k==1 and ey**k*ev==1:signs.append((ey,ev))
 print('k',k,'allowed (y,v)',signs)
 assert signs==([(1,1),(-1,1)] if k==0 else [(1,1)])
for n in range(-10,11):
 assert np.isclose(np.exp(1j*np.pi*n),(-1.)**n)
print('21 Fourier phases passed')
