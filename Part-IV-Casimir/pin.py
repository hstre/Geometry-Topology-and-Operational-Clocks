import numpy as np
from itertools import product
from functools import reduce
X=np.array([[0,1],[1,0]])
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1,-1])
G=[reduce(np.kron,[Z]*j+[a]+[np.eye(2)]*(3-j)) for j in range(4) for a in [X,Y]]
I=np.eye(16)
def lift(a,i):return I*np.cos(a/2)-G[i]@G[i+1]*np.sin(a/2)
err=0
for a,b in list(product(np.pi*np.arange(8)/4,repeat=2))+list(np.random.default_rng(42).uniform(-4,4,(100,2))):
 C=4*(np.cos(a)-np.cos(b))**2
 for s in [1,-1]:
    U=s*G[4]@lift(a,0)@lift(b,2)
    err=max(err,abs(np.linalg.det(I-U)-C**2))
    assert (np.linalg.matrix_rank(I-U,tol=1e-10)<16)==(abs(np.cos(a)-np.cos(b))<1e-10)
assert err<1e-10
print('328 checks, max determinant error',err)
