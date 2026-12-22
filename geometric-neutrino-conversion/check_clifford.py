"""Independent algebraic check, not original G-series code. Python 3 + NumPy."""
import numpy as np
from itertools import product
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1,-1]).astype(complex)
def kron3(a,b,c): return np.kron(np.kron(a,b),c)
G=[kron3(X,I,I),kron3(Y,I,I),kron3(Z,X,I),kron3(Z,Y,I),kron3(Z,Z,X),kron3(Z,Z,Y)]
E=np.eye(8,dtype=complex)
def mul(seq):
    a=E.copy()
    for b in seq: a=a@b
    return a
U=mul(G[:5])
A=mul(G[:4])
assert np.array_equal(U@U,E)
for i in range(6):
    assert np.array_equal(U@G[i]@U,(-1 if i==5 else 1)*G[i])
for n in (2,3,4):
    traces=[np.trace(U@mul([G[i] for i in ix])) for ix in product(range(6),repeat=n)]
    assert max(map(abs,traces))==0
    print(n,len(traces),max(map(abs,traces)))
assert np.array_equal(sum(g@U@g for g in G),4*U)
print("G13 open-line identity verified")
print("G7 example trace",np.trace(G[3]@G[4]@G[3]@A@U))
# G9/G10 numerator with the explicitly stated ordering and Euclidean convention.
def N(p,h,m): return m*E-1j*(sum(p[i]*G[i] for i in range(4))+h*G[4])
p=np.array([.3,.7,-.2,.9]); q=np.array([.4,-.8,.1,.6])
for k in (-1,0,.5,1,2):
    F=np.array([[np.trace(U@G[a]@N(p,.5,1.3)@G[b]@A@N(p+q,.5+k,1.3)) for b in range(4)] for a in range(4)])
    print("k",k,"diagonal",np.diag(F),"offdiag max",np.max(abs(F-np.diag(np.diag(F)))))
# No loop integration, pole shift or electroweak completion is implemented.
