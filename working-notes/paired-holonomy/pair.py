"""Vector and Clifford checks. Basis y,z, five spectators."""
import numpy as np
from itertools import permutations,product,combinations
from functools import reduce
X=np.array([[0,1],[1,0]])
Z=np.diag([1,-1])
Y=1j*X@Z
G=[reduce(np.kron,[Z]*j+[m]+[np.eye(2)]*(4-j)) for j in range(5) for m in [X,Y]]
def cliff(v):
 return sum(x*g for x,g in zip(v,G))
def reflect(v):
 return np.eye(len(v))-2*np.outer(v,v)
rng=np.random.default_rng(42)
for i in range(500):
 R=np.eye(7); U=np.eye(32)
 for j in range(i%9):
  v=rng.normal(size=7); v[0]=0; v/=np.linalg.norm(v)
  R=reflect(v)@R; U=cliff(v)@U
 if i%2:
  R[0]*=-1; U=G[0]@U
 d=round(np.linalg.det(R[1:,1:]))
 assert np.allclose(U@G[0]@U.conj().T,d*G[0])
 # Direct two-form minors on y paired with each perpendicular axis
 C=np.array([[np.linalg.det(R[np.ix_([0,a],[0,b])]) for b in range(1,7)] for a in range(1,7)])
 assert np.allclose(round(np.linalg.det(R))*C,d*R[1:,1:])
print('500 orthogonal vector and Clifford checks (not lattice claims)')
count=neg=0
for perm in permutations(range(1,6)):
 p=(0,)+perm
 parity=(-1)**sum(a>b for a,b in combinations(p,2))
 for sig in product([-1,1],repeat=6):
  B=np.eye(6,dtype=int)[:,p]*sig
  d=parity*int(np.prod(sig))
  assert round(np.linalg.det(B))==d
  assert np.all((B[:,0]-np.eye(6,dtype=int)[:,0])%2==0)
  neg+=d<0; count+=1
print(count,'cubic glide-preserving B matrices;',neg,'negative determinants')
# A non-block lattice relative to the glide: half-vector (1,1,1)/2.
B=np.eye(6,dtype=int); B[:3,:3]=np.roll(np.eye(3,dtype=int),1,axis=0)
q=np.array([1,1,1,0,0,0])
assert np.array_equal(B@q,q)
# use signed two-axis flip to move glide vector to another representative
B=np.diag([-1,-1,1,1,1,1])@B
assert np.all((B@q-q)%2==0) and not np.allclose(np.cross((B@q)[:3],q[:3]),0)
assert round(np.linalg.det(B))==1
print('non-product glide lattice: doubled glide vector',q,'maps to',B@q)
# selective core: transverse 7,8; five spectators 2:7
for m in (1,3,5):
 L=G[7]@G[8]@reduce(np.matmul,G[2:2+m])
 assert np.allclose(L@G[0],-G[0]@L)
 assert np.allclose(L@L,(-1 if m in [1,5] else 1)*np.eye(32))
print('selective lift signs checked')
