"""Static parity interferometer. Unit periods, doubled translation coordinates."""
from itertools import product,combinations
from functools import reduce
import numpy as np
I=np.eye(7,dtype=int)
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
G=[reduce(np.kron,[Z]*j+[a]+[np.eye(2)]*(3-j)) for j in range(4) for a in [X,Y]]
def mul(g,h):
 A,b=g;C,d=h
 return A@C,b+A@d
def inv(g):
 A,b=g
 return A.T,-A.T@b
def same(g,h):
 return all(np.array_equal(a,b) for a,b in zip(g,h))
def refl(j):return I-2*np.outer(I[j],I[j])
a=(refl(0),I[1]);b=(I,2*I[0])
tests=0
for j,sig_y,sig_a,sign,m in product(range(2,7),[-1,1],[-1,1],[-1,1],[0,1]):
 f=(refl(j),m*I[0])
 assert same(mul(mul(f,a),inv(f)),mul(b,a) if m else a)
 assert same(mul(f,f),b if m else (I,0*I[0]))
 U=sign*G[j];A=sig_a*G[0]
 valid=np.allclose(U@A@U.conj().T,sig_y**m*A)
 assert valid==(m==1 and sig_y==-1)
 for i in [0,*range(2,7)]:
  assert same(mul(mul(f,(I,2*I[i])),inv(f)),(I,2*refl(j)[i]))
 tests+=1
print(tests,'glide/lift comparisons passed')
def fields(M):
 d=round(np.linalg.det(M))
 return np.diag([*M.diagonal(),*[d*M[i,i]*M[j,j] for i,j in combinations(range(7),2)]])
P=(np.eye(28)+fields(refl(0)))/2
B=np.eye(28)[:,np.diag(P)==1]
assert B.shape==(28,12)
ops=[B.T@fields(refl(j))@B for j in range(2,7)]
E=np.eye(12);H=np.array([[1,1],[1,-1]])/np.sqrt(2)
S=np.kron(np.kron(X,H),E)
assert np.allclose(S@S,np.eye(48)) and np.allclose(S,S.T)
def outputs(U,d):
 M=S[24:,:24]
 A=M@np.block([[E,0*E],[0*E,np.exp(1j*d)*U]])@M
 assert np.allclose(A.conj().T@A,np.eye(24))
 return A[:12,:12],A[12:,:12]
for d in [0,1,5,10,90,180]:
 p,q=outputs(ops[0],np.deg2rad(d))
 err=np.sin(np.deg2rad(d)/2)**2
 assert np.allclose([abs(p[6,6])**2,abs(q[0,0])**2],err)
 print('phase degrees, wrong port',d,round(err,10))
def ports(us):
 a={'':E}
 for u in us:
  a={k+s:m@v for k,v in a.items() for s,m in zip('+-',outputs(u,0))}
 return {k:int(round(np.linalg.norm(v)**2)) for k,v in a.items() if np.linalg.norm(v)>1e-10}
print('single',ports(ops[:1]))
print('five',ports(ops))
blocks=[[0,1,2],[3],[4]]
controls=[]
for ids in blocks:
 U=reduce(np.matmul,[G[j+2] for j in ids])
 assert np.allclose(U@G[0]@U.conj().T,-G[0])
 controls.append(reduce(np.matmul,[ops[j] for j in ids]))
print('three',ports(controls))
for bits in product([0,1],repeat=3):
 M=reduce(np.matmul,[outputs(U,0)[bit] for U,bit in zip(controls,bits)])
 assert np.allclose(M[:,6:] if sum(bits)<2 else M[:,:6],0)
for k in (1,2):
 good=0
 for cols in product(range(2**k),repeat=5):
  d=reduce(int.__xor__,cols)
  met={0,*cols}
  if met.isdisjoint({i^d for i in met}):good+=1
 assert good==0
 print(k,'tests:',2**(5*k),'choices,',good,'separators')
from scipy.special import hankel1
# Nine Euclidean generators on a complex spin module.
gam=G+[reduce(np.kron,[Z]*4)]
for m in (1,3,5):
 for D in combinations(range(2,7),m):
  L=gam[7]@gam[8]@reduce(np.matmul,[gam[i] for i in D])
  assert np.allclose(L@gam[0],-gam[0]@L)
  assert np.allclose(L@L,(-1 if m in (1,5) else 1)*np.eye(16))
print('16 odd subsets: lift square checked')
codes=ports([ops[0],ops[1],reduce(np.matmul,ops)])
assert codes=={'+++':1,'-+-':1,'+--':1,'++-':3,'---':1,'+-+':1,'-++':1,'--+':3}
print('core-compatible',codes)
for k,a,y,chi in product([.5,2,5],[1.,2.],[0.,.5,3.],[-1,1]):
 def f(x):
  return .25j*(hankel1(0,k*np.hypot(x-a,y))+chi*hankel1(0,k*np.hypot(x+a,y)))
 r=np.hypot(a,y)
 assert np.allclose(f(0),(1+chi)*.25j*hankel1(0,k*r))
 assert np.allclose((f(1e-5)-f(-1e-5))/2e-5,(chi-1)*a/r*(-.25j*k*hankel1(1,k*r)),atol=1e-8)
print('36 image field and derivative checks passed')
