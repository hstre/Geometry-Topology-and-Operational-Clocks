"""Note 28. Run with Python 3 and SymPy, assertions enabled."""
from sympy import symbols, exp, diff, solve, simplify, Matrix, diag, eye, ones
from itertools import product
if not __debug__: raise RuntimeError('Assertions required')
signs=[s+(1,) for s in product((1,-1),repeat=6)]
assert len(signs)==64 and sum(all(i==1 for i in s) for s in signs)==1
print('Translation choices:',len(signs),'periodic: 1')
t,F,D,R,S,r=symbols('t F D R S r')
V=F*exp(-15*t)-D*exp(-18*t)+R*exp(12*t)+S*exp(6*t)
stat=diff(V,t).subs(t,0)
acc=F-D-2*(R+S)-r
sol=solve([stat,acc],(F,D))
curv=simplify(diff(V,t,2).subs(t,0).subs(sol))
print('static requirements',sol,'volume curvature',curv)
assert curv==-306*S-270*r
# Independently extract the common-shift weights from Part V exponent vectors
e=eye(7); v=ones(7,1); y=e[:,0]; A=[e[:,i] for i in (1,2,3)]; B=[e[:,i] for i in (4,5,6)]
legs=[A]+[[A[i],B[(i+1)%3],B[(i+2)%3]] for i in range(3)]
P=[-v-2*y-2*sum(L,0*v) for L in legs]+[2*(v-y)]+[2*(y+a+b) for a,b in zip(A,B)]
assert [v.dot(p) for p in P]==[-15]*4+[12]+[6]*3
assert v.dot((eye(7)+v*v.T/2)*v)*2==63
print('Exponent and kinetic checks OK')
