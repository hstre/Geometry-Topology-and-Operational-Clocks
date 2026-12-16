"""Exact consistency checks. No target, fit or measured inputs."""
import sympy as s
from itertools import combinations
if not __debug__: raise RuntimeError("Run without -O")
Y,Z,W,k,T,g,a,b,t=s.symbols('Y Z W k T g a b t', positive=True)
V=Y*Z*W
# Direct product in period-one coordinates. z has cover length 2Z.
K=s.diag(V*(Z/s.pi)**2/(2*k**2),V/(2*k**2*T**2*(Y*Z)**2))
assert K.subs(W,a*W)==a*K
assert s.simplify(K[0,0]/K[1,1]-(T*Y*Z**2/s.pi)**2)==0
assert s.simplify(K[0,0].subs(Y,s.pi/(T*Z**2))-K[1,1].subs(Y,s.pi/(T*Z**2)))==0
assert s.simplify((Z/(g**2*Y)).subs({Z:Z/a,Y:a*Y})-Z/(g**2*Y*a**2))==0
# Rank of logarithmic kinetic responses to log(Y,Z,W)
J=s.Matrix([[s.simplify(u*s.diff(f,u)/f) for u in (Y,Z,W)] for f in (K[0,0],K[1,1])])
print('Log kinetic Jacobian',J,'rank',J.rank())
assert J.rank()==2
# invariants of the reflection, 0 is the reflected index
def count(p,sign):
    return sum((-1 if 0 in I else 1)==sign for I in combinations(range(7),p))
assert [count(1,1),count(2,-1),count(3,-1),count(4,-1),count(7,1),count(0,-1)]==[6,6,15,20,0,0]
print('metric + C vectors, C scalars, internal four fluxes, ordinary top forms, twisted zero forms:',6,6,15,20,0,0)
# Homothety, d=4, internal dimension 7
x=s.symbols('x',real=True)
A,B,C=s.symbols('A B C',positive=True)
def e(n): return s.exp(-n*x)
pot=B*e(15)-A*e(18)
d=lambda f:s.diff(f,x)
assert s.simplify(d(d(pot))+18*d(pot)+45*B*e(15))==0
assert s.simplify((d(d(pot))+15*d(pot))+54*A*e(18))==0
# Conditional test for a third term
p=s.symbols('p',real=True)
f=pot+C*e(p)
assert s.simplify(d(d(f))+18*d(f)+45*B*e(15)-p*(p-18)*C*e(p))==0
print('Volume obstruction and extra-term test passed.')
