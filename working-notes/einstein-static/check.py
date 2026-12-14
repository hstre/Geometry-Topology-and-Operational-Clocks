"""Note 29: algebraic verification. Run with assertions enabled."""
from static import F,D,R,S,r,sol
import sympy as sp
if not __debug__: raise RuntimeError('Assertions required')
y,h,n,t,k,z,w,b,c=sp.symbols('y h n t k z w b c')
for p,l in [(-2,-2),(-6,2)]:
    f=sp.exp(p*y-t*sp.exp(l*y)/2)
    B=sp.simplify((f.diff(y,2)+8*f.diff(y)+12*f)/f).subs(y,0).expand()
    print('Poisson mode',p,l,B)
    assert B==(t*t+2*t)
Dy=-3*F+2*S
Hbound=sp.expand((9*F+4*S+8*Dy+12*D).subs(sol))
assert Hbound==-48*R-34*S-30*r
# Harmonic time, static scale factor one; V is full potential incl. curvature
V=sp.exp(6*n)*(F*sp.exp(-3*y)-D-Dy*y-h*y*y/2)+R+S*sp.exp(2*y)+r*sp.exp(2*n)-3*k*sp.exp(4*n)
def at(f):return sp.expand(f.subs({n:0,y:0,k:R+S+2*r/3}).subs(sol))
assert all(at(f)==0 for f in [V,V.diff(n),V.diff(y)])
A=4*(R+S)+4*r/3
assert at(V.diff(n,2))==6*A and at(V.diff(n,y))==-12*S
assert at(V.diff(y,2))==at(9*F+4*S-h)
lam=21*(R+S+2*r/3)
assert sp.expand(lam-A)==17*R+17*S+38*r/3
gap=sp.expand(-Hbound-sp.Rational(3,2)*lam-24*S/17)
assert gap==33*R/2+37*S/34+9*r
print('Hyy upper',Hbound,'Schur margin',gap)
# Arbitrary symmetric Hessian and constant kinetic matrix: energy conservation
G=sp.diag(-6,sp.Rational(3,2))
U=sp.hessian(V,(n,y)).applyfunc(at)
v=sp.Matrix([w,b]); x=sp.Matrix([z,c])
assert sp.simplify((v.T*G*(-G.inv()*U*x)+v.T*U*x)[0])==0
print('Quadratic energy and harmonic-time signs OK')
# Stress-test the matrix implication, not existence of static backgrounds.
import numpy as np
rng=np.random.default_rng(29)
G7=np.eye(7)+.5*np.ones((7,7))
for case in range(256):
    R,S,r=rng.uniform(.01,2,3)
    if case%4==0:S=0.
    if case%5==0:R=0.
    A=4*(R+S)+4*r/3
    q=rng.normal(size=7)*4; q[0]=2*S
    h=rng.normal(size=(7,7))*12
    h=h+h.T; h[0,0]=-48*R-34*S-30*r-rng.random()
    L=np.block([[np.array([[A]]),-q[None,:]],[np.linalg.solve(G7,6*q[:,None]),-np.linalg.solve(G7,h)]])
    eig=np.linalg.eigvals(L)
    assert np.any((eig.real>21*(R+S+2*r/3))&(abs(eig.imag)<1e-8))
print('256 synthetic eight-variable pencils passed')
from static import R,S,r
a=sp.Symbol("alpha")
for slope,expected in [(2,-12*R-12*S-8*r),(6,12*R+20*S+12*r)]:
    assert sp.expand((Dy+slope*D).subs(sol)-expected)==0
cstar=(40+8*sp.sqrt(10))/3
assert sp.simplify(3*cstar/2+24/(cstar-4)-34)==0
assert 21<cstar<22 and 3*cstar/2<48 and cstar<30
print("Kernel slopes and axis ceiling OK",float(cstar))
