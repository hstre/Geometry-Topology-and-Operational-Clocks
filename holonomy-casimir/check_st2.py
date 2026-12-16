"""Symbolic checks for the ST² entry in research-log.md."""
import sympy as sp

if not __debug__:
    raise RuntimeError("Run without -O")

s, t, d = sp.symbols("s t d", positive=True)
volume = d*s*t**2/2
block = (-volume * sp.hessian(sp.log(volume), (s, t))).applyfunc(sp.factor)
assert block == sp.diag(d*t**2/(2*s), d*s)
k0, k1, k2 = volume, block[0, 0], block[1, 1]
assert sp.cancel(k0/(k1*k2**2)) == d**-2
assert sp.cancel(k0/k1) == s**2
assert sp.cancel(k0/k2) == t**2/2
assert all(k.subs({s: 1, t: sp.sqrt(2)}) == d for k in (k0, k1, k2))

x0, x1, y0, y1, S, T = sp.symbols("x0 x1 y0 y1 S T")
lines = [sp.cancel(x0*y0**2*f.subs({S: x1/x0, T: y1/y0}))
         for f in (sp.Integer(1), S, T)]
assert lines == [x0*y0**2, x1*y0**2, x0*y0*y1]

def disc(f):
    p = sp.Poly(f, y0, y1)
    return p.coeff_monomial(y0*y1)**2 - 4*p.coeff_monomial(y0**2)*p.coeff_monomial(y1**2)

assert [disc(f) for f in lines] == [0, 0, x0**2]
a, b, c, e, A, B, C = sp.symbols("a b c e A B C")
f = A*y0**2 + B*y0*y1 + C*y1**2
transformed = f.subs({y0: a*y0+b*y1, y1: c*y0+e*y1}, simultaneous=True)
assert sp.expand(disc(transformed) - (a*e-b*c)**2*disc(f)) == 0
print("ST2 checks passed")
