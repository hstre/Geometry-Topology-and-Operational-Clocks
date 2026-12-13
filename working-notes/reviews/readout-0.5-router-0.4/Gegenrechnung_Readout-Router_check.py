"""Independent checks for
  'Reading a Geometric History with a Resonant Ancilla' (working sketch 0.5)
  'An Addressable Hypercube Router for Resonant Quantum Modes' (research sketch 0.4)
Written without importing the author's scripts. Needs numpy, scipy.
"""
import numpy as np
from math import comb, ceil, log
from scipy.integrate import solve_ivp
from scipy.linalg import expm

ok = lambda name, got, want, tol: print(f"{'OK ' if abs(got-want)<=tol else 'XX '} {name}: {got:.10g} (paper {want})")

print("=== READOUT 1: background ===")
def bg(h, u):
    X, Y, Xp, Yp = u
    return [Xp, Yp, 0.5*np.exp(-4*X+6*Y), -np.exp(2*X+4*Y)/6]
R0 = np.sqrt(12.0)                       # nu0 = 1
def full(h, u):                          # add Einstein time tau (nu0=1) and conformal time eta
    X, Y, Xp, Yp, tau, eta = u
    d = bg(h, u[:4])
    return d + [np.exp(1.5*X+3*Y), np.exp(X+2*Y)/R0]
s = solve_ivp(full, [0, 100], [0]*6, rtol=1e-12, atol=1e-14, dense_output=True)
X, Y, Xp, Yp, tau, eta = s.y[:, -1]
ok("collapse ratio r", -Yp/Xp, (3+np.sqrt(21))/6, 1e-9)
ok("tau_* (nu0 tau at h=100)", tau, 3.24385, 1e-5)
from scipy.optimize import minimize_scalar
mx = minimize_scalar(lambda h: -np.exp(s.sol(h)[0]/2+s.sol(h)[1]), bounds=(0.1, 5), method='bounded',
                     options={'xatol': 1e-12})
ok("max aE/aE(0)", -mx.fun, 1.01705, 1e-5); ok("tau at max", s.sol(mx.x)[4], 0.99719, 1e-5)
hl = np.linspace(10, 14, 50); Ul = s.sol(hl)
print("    tau_*-tau over fit window: %.2e .. %.2e" % ((tau-Ul[4])[0], (tau-Ul[4])[-1]))
slope = np.polyfit(np.log(tau-Ul[4]), Ul[0]/2+Ul[1], 1)[0]
ok("exponent aE ~ (tau*-tau)^p", slope, 1/3, 1e-4)
# bounce terms: aE^2 mE^2 = 12 e^{-6X+2Y}; I''/I = 1.5 X'' + 2.25 X'^2 (conformal)
ok("aE^2 mE^2 at bounce", 12.0, 12, 0)
ok("I''/I at bounce = 1.5*X_hh*(dh/deta)^2", 1.5*0.5*R0**2, 9, 1e-12)

print("=== READOUT 2: mode occupation (own integration in conformal time) ===")
def Omega2(e, lam):
    h = np.interp(abs(e), s_eta, s_h); X, Y, Xh, Yh = s.sol(h)[:4]
    Xhh, Yhh = bg(h, [X, Y, Xh, Yh])[2:]
    he = R0*np.exp(-X-2*Y); hee = he*he*(-Xh-2*Yh)          # dh/deta and d2h/deta2
    Xe = Xh*he; Xee = Xhh*he*he + Xh*hee
    return lam + 12*np.exp(-6*X+2*Y) - (1.5*Xee + 2.25*Xe*Xe)
sh = np.linspace(0, 3, 300001); s_eta = s.sol(sh)[5]; s_h = sh
def beta2(e0, lam):
    w0 = np.sqrt(Omega2(-e0, lam)); v = 1/np.sqrt(2*w0)
    r = solve_ivp(lambda e, y: [y[1], -Omega2(e, lam)*y[0]], [-e0, e0],
                  [v, -1j*w0*v], rtol=1e-11, atol=1e-13)
    v1, w1 = r.y[:, -1]; w = np.sqrt(Omega2(e0, lam)); f = 1/np.sqrt(2*w)
    # v1 = a f + b f*, w1 = -i w (a f - b f*)
    b = (v1 - 1j*w1/w)/(2*np.conj(f)); return abs(b)**2
ok("|beta|^2 lam=9, +-0.30", beta2(0.30, 9), 0.06090736, 2e-7)
ok("|beta|^2 lam=9, +-0.15", beta2(0.15, 9), 0.00354754, 2e-8)

print("=== READOUT 3: resonant quadrature tap ===")
n = 0.06090735862998827; M = np.sqrt(n*(1+n)); Vp, Vm = .5+n+M, .5+n-M
def tap(eps):
    Va, Vr = .5+eps*(n-M), .5+eps*n
    F = 1/np.sqrt(((2-eps)*Vp+eps/2)*((2-eps)*Vm+eps/2))
    Sa, Sr = 2*Va**2, 2*Vr**2+1.5*(eps*M)**2
    return 2*Va, 2*Vr, 1-F, ceil(9*(Sa+Sr)/(eps*M)**2)
for eps, want in [(.01, (0.99613, 1.00122, 0.0006055, 1389159)),
                  (.05, (0.98067, 1.00609, 0.0029561, 55001)),
                  (.10, (0.96134, 1.01218, 0.0057365, 13585))]:
    got = tap(eps)
    for g, w, t in zip(got, want, (6e-6, 6e-6, 6e-8, 0)): ok(f"tap {eps}", g, w, t)
ok("rotated aligned axis 5%", 2*(.5+.05*(n+M)), 1.03151, 6e-6)
# Fock-space cross-check of F and of the B-quadrature variance at 5%
N = 40; a = np.diag(np.sqrt(np.arange(1, N)), 1); I = np.eye(N)
r = np.arcsinh(np.sqrt(n)); Sq = expm(0.5*r*(a@a - a.T@a.T))
psi = Sq[:, 0]; A, B = np.kron(a, I), np.kron(I, a)
th = np.arcsin(np.sqrt(.05)); BS = expm(th*(A.T@B - B.T@A))
out = BS@np.kron(psi, np.eye(N)[0]); rho = np.outer(out, out.conj()).reshape(N, N, N, N)
rhoA = np.einsum('ijkj->ik', rho); FA = np.real(psi.conj()@rhoA@psi)
ok("Fock: 1-F at 5%", 1-FA, 0.0029561, 2e-7)
xq = (B+B.T)/np.sqrt(2); pq = (B-B.T)/(1j*np.sqrt(2))
vx, vp = np.real(out.conj()@xq@xq@out), np.real(out.conj()@pq@pq@out)
ok("Fock: min(2V_B) at 5%", 2*min(vx, vp), 0.98067, 6e-6)
# warm ancilla / jitter rows
def warm(d, nb, sdeg, eps=.05):
    sr = np.radians(sdeg); v = .5+d*(eps*n+(1-eps)*nb); b = d*eps*M; m = np.exp(-2*sr**2)
    Sa = 2*(v-b*m)**2 + 3*b*b*((1+np.exp(-8*sr**2))/2-m*m); Sr = 2*v*v+1.5*b*b
    return 2*(v-b*m), 2*v, ceil(9*(Sa+Sr)/(b*m)**2), 2*(v+b*m)
for row, want in [((1, 0, 0), (0.98067, 1.00609, 55001)), ((.8, .01, 5), (1.00004, 1.02007, 91582)),
                  ((.36, .01, 5), (1.00002, 1.00903, 447224))]:
    g = warm(*row)
    for x, w, t in zip(g, want, (6e-6, 6e-6, 0)): ok(f"warm {row}", x, w, t)
ok("middle row rotated axis", warm(.8, .01, 5)[3], 1.04010, 6e-6)
F_nb = 1/np.sqrt(((2-.05)*Vp+.05*(.5+.01))*((2-.05)*Vm+.05*(.5+.01)))
ok("1-F with n_b=0.01", 1-F_nb, 0.00351, 6e-6)

print("=== READOUT 4: four time bins ===")
q = 1-0.95**0.25; w = q*(1-q)**np.arange(4)
early = 1+2*w*np.array([n-M, n, n, n]); late = 1+2*w*np.array([n-M]*3+[n])
for k in range(4): ok(f"B{k+1} early", early[k], [0.99507, 1.00153, 1.00151, 1.00149][k], 6e-6)
for k in range(4): ok(f"B{k+1} late", late[k], [0.99507, 0.99514, 0.99520, 1.00149][k], 6e-6)
W = w[1]+w[2]; Ve, Vl = .5+W*n, .5+W*(n-M)
ok("combined early", 2*Ve, 1.00305, 6e-6); ok("combined late", 2*Vl, 0.99034, 6e-6)
runs = lambda W: ceil(9*(2*(.5+W*n)**2+1.5*(W*M)**2 + 2*(.5+W*(n-M))**2)/(W*M)**2)
ok("runs B2+B3", runs(W), 221438, 0); ok("runs B2 alone", runs(w[1]), 877322, 0)
# loss/phase commutation: both arms give identical system covariance (Gaussian, any fixed phi)
rot = lambda p: np.array([[np.cos(p), -np.sin(p)], [np.sin(p), np.cos(p)]])
loss = lambda V, T: T*V + (1-T)/2*np.eye(2)
V0 = np.diag([Vp, Vm]); phi = 0.7; Ts = np.full(4, 1-q)   # each tap transmits 1-q
def system(event_after):
    V = V0
    for j in range(4):
        V = loss(V, Ts[j])
        if j+1 == event_after: V = rot(phi)@V@rot(phi).T
    return V
ok("system state early vs late (max diff)", np.abs(system(1)-system(3)).max(), 0, 1e-15)

print("=== READOUT 5: dark ports ===")
ok("D12 mean, uniform phase", n*2*w[0]*w[1]/(w[0]+w[1]), 0.00077107, 6e-9)
def click(eps, deg):
    T = eps*np.sin(np.radians(deg)/2)**2; p = 1-(1+n*T*(2-T))**-0.5
    return p, ceil(log(0.05)/log(1-p))
# the subsection does not state eps; the printed numbers need eps = 0.05
ok("10 deg click (eps=0.05)", click(.05, 10)[0], 2.31e-5, 6e-8)
ok("10 deg runs (eps=0.05)", click(.05, 10)[1], 129529, 0)
ok("30 deg runs (eps=0.05)", click(.05, 30)[1], 14713, 0)
print("    (with eps = w2+w3 = %.4f the 10 deg click would be %.3g)" % (W, click(W, 10)[0]))
# vacuum probability of a lossy squeezed vacuum = det(V+1/2)^(-1/2) -> generating function
T = 0.05*np.sin(np.radians(5))**2; Vt = loss(V0, T)
ok("P0 via determinant vs closed form", np.linalg.det(Vt+np.eye(2)/2)**-0.5, (1+n*T*(2-T))**-0.5, 1e-15)

print("=== ROUTER 1: XOR permutation and phases ===")
Xm, Zm, I2 = np.array([[0, 1], [1, 0]]), np.diag([1, -1]), np.eye(2)
def kron_axis(op, j, d):
    out = np.array([[1.0]])
    for i in range(d): out = np.kron(out, op if i == j else I2)
    return out
for d in (2, 3, 4):
    Hs = sum(kron_axis(Xm, j, d) for j in range(d)); U = expm(-1j*np.pi/4*Hs); bad = 0
    for k in range(2**d):
        kb = [(k >> (d-1-j)) & 1 for j in range(d)]
        Dk = np.diag([(-1)**bin(k & x).count('1') for x in range(2**d)])
        R = U.conj().T@Dk@U; h = sum(kb)
        for x in range(2**d):
            want = 1j**h*(-1)**bin(k & x).count('1')
            bad += abs(R[x ^ k, x]-want) > 1e-12
        Hk = sum(kron_axis(Xm, j, d) for j in range(d) if kb[j])
        P = np.zeros((2**d, 2**d)); P[np.arange(2**d) ^ k, np.arange(2**d)] = 1
        bad += np.abs(expm(-1j*np.pi/2*Hk) - (-1j)**h*P).max() > 1e-12 if h else 0
    ok(f"d={d}: R_k phases and concurrent exchange (mismatches)", bad, 0, 0)
    Par = np.diag([(-1)**bin(x).count('1') for x in range(2**d)])
    ok(f"d={d}: parity mask reverses exchange", np.abs(Par@U@Par - U.conj().T).max(), 0, 1e-12)

print("=== ROUTER 2: calibration errors ===")
def zh(h, e, dl):
    th = np.pi*(1+e)/4; Ut = expm(-1j*th*Xm); Mk = np.diag([1, -np.exp(1j*dl)])
    one = (Ut.conj().T@Mk@Ut)[1, 0]/1j          # divide by ideal phase i
    return one**h
for h, e, dd, Pw, Fw in [(2, .01, 0, .99951, .99975), (2, 0, 5, .99620, .99620), (2, .01, 5, .99571, .99595),
                         (4, .01, 0, .99901, .99951), (4, 0, 5, .99241, .98863), (4, .01, 5, .99143, .98815)]:
    z = zh(h, e, np.radians(dd)); zf = (np.cos(np.pi*e/2)*np.cos(np.radians(dd)/2)*np.exp(1j*np.radians(dd)/2))**h
    ok(f"z_h formula h={h} e={e} d={dd}", abs(z-zf), 0, 1e-12)
    ok("  P_target", abs(z)**2, Pw, 6e-6); ok("  F_Bell", abs(1+z)**2/4, Fw, 6e-6)
ok("separable threshold sqrt(T)", np.sqrt(2)-1, 0.41421356, 1e-8)
ok("direct-exchange control at delta=0 equals echo (h=4,e=1%)", abs(zh(4, .01, 0)) - np.cos(np.pi*.01/2)**4, 0, 1e-12)

print("=== ROUTER 3: time-bin calibration and Walsh test ===")
ok("10 deg dark fraction", np.sin(np.radians(5))**2, 0.00760, 6e-6)
ok("signed contrast at quadrature", np.sin(np.radians(10)), 0.17365, 6e-6)
for h, Fw in [(2, .99810), (4, .99620)]:
    z = zh(h, 0, np.radians(5)); ok(f"Bell after trim h={h}", (1+abs(z))**2/4, Fw, 6e-6)
    ok(f"  gain formula h={h}", (1+abs(z))**2/4 - abs(1+z)**2/4, abs(z)*(1-np.cos(np.angle(z)))/2, 1e-12)
a15 = np.radians(15)
walsh = lambda ph, k: abs(1j**bin(k).count('1')/4*sum((-1)**bin(k & j).count('1')*np.exp(1j*ph[j]) for j in range(4)))**2
pair = [a15, -a15, -a15, a15]; add = [a15+a15, a15-a15, -a15+a15, -a15-a15]
ok("pair-pattern -> pair port", walsh(pair, 3), 0.0670, 6e-5); ok("additive -> pair port", walsh(add, 3), 0.0045, 6e-5)
Pa = [walsh(add, k) for k in range(4)]; Pp = [walsh(pair, k) for k in range(4)]
ok("product test additive P0P11-P01P10", Pa[0]*Pa[3]-Pa[1]*Pa[2], 0, 1e-15)
print(f"    product test pair pattern P0P11-P01P10 = {Pp[0]*Pp[3]-Pp[1]*Pp[2]:.4g} (nonzero, as intended)")
