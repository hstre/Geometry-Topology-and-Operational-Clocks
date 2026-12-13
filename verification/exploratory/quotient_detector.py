"""One real transverse mode. Detector gap and all lengths in nu_0 units."""
import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.optimize import brentq

from einstein_branch import background_rhs, mode_background


def response(tol, samples):
    opts = dict(method="DOP853", rtol=tol, atol=tol / 100, dense_output=True)
    bg = solve_ivp(background_rhs, (0, 4), np.zeros(7), **opts)
    assert bg.success
    def at_eta(eta):
        return brentq(lambda s: bg.sol(s)[6] - eta, 0, 4)

    start, stop = map(at_eta, (0.30, 0.45))
    frequency = np.sqrt(9 + mode_background(bg.sol, start)[0])
    vacuum = np.array([1, -1j * frequency]) / np.sqrt(2 * frequency)

    def rhs(s, state):
        potential, conformal_rate = mode_background(bg.sol, s)
        return conformal_rate * np.array([state[1], -(9 + potential) * state[0]])

    def propagate(interval, initial):
        solution = solve_ivp(rhs, interval, initial, **opts)
        assert solution.success
        return solution.sol

    midpoint = propagate((-start, start), vacuum)(start)
    alpha, beta = np.linalg.solve(np.column_stack((vacuum, vacuum.conj())), midpoint)
    assert abs(abs(alpha)**2 - abs(beta)**2 - 1) < 1e-8
    s = np.linspace(start, stop, samples)
    X,Y,p,_,_,tau,eta = bg.sol(s)
    a_e = np.sqrt(12) * np.exp(Y + X/2)
    coupling = np.exp(1.5 * X)
    deta_ds = np.exp(X + 2 * Y) / np.sqrt(12)
    dtau_ds = a_e * deta_ds
    # Raised orthonormal electric component times a unit comoving harmonic.
    def electric(data):
        v, momentum = data
        return (momentum - 1.5 * p / deta_ds * v) / (coupling * a_e**2)

    ref = electric(propagate((start, stop), vacuum)(s))
    hist = electric(propagate((start, stop), midpoint)(s))
    gap = frequency / a_e[0]
    window = np.sin(np.pi * (tau - tau[0]) / (tau[-1] - tau[0]))**2
    kernel = window * np.exp(1j * gap * (tau - tau[0])) * dtau_ds
    def amplitude(field):
        return simpson(kernel * field, x=s)
    creation, annihilation = amplitude(ref.conj()), amplitude(ref)
    direct = amplitude(hist.conj())
    assert abs(direct - (alpha.conjugate()*creation + beta.conjugate()*annihilation)) < 100*tol
    n = abs(beta)**2
    baseline = abs(creation)**2
    sensitivity = abs(creation)**2 + abs(annihilation)**2
    averaged = baseline + n*sensitivity
    print(f"gap={gap:.8f} duration={tau[-1]-tau[0]:.8f} n={n:.9f}")
    print(f"vac={baseline:.10g} coherent={abs(direct)**2:.10g} dephased={averaged:.10g} sensitivity={sensitivity:.10g}")


if __name__ == "__main__":
    response(1e-10, 1001)
    response(1e-12, 2001)
