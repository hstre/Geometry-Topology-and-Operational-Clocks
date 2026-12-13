"""Finite-time evolution of Part III, Appendix B.1. Units: nu_0 = 1."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def background_rhs(s, state):
    X, Y, p, q, time, einstein_time, conformal_time = state
    volume = np.exp(X + 3 * Y)
    return (
        p, q, np.exp(-4 * X + 6 * Y) / 2, -np.exp(2 * X + 4 * Y) / 6,
        volume, volume * np.exp(X / 2), np.exp(X + 2 * Y) / np.sqrt(12),
    )


def mode_background(background, s):
    X, Y, p, q = background(abs(s))[:4]
    # The potential is even; both p and q change sign at negative s.
    radius = np.sqrt(12) * np.exp(Y)
    volume = np.exp(X + 3 * Y)
    potential = radius**2 * (
        np.exp(-6 * X) / 4 + (3 * q * p - 0.75 * p**2) / volume**2
    )
    return potential, volume / radius


def occupation(background, endpoint, eigenvalue, options):
    limit = brentq(lambda s: background(s)[6] - endpoint, 0, 10)
    potential, _ = mode_background(background, limit)
    frequency = np.sqrt(eigenvalue + potential)
    initial = np.array([1, -1j * frequency]) / np.sqrt(2 * frequency)

    def mode_rhs(s, state):
        potential, conformal_rate = mode_background(background, s)
        return conformal_rate * np.array([
            state[1], -(eigenvalue + potential) * state[0]
        ])

    solution = solve_ivp(mode_rhs, [-limit, limit], initial, **options)
    assert solution.success
    amplitude, momentum = solution.y[:, -1]
    assert abs(-2 * (amplitude.conjugate() * momentum).imag - 1) < 1e-8
    return abs((frequency * amplitude - 1j * momentum) / np.sqrt(2 * frequency))**2


def report(tolerance):
    options = dict(method="DOP853", rtol=tolerance, atol=tolerance / 100)
    solution = solve_ivp(background_rhs, [0, 100], np.zeros(7),
                         dense_output=True, **options)
    assert solution.success
    background = solution.sol
    maximum = brentq(lambda s: background(s)[2] / 2 + background(s)[3], 0.1, 10)
    X, Y, _, _, _, einstein_time, _ = background(maximum)
    print("rtol, tau_max, aE_max/aE_0:", tolerance, einstein_time, np.exp(X/2 + Y))
    print("t, tau, eta at harmonic time 100:", background(100)[4:])
    for endpoint in [0.15, 0.30]:
        for eigenvalue in [4, 9]:
            print("eta, lambda, |beta|^2:", endpoint, eigenvalue,
                  occupation(background, endpoint, eigenvalue, options))


if __name__ == "__main__":
    for tolerance in [1e-10, 1e-12]:
        report(tolerance)
