"""Lossless four-tap timing test and balanced two-path phase control.
All quadrature variances reported in vacuum units; n is the prepared mode occupation.
"""
import numpy as np

n = 0.06090735863
M = np.sqrt(n*(1+n))
budget = 0.05
tap = 1-(1-budget)**0.25
weights = tap*(1-tap)**np.arange(4)
phase = 2*np.pi*np.arange(128)/128


def angle_moments(weight):
    aligned = 1+2*weight*(n-M)
    varying = 1+2*weight*(n-M*np.cos(2*phase))
    random = varying.mean()
    noise = 2*aligned**2 + 3*np.mean(varying**2)-random**2
    return aligned, random, int(np.ceil(9*noise/(random-aligned)**2))


def splitter(fraction):
    t, r = np.sqrt(1-fraction), np.sqrt(fraction)
    return np.array([[t, -r], [r, t]], complex)


def route(j, phi):
    matrix = np.eye(5, dtype=complex)
    for k in range(1,5):
        matrix[[0,k]] = splitter(tap) @ matrix[[0,k]]
        if k == j:
            matrix[0] *= np.exp(1j*phi)
    assert np.allclose(matrix @ matrix.conj().T, np.eye(5))
    return matrix[:,0]


def variance(amplitude):
    return 1+2*n*abs(amplitude)**2-2*M*(amplitude**2).real


def cascade():
    print('tap, weights', tap, weights)
    mid = weights[1:3].sum()
    print('middle mode fixed/random, runs', angle_moments(mid))
    print('one-bin fixed/random, runs', [angle_moments(w) for w in weights])
    for j in (1,3):
        transfer = np.stack([route(j,p) for p in phase])
        middle = transfer[:,2:4] @ np.sqrt(weights[1:3]/mid)
        print('after', j, 'four variances', variance(transfer[:,1:]).mean(axis=0),
              'middle, retained', variance(middle).mean(), variance(transfer[:,0]).mean())
        assert np.allclose(variance(middle).mean(), angle_moments(mid)[int(j==1)])


def square():
    mix = splitter(.5)
    for degrees in (0,5,10,30,90):
        delta = np.deg2rad(degrees)
        network = mix.T @ np.diag([1,np.exp(1j*delta)]) @ mix
        bright, dark = budget*abs(network[:,0])**2
        assert np.isclose(dark, budget*np.sin(delta/2)**2)
        assert np.isclose(bright+dark, budget)
        # Exact on/off probability using squeezed-vacuum photon-number generating function.
        log_p0 = -0.5*np.log1p(n*dark*(2-dark))
        click = -np.expm1(log_p0)
        runs = int(np.ceil(np.log(.05)/log_p0)) if dark>1e-25 else None
        print(degrees,'dark mean, click, runs95',n*dark,click,runs)
    print('bright aligned / random', angle_moments(budget)[:2])


if __name__ == '__main__':
    cascade()
    square()
