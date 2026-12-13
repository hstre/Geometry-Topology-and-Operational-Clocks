"""Static common exchange calibration and additive half-cube mask overrotation."""
import numpy as np
from scipy.linalg import expm


def verify(d, error, degrees):
    size = 2**d
    ports = np.arange(size)
    delta = np.deg2rad(degrees)
    adjacency = sum(np.eye(size)[:, ports ^ (1 << j)] for j in range(d))
    pulse = expm(-1j*np.pi/4*(1+error)*adjacency)
    for k in range(size):
        h = k.bit_count()
        address_bits = np.array([(int(x) & k).bit_count() for x in ports])
        mask = np.exp(1j*(np.pi+delta)*address_bits)
        router = pulse.conj().T @ (mask[:, None]*pulse)
        target = router[ports ^ k, ports] / (1j**h*(-1.)**address_bits)
        per_axis = np.cos(np.pi*error/2)*np.cos(delta/2)*np.exp(1j*delta/2)
        np.testing.assert_allclose(target, per_axis**h, atol=1e-13)
    return abs(target[0])**2, abs(1+target[0])**2/4


if __name__ == '__main__':
    for error, degrees in [(0.01,0),(0,5),(.01,5)]:
        for d in (2,3,4):
            print(error,degrees,d,*verify(d,error,degrees))
