"""Uniform hypercube echo: direct propagation versus the Walsh prediction."""
import numpy as np
from scipy.linalg import expm

N_IN = 0.06090735863
TAP = 0.05


def check(dimension):
    size = 2**dimension
    indices = range(size)
    vertices = np.arange(size)
    adjacency = np.zeros((size, size))
    for j in indices:
        for axis in range(dimension):
            adjacency[j, j ^ (1 << axis)] = 1
    spread = expm(-1j*np.pi*adjacency/4)
    characters = np.array([[(-1)**((j & k).bit_count()) for j in indices] for k in indices])

    def echo(mask):
        result = spread.conj().T @ (mask*spread[:, 0])
        predicted = np.array([1j**k.bit_count() for k in indices])*(characters @ mask)/size
        np.testing.assert_allclose(result, predicted, atol=1e-13)
        return abs(result)**2

    angle = np.deg2rad(15)
    for k in indices:
        p = echo(np.exp(1j*angle*characters[k]))
        expected = np.zeros(size)
        expected[0] += np.cos(angle)**2
        expected[k] += np.sin(angle)**2
        np.testing.assert_allclose(p,expected, atol=1e-13)
    additive = echo(np.exp(1j*angle*(characters[1]+characters[2])))
    np.testing.assert_allclose(additive[0]*additive[3],additive[1]*additive[2],atol=1e-13)
    pair = echo(np.exp(1j*angle*characters[3]))
    local_outputs = [echo(np.exp(2j*angle*(vertices==j))) for j in indices]
    np.testing.assert_allclose(local_outputs, np.tile(local_outputs[0],(size,1)),atol=1e-13)
    delta = np.deg2rad(30)
    # Opposite halves have intensity transmissions 1 and 0.9.
    dark = abs(1-np.sqrt(.9)*np.exp(1j*delta))**2/4
    compensated = (1+np.sqrt(.9)**2-2*np.sqrt(.9)*np.cos(delta))/4
    np.testing.assert_allclose(dark,compensated)
    print(f'd={dimension}: pair port={pair[3]:.8f}, additive pair port={additive[3]:.8f}, '
          f'one-site dark total={local_outputs[0][1:].sum():.8f}, '
          f'pair dark mean={TAP*N_IN*pair[3]:.9f}, '
          f'loss-only leakage={(1-np.sqrt(.9))**2/4:.8f}')


if __name__ == '__main__':
    for d in (2,3,4):
        check(d)
