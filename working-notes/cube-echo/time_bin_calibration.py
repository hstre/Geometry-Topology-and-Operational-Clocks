"""Simulate two-bin calibration and validate it against the reference--target Bell state."""
import numpy as np
from scipy.linalg import expm


def bin_contrast(reference, signal, phase):
    rotated = np.exp(1j*phase)*reference
    bright = abs(rotated+signal)**2/2
    dark = abs(rotated-signal)**2/2
    return (bright-dark)/(bright+dark), dark/(bright+dark)


def target(d, degrees):
    ports = np.arange(2**d)
    adjacency = sum(np.eye(len(ports))[:,ports ^ (1<<j)] for j in range(d))
    pulse = expm(-1j*np.pi*adjacency/4)
    mask = np.exp(1j*(np.pi+np.deg2rad(degrees))*np.array([int(x).bit_count() for x in ports]))
    return (pulse.conj().T @ (mask*pulse[:,0]))[-1]/(1j**d)


def bell_overlap(z):
    # The lost excitation leaves the reference excited and the target empty.
    surviving = np.array([1,0,0,z])/np.sqrt(2)
    rho = np.outer(surviving,surviving.conj())
    rho[2,2] += (1-abs(z)**2)/2
    bell = np.array([1,0,0,1])/np.sqrt(2)
    return (bell @ rho @ bell).real


def check(d, degrees, storage_phase):
    z = target(d,degrees)
    def estimate(amplitude):
        reference = 0.8*np.exp(1j*storage_phase)
        c,_ = bin_contrast(reference,amplitude,0)
        s,_ = bin_contrast(reference,amplitude,np.pi/2)
        return c+1j*s
    phase = np.angle(estimate(z)/estimate(target(d,0)))
    corrected = z*np.exp(-1j*phase)
    assert np.isclose(corrected,abs(z))
    assert np.isclose(bell_overlap(corrected),(1+abs(z))**2/4)
    _,dark = bin_contrast(abs(z),z,0)
    print(d,degrees, 'phase, balanced dark fraction, population, Bell before and after:',
          np.rad2deg(phase),dark,abs(z)**2,bell_overlap(z),bell_overlap(corrected))


if __name__ == '__main__':
    for dimension in (2,4):
        for error in (-5,0,5):
            check(dimension,error,0.07)
