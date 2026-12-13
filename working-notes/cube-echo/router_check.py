"""Verify every addressed port, including phases and both direct-swap controls."""
import numpy as np
from scipy.linalg import expm


def check(d):
    count = 2**d
    identity = np.eye(count)
    axes = [identity[:, np.arange(count) ^ (1 << j)] for j in range(d)]
    spread = expm(-1j*np.pi*sum(axes)/4)
    for k in range(count):
        parity = np.array([(-1)**((j & k).bit_count()) for j in range(count)])
        echo = spread.conj().T @ (parity[:,None]*spread)
        perm = identity[:,np.arange(count)^k]
        phase = (1j)**k.bit_count()*parity
        np.testing.assert_allclose(echo, perm*phase, atol=1e-13)
        subset = [axis for j,axis in enumerate(axes) if k & (1<<j)]
        if subset:
            parallel = expm(-1j*np.pi*sum(subset)/2)
            np.testing.assert_allclose(parallel,(-1j)**len(subset)*perm,atol=1e-13)
        np.testing.assert_allclose(echo.conj().T@echo,identity,atol=1e-13)
    # Bell overlap after independent uniform loss with phase-corrected amplitude.
    t = .9
    surv = np.diag([1,np.sqrt(t)])
    loss = np.array([[0,np.sqrt(1-t)],[0,0]])
    bell = np.array([1,0,0,1])/np.sqrt(2)
    fidelity = sum(abs(bell @ np.kron(identity[:2,:2],K) @ bell)**2 for K in (surv,loss))
    assert np.isclose(fidelity,(1+np.sqrt(t))**2/4)
    print(f'{count} masks x {count} inputs verified; loss-test Bell overlap {fidelity:.8f}')


if __name__ == '__main__':
    for dimension in (2,3,4):
        check(dimension)
