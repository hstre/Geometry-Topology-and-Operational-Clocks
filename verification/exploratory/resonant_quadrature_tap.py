"""Resonant tapping of one squeezed vacuum; vacuum quadrature variance = 1/2."""
import numpy as np
from scipy.special import gammaln

mean_number = 0.06090735863
pair_amplitude = np.sqrt(mean_number * (1 + mean_number))


def pure_state_overlap(tap):
    """Probability to pass an ideal projection onto the original squeezed state."""
    variances = 0.5 + mean_number + np.array([-1, 1]) * pair_amplitude
    output = (1 - tap) * variances + tap / 2
    return 1 / np.sqrt(np.prod(variances + output))


def fock_overlap(tap, cutoff=36):
    """Independent pure-loss Kraus calculation in a finite number basis."""
    k = np.arange(cutoff // 2)
    state = np.zeros(cutoff)
    log_coeff = 0.5 * gammaln(2*k+1) - gammaln(k+1) - k*np.log(2)
    state[::2] = (np.exp(log_coeff) * (-np.sqrt(mean_number/(1+mean_number)))**k
                  / (1 + mean_number)**0.25)
    result = 0.
    for lost in range(cutoff):
        remaining = np.arange(cutoff-lost)
        log_binomial = gammaln(remaining+lost+1)-gammaln(remaining+1)-gammaln(lost+1)
        weights = np.exp(log_binomial/2)*tap**(lost/2)*(1-tap)**(remaining/2)
        result += np.dot(state[remaining], weights*state[remaining+lost])**2
    return result


def report(tap):
    mixed = 0.5 + tap * mean_number
    contrast = tap * pair_amplitude
    aligned = mixed - contrast
    # Uniformly random phase per independent preparation; mean quadrature known zero.
    noise_aligned = 2 * aligned**2
    noise_mixed = 2 * mixed**2 + 1.5 * contrast**2
    samples = np.ceil(9*(noise_aligned+noise_mixed)/contrast**2)
    overlap = pure_state_overlap(tap)
    assert abs(overlap - fock_overlap(tap)) < 1e-12
    print(f'{tap:.2f} {2*aligned:.7f} {2*mixed:.7f} {tap*mean_number:.8f} '
          f'{1-overlap:.8f} {samples:.0f}')


if __name__ == '__main__':
    print('tap V_align/V_vac V_random/V_vac mean_removed infidelity runs_per_arm')
    for fraction in (0.01, 0.05, 0.1):
        report(fraction)
