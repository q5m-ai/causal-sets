"""Synchronized arithmetic measurements of the twice-forward profile. See notes/shared-clocks.md."""

import numpy as np

from arithmetic_history import packet, tangent
from propagation_tail import compositions, multiplier, null_residue


def _differences(tones):
    z = np.asarray(tones, float)
    if z.ndim != 1 or not len(z) or not np.isfinite(z).all() or np.ptp(z) > 26:
        raise ValueError('use a nonempty finite bank spanning at most 26')
    return z[:, None]-z[None, :]


def shared(order, tones, n=256):
    """Average two clocks at the SAME total log scale, not two averaged clocks."""
    q = _differences(tones)
    offsets, idx = np.unique(q.ravel(), return_inverse=True)
    forward, _ = compositions(order, offsets, n)
    return forward[idx].reshape(q.shape)


def tangent_bank(ricci, tones):
    """Continuum tangent only. Diagonal = total mass, not action on constants."""
    q = _differences(tones)
    phi = packet(tangent, q.ravel(), 512).reshape(q.shape)
    return phi**2*multiplier(ricci, -4j*q)


def from_beat(gap, beat, mass):
    """T5 null residue and absolute error gains for beat and mass, respectively."""
    if not 0 < gap <= 26 or not np.isfinite([beat, mass]).all() or not np.isreal(mass):
        raise ValueError('use a positive gap through 26, finite beat and real mass')
    # Convert the diagonal into the opposite-leg entry used by the old inversion.
    zero, line = packet(tangent, [0., gap], 512)
    ratio = abs(line/zero)**2
    estimate, gain, back_gain = null_residue(gap, beat, mass*ratio)
    return estimate, gain, back_gain*ratio


if __name__ == '__main__':
    from mpmath import mp
    with mp.workdps(24):
        zeros = [float(mp.zetazero(i).imag) for i in range(1, 41)]
    best = np.argmin(np.diff(zeros))
    for name, c in [('conformal', np.diag([-6., 2., 2., 2.])),
                    ('Einstein', np.diag([-1., 1., 1., 1.]))]:
        print(name, 'indices, gap, beat, residue, beat gain, mass gain')
        for i in [0, best]:
            tones = zeros[i:i+2]
            f = tangent_bank(c, tones)
            gap = tones[1]-tones[0]
            print(i+1, i+2, gap, f[1, 0], *from_beat(gap, f[1, 0], f[0, 0].real))
