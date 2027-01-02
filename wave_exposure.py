"""Check the null-density coefficient with the second-moment control in notes/wave-exposure.md."""

import numpy as np
from scipy.special import roots_legendre


def _width(t, e):
    # Two Jacobi axes of the constant trace-free wave. All arguments are positive.
    z = np.sqrt(e)*t
    return t*np.sqrt((np.sinh(z)/z)*(np.sin(z)/z))


def _volume(t, e, x, w):
    r = np.asarray(t)[..., None]
    return r[..., 0]*((_width(r*x, e)*_width(r*(1-x), e)) @ w)/_width(t, e)


def _moment(t, e, x, w):
    # Integrate out the slacks with E[A^2]=E[C^2]=1/6, E[AC]=1/12.
    def incoming(u):
        r = u[..., None]
        cuts = _width(r*x, e)*_width(r*(1-x), e)/np.sqrt(_volume(r*(1-x), e, x, w))
        return u*(cuts @ w)/_width(u, e)

    i, j = incoming(t*x), incoming(t*(1-x))
    density = t*_width(t*x, e)*_width(t*(1-x), e)/_width(t, e)
    return 15*((density*(i*i+j*j-i*j)) @ w)/(54*_volume(t, e, x, w)**2)


def wave_control(e, depth=18):
    """Integrate the null coefficient and pair mass, not the full packet response."""
    if not .01 <= e <= 4 or type(depth) is not int or not 6 <= depth <= 32:
        raise ValueError('use wave parameter in [.01,4] and depth 6 through 32')
    x, w = roots_legendre(depth)
    x, w = (1+x)/2, w/2
    full = _volume(1., e, x, w)
    p = np.sqrt(_volume(x, e, x, w)/full)
    density = 2*_width(x, e)*_width(1-x, e)*_volume(1-x, e, x, w)/(3*full**2*_width(1., e))
    signal = np.array([_moment(d, e, x, w)-1 for d in x])/(-11*e*e/5292)
    return w @ (density*signal**2/p), w @ density/4


if __name__ == '__main__':
    print('e null_coefficient pair_mass')
    for amp in [4., 1., .5, .25, .125, .0625]:
        print(amp, *wave_control(amp))
    print('flat limit', 1/495, 1/20)
