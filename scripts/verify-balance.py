"""Ball enclosures for notes/arithmetic-balance.md, including the uncomputed tail.

Run with: uv run --no-project --with python-flint==0.8.0 python scripts/verify-balance.py
Not imported by the standard Python suite. Assumes the documented Arb guarantees.
"""

from flint import acb, arb, ctx


ctx.prec = 160
pi = arb.pi()
zeros = acb.zeta_zeros(1, 4)
assert arb(31).zeta_nzeros() == 4
assert all(z.real == .5 and 14 < z.imag < 31 for z in zeros)
assert all(x.imag < y.imag for x, y in zip(zeros, zeros[1:]))
assert (2+arb.const_euler()-(4*pi).log())/2 < arb('.024')

for scale in (arb(1), arb(6)/5):
    A = C = D = arb(0)
    for zero in zeros:
        q = zero.imag
        h = q/scale
        s = acb(2, -h)
        w = abs(3*h*s.zeta()/(pi*(pi*h/2).sinh()))**2
        b = (s-1-3*(s+3)*(s+2).zeta()/(pi**2*s.zeta())).real
        A += w
        C += w*b
        D += w*q**2
        if scale == 1:
            print('one mode', q, b, -9*q**2/b)
    # For q>=31: w<=16 q^2 exp(-pi q/scale), |b|<=2q.
    # Sum q^-2 < .03 and the weighted envelopes are decreasing.
    bound = arb('.03')*16*31**4*(-pi*31/scale).exp()
    A += arb(0, bound)
    C += arb(0, 2*31*bound)
    D += arb(0, 31**2*bound)
    coupling = -9*D/C
    print('scale', scale, 'A C D K', A, C, D, coupling)
    if scale == 1:
        assert C < 0 and arb('1351.6398202194') < coupling < arb('1351.6398202196')
    else:
        assert C > 0 and -9095 < coupling < -9094
