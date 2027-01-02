"""Unmarked link moments on two plane-wave futures. See notes/vacuum-links.md."""

import argparse
from math import pi, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp

from order_response import reduce_blocks


class Wave:
    """Jacobi frame for a diagonal vacuum wave on 0 <= u <= 1."""

    def __init__(self, amplitude, front=True, step=.04):
        if not abs(amplitude) <= 9 or not 0 < step <= 1:
            raise ValueError('use |amplitude| <= 9 and step in (0,1]')

        def rhs(t, y):
            h = amplitude
            if front:
                h *= np.exp(-1/(16*(t-.25))) if t > .25 else 0.
            return [y[1], h*y[0], y[3], h*y[2], y[5], -h*y[4], y[7], -h*y[6]]

        sol = solve_ivp(rhs, (0., 1.), [1., 0., 0., 1.]*2, method='DOP853',
                        max_step=step, rtol=7e-14, atol=1e-15, dense_output=True)
        if not sol.success:
            raise ArithmeticError(sol.message)
        self.solution = sol.sol
        self.front = front
        self.flat = amplitude == 0

    def frame(self, t):
        t = np.asarray(t)
        return self.solution(t.ravel()).reshape((2, 4)+t.shape)

    def axes(self, s, t):
        # Broadcast only the time arguments, not the transverse index.
        f, g = self.frame(s), self.frame(t)
        return np.stack([a[0]*b[2]-a[2]*b[0] for a, b in zip(f, g)])

    def width(self, s, t):
        return np.sqrt(self.axes(s, t).prod(axis=0))

    def sprinkle(self, expected, seed):
        """Poisson cloud; expected is the count for the flat unit diamond."""
        rng = np.random.default_rng(seed)
        total = self.width(0., 1.)
        u = rng.beta(2, 2, rng.poisson(expected/total))
        if not len(u):
            return np.empty((0, 4))
        # D(s,t) <= t-s for the trace-free profile before focusing.
        prob = self.width(0., u)*self.width(u, 1.)/(u*(1-u))
        if np.any(prob > 1+1e-9):
            raise ArithmeticError('Jacobi thinning envelope exceeded')
        u = u[rng.random(len(u)) < prob]
        if not len(u):
            return np.empty((0, 4))
        parts = rng.dirichlet([1., 1., .5, .5], len(u))
        q = self.axes(0., u)*self.axes(u, 1.)/self.axes(0., 1.)[:, None]
        x = np.sqrt(2*q*parts[:, 2:].T)*rng.choice([-1., 1.], q.shape)
        frame = self.frame(u)
        v = parts[:, 0]+.5*np.sum(x*x*frame[:, 3]/frame[:, 2], axis=0)
        return np.column_stack((u, v, x.T))

    def volume_ratio(self):
        """Physical volume relative to the same coordinate tips in flat space."""
        integral, _ = quad(lambda s: self.width(0., s)*self.width(s, 1.), 0., 1.,
                           points=[.25], epsabs=1e-13, epsrel=1e-12)
        return 6*integral/self.width(0., 1.)

    def with_past(self, expected, seed, past, matched=False):
        """Replace a common flat ideal by an independent shared draw."""
        if not (self.front or self.flat):
            raise ValueError('need a flat past')
        span = 1/sqrt(self.volume_ratio()) if matched else 1.
        if span <= .75 or (matched and len(past) > expected):
            raise ValueError('common ideal does not fit')
        rng = np.random.default_rng(seed)
        out = [past]
        left = expected-len(past)
        while True:
            pts = self.sprinkle(expected if not matched else max(32, 1.1*left), rng)
            pts *= [1., span, sqrt(span), sqrt(span)]
            gap = .25-pts[:, 0]
            inside = (gap > 0) & (2*gap*(.75-pts[:, 1]) > np.sum(pts[:, 2:]**2, axis=1))
            pts = pts[~inside]
            out.append(pts[:left] if matched else pts)
            left -= len(pts)
            if not matched or left <= 0:
                return np.vstack(out)

    def blocks(self, points):
        """Predecessors of successive rows, for points sorted by increasing u."""
        u, v = points[:, :2].T
        if not len(u) or u[0] <= 0 or u[-1] >= 1 or not np.all(np.diff(u) > 0):
            raise ValueError('require strictly increasing interior u coordinates')
        frame = self.frame(u)
        x = points[:, 2:].T
        pos = x/frame[:, 2]
        theta = frame[:, 0]/frame[:, 2]
        slack = v-.5*np.sum(x*x*frame[:, 3]/frame[:, 2], axis=0)
        for start in range(0, len(u), 96):
            end = min(start+96, len(u))
            rows = slice(start, end)
            mask = u[rows, None] > u[:end]
            gap = 2*(slack[rows, None]-slack[:end])
            for a, z in zip(theta, pos):
                diff = a[:end]-a[rows, None]
                diff[~mask] = 1.
                gap -= (z[:end]-z[rows, None])**2/diff
            yield mask & (gap > 0)


def read_order(n, blocks):
    """Second and fourth moments, and flat prediction error of two passes."""
    if n < 2:
        raise ValueError('need at least two points')
    counts = np.zeros((2, n))

    def counted():
        offset = 0
        for block in blocks:
            counts[0, offset:offset+len(block)] = block.sum(axis=1)
            counts[1, :block.shape[1]] += block.sum(axis=0)
            offset += len(block)
            yield block

    skew = reduce_blocks(n, counted())
    left, right = np.sqrt(counts/(n-1))
    one = skew @ np.ones(n)
    two = skew @ one
    residual = two-pi**2/3*(2*(left-right)**2-left-right)
    return np.array([np.mean(v*v) for v in (one, two, residual)])


def trial(n, index, matched=False):
    if type(n) is not int or n < 2 or type(index) is not int or index < 0:
        raise ValueError('need integer n >= 2 and nonnegative trial index')
    seed = [20270122 if matched else 20270121, n, index]
    flat = Wave(0.)
    if matched:
        rng = np.random.default_rng(seed+[0])
        count = rng.binomial(n, 9/256)
        rows = []
        while len(rows) < count:
            rows.extend(flat.sprinkle(max(32, 1.2*count), rng))
        past = np.asarray(rows[:count]).reshape(count, 4)
    else:
        past = flat.sprinkle(n*9/256, seed+[0])
    past *= [.25, .75, sqrt(3)/4, sqrt(3)/4]
    for j, wave in enumerate([flat, Wave(9.)]):
        pts = wave.with_past(n, seed+[j+1], past, matched)
        blocks = wave.blocks(pts[pts[:, 0].argsort()])
        yield len(past), len(pts), *read_order(len(pts), blocks)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1)
    parser.add_argument('--matched', action='store_true', help='equal volume and fixed total count')
    parser.add_argument('--size', type=int, choices=[2048, 8192], default=2048)
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    print('trial wave common total m2 m4 residual')
    for i in range(args.trials):
        for which, row in enumerate(trial(args.size, i, args.matched)):
            print(i, which, *row, flush=True)
