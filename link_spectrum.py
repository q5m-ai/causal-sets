"""Constant-source spectrum of the 4D link commutator; notes/link-spectrum.md.

Use the real skew matrix; multiplying by i gives the Hermitian operator.
No angular projections, embedding fits, tensor selector or zero tables.
"""

import argparse
from math import pi, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import csr_matrix

from causal_forks import _before, _diamond


def _reduce(n, blocks):
    # The blocks list pasts in a topological order. On taking the latest
    # remaining predecessor, discard its whole past, not just its links.
    past, cols, ptr = [], [], [0]
    for block in blocks:
        for packed in np.packbits(block, axis=1, bitorder='little'):
            row = int.from_bytes(packed, 'little')
            if row.bit_length() > len(past):
                raise ValueError('expected a strict order')
            mask = row
            while mask:
                j = mask.bit_length()-1
                if past[j] & ~row:
                    raise ValueError('expected transitive closure')
                cols.append(j)
                mask ^= 1 << j
                mask &= ~past[j]
            ptr.append(len(cols))
            past.append(row)
    links = csr_matrix((np.ones(len(cols)), np.asarray(cols, dtype=np.int32), ptr), (n, n))
    return (links-links.T)*(sqrt(pi/n)/3)


def link_operator(order):
    """Real skew operator in input order; order[i,j] means i precedes j."""
    order = np.asarray(order)
    if (order.dtype != bool or order.ndim != 2 or order.shape[0] != order.shape[1]
            or not len(order)):
        raise ValueError('expected a nonempty square Boolean order')
    ids = order.sum(axis=0).argsort()
    blocks = (order[np.ix_(ids, ids[i:i+128])].T for i in range(0, len(ids), 128))
    inverse = ids.argsort()
    return _reduce(len(order), blocks)[inverse][:, inverse]


def _points(n, seed, expansion):
    # Physical volume in conformal coordinates; rescale times (-1,1) to
    # (0,1) in the acceptance ratio. The order itself is unchanged.
    if expansion == 0:
        return _diamond(n, seed)
    rng = np.random.default_rng(seed)
    out = []
    while n:
        pts = _diamond(min(65536, 64*n), rng)
        accept = ((1-expansion)/(1-expansion*(pts[:, 0]+1)/2))**4
        kept = pts[rng.random(len(pts)) < accept][:n]
        out.append(kept)
        n -= len(kept)
    return np.vstack(out)


def sample_operator(n, seed, expansion=0.):
    """Same operator using streamed relations, returned in increasing time."""
    if type(n) is not int or n < 1 or not 0 <= expansion <= .8:
        raise ValueError('positive integer count and expansion in [0,.8] required')
    points = _points(n, seed, expansion)
    x = points[points[:, 0].argsort()]
    blocks = (_before(x[:i+128], x[i:i+128]).T for i in range(0, n, 128))
    return _reduce(n, blocks)


def couplings(skew, depth):
    """Lanczos off-diagonals for a real skew operator, starting at ones."""
    if type(depth) is not int or depth < 1:
        raise ValueError('positive integer depth required')
    n = skew.shape[0]
    q = np.empty((min(depth, n), n))
    q[0] = 1/sqrt(n)
    edges = []
    for i in range(1, len(q)):
        v = skew @ q[i-1]
        # Full reorthogonalization: do not count a converged mode twice.
        for _ in range(2):
            v -= (q[:i] @ v) @ q[:i]
        norm = np.linalg.norm(v)
        if norm <= 1e-13:
            break
        edges.append(norm)
        q[i] = v/norm
    return np.array(edges)


def measure(edges):
    """Nodes and source masses of the Hermitian compression (both signs)."""
    diagonal = np.zeros(len(edges)+1)
    try:
        nodes, vecs = eigh_tridiagonal(diagonal, edges)
    except np.linalg.LinAlgError:
        # Some nearly split Krylov chains defeat STEMR. Retry the same
        # tridiagonal by QR, without dropping small couplings or modes.
        nodes, vecs = eigh_tridiagonal(diagonal, edges, lapack_driver='stev')
    return nodes, vecs[0]**2


def response(edges, scale):
    """Compressed constant-source resolvent, not the full spectral trace."""
    nodes, mass = measure(edges)
    return (1/(1+(np.asarray(scale)[..., None]*nodes)**2)) @ mass


def diagnostics(skew, depth=80):
    """First couplings, two heaviest positive peaks, and three responses."""
    edges = couplings(skew, depth)
    nodes, mass = measure(edges)
    pos = np.flatnonzero(nodes > 1e-12)
    if len(pos) < 2:
        raise ValueError('need two resolved positive modes')
    peaks = pos[np.argsort(-mass[pos])[:2]]
    return np.r_[edges[:3], nodes[peaks], 2*mass[peaks], response(edges, [1, 2, 4])]


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--trials', type=int, default=1)
    parser.add_argument('--large', action='store_true')
    args = parser.parse_args()
    if args.trials < 1:
        parser.error('use at least one trial')
    print('N H trial b1 b2 b3 peak1 peak2 mass1 mass2 R1 R2 R4')
    for size in [512, 2048, 8192] + ([32768] if args.large else []):
        for h in (0., .8):
            for i in range(args.trials):
                matrix = sample_operator(size, [20270119, size, round(h*10), i], h)
                print(size, h, i, *(f'{x:.8f}' for x in diagnostics(matrix)), flush=True)
