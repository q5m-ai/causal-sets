"""Finite operators and radial control for the curvature and vacuum experiments.

Only links, source projections and quadrature are needed here. No frequency
scan, arithmetic spectrum hypothesis or spectral fit enters these routines.
"""

from math import pi, sqrt

import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import csr_matrix
from scipy.special import roots_legendre

from causal_forks import _before, _diamond


def reduce_blocks(n, blocks):
    """Skew link matrix from successive rows of predecessors in causal order."""
    if type(n) is not int or n < 1:
        raise ValueError('expected a positive number of events')
    ideals = []
    indices, offsets = [], [0]
    for rows in blocks:
        if rows.ndim != 2 or rows.dtype != bool or rows.shape[1] > n:
            raise ValueError('expected Boolean predecessor rows')
        for bits in np.packbits(rows, axis=1, bitorder='little'):
            past = int.from_bytes(bits, 'little')
            i = len(ideals)
            if past >> i or i >= n:
                raise ValueError('predecessor must occur strictly earlier')
            ideals.append(past | (1 << i))
            # The latest remaining predecessor is maximal. Its inclusive
            # ideal can overlap those of other parents; take the union.
            covered = 0
            while covered != past:
                parent = (past ^ covered).bit_length()-1
                indices.append(parent)
                covered |= ideals[parent]
                if covered | past != past:
                    raise ValueError('missing transitive relation')
            offsets.append(len(indices))
    if len(ideals) != n:
        raise ValueError('missing predecessor rows')
    links = csr_matrix((np.ones(len(indices)), indices, offsets), shape=(n, n))
    return (links-links.T)*(sqrt(pi/n)/3)


def link_operator(order):
    """Return the skew operator in the original indexing (order[i,j]: i before j)."""
    order = np.asarray(order)
    if order.ndim != 2 or order.shape[0] != order.shape[1] or order.dtype != bool:
        raise ValueError('expected a square Boolean order')
    n = len(order)
    # Predecessor counts strictly increase on every chain, even with ties
    # among incomparable events. Restore the caller's indexing afterwards.
    perm = np.argsort(order.sum(axis=0))
    blocks = (order.T[np.ix_(perm[i:i+128], perm)] for i in range(0, n, 128))
    inverse = np.argsort(perm)
    return reduce_blocks(n, blocks)[inverse, :][:, inverse]


def sample_operator(n, seed, expansion=0.):
    """Physical-volume control for the fixed seeds in notes/curvature-readout.md."""
    if type(n) is not int or n < 1 or not 0 <= expansion <= .8:
        raise ValueError('expected a positive size and expansion in [0,.8]')
    rng = np.random.default_rng(seed)
    if not expansion:
        points = _diamond(n, rng)
    else:
        # Keep the original rejection batch sizes: changing them changes
        # the held-out catalogues even when the distribution is identical.
        points = np.empty((n, 4))
        filled = 0
        while filled < n:
            proposals = _diamond(min(64*(n-filled), 65536), rng)
            t = (1+proposals[:, 0])/2
            probability = ((1-expansion)/(1-expansion*t))**4
            accepted = proposals[rng.random(len(t)) < probability][:n-filled]
            points[filled:filled+len(accepted)] = accepted
            filled += len(accepted)
    points = points[np.argsort(points[:, 0])]
    blocks = (_before(points[:i+128], points[i:i+128]).T for i in range(0, n, 128))
    return reduce_blocks(n, blocks)


def couplings(skew, depth):
    """Off-diagonals of the constant-source skew Lanczos compression."""
    if type(depth) is not int or depth < 1:
        raise ValueError('expected a positive Krylov depth')
    n = skew.shape[0]
    basis = np.empty((min(n, depth), n))
    basis[0].fill(1/sqrt(n))
    off = np.empty(len(basis)-1)
    for j in range(len(off)):
        residual = skew @ basis[j]
        span = basis[:j+1]
        for _ in range(2):  # full reorthogonalization
            residual -= (span @ residual) @ span
        off[j] = np.linalg.norm(residual)
        if off[j] <= 1e-13:
            return off[:j]
        basis[j+1] = residual/off[j]
    return off


def measure(edges):
    """Source mass, not multiplicity, of each compressed Hermitian mode."""
    diagonal = np.zeros(len(edges)+1)
    try:
        nodes, vecs = eigh_tridiagonal(diagonal, edges)
    except np.linalg.LinAlgError:
        # Some nearly split Krylov chains defeat STEMR. Retry the same
        # tridiagonal by QR, without dropping small couplings or modes.
        nodes, vecs = eigh_tridiagonal(diagonal, edges, lapack_driver='stev')
    return nodes, vecs[0]**2


def radial_measure(expansion, depth=64):
    """Weighted de Sitter control, retaining the source outside the projection."""
    if not 0 <= expansion <= .8 or type(depth) is not int or not 2 <= depth <= 256:
        raise ValueError('expected expansion in [0,.8] and depth in [2,256]')
    x, weights = roots_legendre(depth+24)
    degrees = np.arange(1, depth+1)
    basis = legvander(x, depth)[:, 1:]*np.sqrt(2*degrees+1)
    x = (1+x)/2
    quadrature = np.outer(weights, weights)/4
    w = 1/(1-(expansion/(2-expansion))**2*np.outer(x, x))
    g = sqrt(6)*(x[None, :]-x[:, None])*w**2
    scale = 1/sqrt(np.sum(quadrature*g*g))
    # Difference basis (p(y)-p(x))/sqrt(2), with measure w² dx dy.
    # Whiten by the symmetric Gram square root rather than dropping the
    # part of the source orthogonal to the range of the primitive.
    weighted = quadrature*w**2
    gram = basis.T @ (np.diag(weighted.sum(axis=0))-weighted) @ basis
    values, vectors = np.linalg.eigh(gram)
    root = (vectors*np.sqrt(values)) @ vectors.T
    projection = sqrt(2)*scale*basis.T @ (quadrature*w*g).sum(axis=0)
    source = np.linalg.solve(root, projection)
    lower = np.diag(pi/np.sqrt(4*(degrees[:-1]+1)**2-1), -1)
    modes, axes = np.linalg.eigh(1j*scale*root @ (lower-lower.T) @ root)
    return np.append(modes, 0.), np.append(abs(source @ axes)**2, 1-source @ source)
