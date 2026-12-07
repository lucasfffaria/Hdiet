# -*- coding: utf-8 -*-
"""
spectra_utils.py — helper functions for the FTIR pipeline.

Functions
---------
load_dpt(path)                  : read a Bruker OPUS .dpt export (wavenumber, transmittance)
to_common_grid(x, y, grid)      : linear interpolation on a common wavenumber grid
asls_baseline(y, lam, p, n)     : asymmetric least-squares baseline (Eilers & Boelens, 2005)
whittaker_smooth(y, lam)        : symmetric Whittaker smoother (used to locate negative bands)
band_area(grid, y, lo, hi)      : integrated absorbance within a window (trapezoid)
band_max(grid, y, lo, hi)       : maximum absorbance within a window and its position
snv(y)                          : standard normal variate
"""
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve


def load_dpt(path):
    d = np.loadtxt(path, delimiter=',')
    x, y = d[:, 0], d[:, 1]
    idx = np.argsort(x)
    return x[idx], y[idx]


def to_common_grid(x, y, grid):
    return np.interp(grid, x, y, left=np.nan, right=np.nan)


def _second_diff(n):
    D = sparse.diags([1, -2, 1], [0, -1, -2], shape=(n, n - 2))
    return D


def asls_baseline(y, lam=1e6, p=0.001, n_iter=30):
    """Asymmetric least squares baseline (Eilers & Boelens 2005).
    Points above the baseline receive weight p, below receive 1-p."""
    m = len(y)
    D = _second_diff(m)
    H = lam * (D @ D.T)
    w = np.ones(m)
    z = y.copy()
    for _ in range(n_iter):
        W = sparse.diags(w, 0)
        Z = W + H
        z_new = spsolve(Z.tocsc(), w * y)
        w_new = p * (y > z_new) + (1 - p) * (y < z_new)
        if np.allclose(w_new, w):
            z = z_new
            break
        w, z = w_new, z_new
    return z


def whittaker_smooth(y, lam=1e7):
    m = len(y)
    D = _second_diff(m)
    H = lam * (D @ D.T)
    Z = sparse.eye(m) + H
    return spsolve(Z.tocsc(), y)


def band_area(grid, y, lo, hi):
    msk = (grid >= lo) & (grid <= hi)
    return np.trapezoid(y[msk], grid[msk])


def band_max(grid, y, lo, hi):
    msk = (grid >= lo) & (grid <= hi)
    i = np.argmax(y[msk])
    return y[msk][i], grid[msk][i]


def snv(y):
    return (y - np.mean(y)) / np.std(y)
