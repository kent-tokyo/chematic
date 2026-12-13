"""Numerical comparisons shared by format validation scripts."""

import numpy as np


def close(a, b, tol):
    """Compare equal-shaped arrays with an absolute, inclusive tolerance."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and bool(np.all(np.abs(a - b) <= tol))
