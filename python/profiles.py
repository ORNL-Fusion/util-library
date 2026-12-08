"""Evaluate profile fits stored by the DIII-D profile database."""

import numpy as np


def evaluate_tanh_fit(coeffs, psi_n, param=None):
    """Evaluate the ``tanh`` branch of MATLAB ``evaluate_tanh_fit_update``.

    Coefficients are ordered as symmetry point, full width, height, offset,
    three inner polynomial terms, and two outer polynomial terms. Missing
    polynomial terms are zero. ``param`` requests zero inner derivative there.
    The returned values retain the units of the input profile coefficients.
    """
    coeffs = np.asarray(coeffs, dtype=float).reshape(-1)
    if not 5 <= coeffs.size <= 9 or coeffs[1] == 0:
        raise ValueError("tanh fit requires 5 to 9 coefficients and nonzero width")
    c = np.zeros(9)
    c[: coeffs.size] = coeffs
    x = np.asarray(psi_n, dtype=float)
    z = 2 * (c[0] - x) / c[1]
    if param is None:
        inner = 1 + c[4] * z + c[5] * z**2 + c[6] * z**3
    else:
        z0 = 2 * (c[0] - param) / c[1]
        slope = -(2 * c[4] * z0 + 3 * c[5] * z0**2 + 4 * c[6] * z0**3)
        inner = 1 + slope * z + c[4] * z**2 + c[5] * z**3 + c[6] * z**4
    outer = 1 + c[7] * z + c[8] * z**2
    # The two weighted exponentials join the core and SOL polynomial tails.
    result = 0.5 * (c[2] - c[3]) * (
        (inner * np.exp(z) - outer * np.exp(-z)) / (np.exp(z) + np.exp(-z))
    ) + 0.5 * (c[2] + c[3])
    return float(result) if x.ndim == 0 else result
