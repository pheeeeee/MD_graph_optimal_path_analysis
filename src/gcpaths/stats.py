"""Null-distribution summaries and permutation p-values (report Eqs. 12-14)."""
from __future__ import annotations

from typing import Tuple

import numpy as np


def null_summary(obs: np.ndarray, null: np.ndarray, eps: float = 1e-12
                 ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compare observed values with a null distribution (report Eqs. 12-13).

    Parameters
    ----------
    obs
        Observed values, any shape.
    null
        Null values with one more leading axis of length M (the shuffles): ``null[m, ...]``. M must be >= 2.
    eps
        Values within ``eps`` count as equal in the p-values.

    Returns
    -------
    mean, sd, z, p_high, p_low
        ``mean`` and ``sd`` (ddof 1) over the shuffles; ``z = (obs - mean) / sd`` (NaN where sd == 0);
        ``p_high = (1 + #{m: null_m >= obs}) / (M + 1)``; ``p_low = (1 + #{m: null_m <= obs}) / (M + 1)``.
        Where ``obs`` is NaN, z and both p-values are NaN.
    """
    obs = np.asarray(obs, dtype=np.float64)
    null = np.asarray(null, dtype=np.float64)
    if null.ndim != obs.ndim + 1 or null.shape[1:] != obs.shape:
        raise ValueError(f"null must have shape (M, *obs.shape); got {null.shape} for obs {obs.shape}")
    M = null.shape[0]
    if M < 2:
        raise ValueError("need at least 2 null values")
    m = null.mean(axis=0)
    sd = null.std(axis=0, ddof=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = np.where(sd > 0, (obs - m) / sd, np.nan)
    p_high = (1 + (null >= obs - eps).sum(axis=0)) / (M + 1)
    p_low = (1 + (null <= obs + eps).sum(axis=0)) / (M + 1)
    missing = np.isnan(obs)
    if missing.any():
        z, p_high, p_low = (np.where(missing, np.nan, x) for x in (z, p_high, p_low))
    return m, sd, z, p_high, p_low


def length_summary(d_obs: np.ndarray, d_null: np.ndarray, atol: float
                   ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Compare observed shortest-path lengths with their shuffled values (report Eq. 14).

    ``d_null[m, ...]`` holds the lengths of shuffle m; infinite entries mark pairs without a path, which get NaN.
    Lengths within ``atol`` (the tie tolerance of the observed graph, :func:`gcpaths.paths.tie_tolerance`) count as
    equal.

    Returns
    -------
    mean, sd, median, z, p_shorter, p_longer
        ``p_shorter = (1 + #{m: d_m <= d_obs}) / (M + 1)``, ``p_longer = (1 + #{m: d_m >= d_obs}) / (M + 1)``.
    """
    d_obs = np.asarray(d_obs, dtype=np.float64)
    d_null = np.asarray(d_null, dtype=np.float64)
    if d_null.ndim != d_obs.ndim + 1 or d_null.shape[1:] != d_obs.shape:
        raise ValueError(f"d_null must have shape (M, *d_obs.shape); got {d_null.shape} for {d_obs.shape}")
    M = d_null.shape[0]
    if M < 2:
        raise ValueError("need at least 2 null values")
    if not (np.isfinite(atol) and atol >= 0):
        raise ValueError(f"atol must be a finite number >= 0, got {atol}")
    fin = np.isfinite(d_obs)
    with np.errstate(invalid="ignore"):
        m = np.where(fin, d_null.mean(axis=0), np.nan)
        sd = np.where(fin, d_null.std(axis=0, ddof=1), np.nan)
        med = np.where(fin, np.median(d_null, axis=0), np.nan)
        p_shorter = np.where(fin, (1 + (d_null <= d_obs + atol).sum(axis=0)) / (M + 1), np.nan)
        p_longer = np.where(fin, (1 + (d_null >= d_obs - atol).sum(axis=0)) / (M + 1), np.nan)
        z = np.where(fin & (sd > 0), (d_obs - m) / sd, np.nan)
    return m, sd, med, z, p_shorter, p_longer
