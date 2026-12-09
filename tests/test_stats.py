import numpy as np
import pytest

from gcpaths.stats import length_summary, null_summary


def test_null_summary_formulas():
    null = np.array([[1.0], [2.0], [3.0], [2.0]])
    m, sd, z, ph, pl = null_summary(np.array([2.0]), null)
    assert m[0] == 2.0 and sd[0] == pytest.approx(np.std([1, 2, 3, 2], ddof=1)) and z[0] == 0.0
    assert ph[0] == (1 + 3) / 5 and pl[0] == (1 + 3) / 5
    m, sd, z, ph, pl = null_summary(np.array([10.0]), null)
    assert ph[0] == 1 / 5 and pl[0] == 1.0                  # above every null value: smallest p_high
    m, sd, z, ph, pl = null_summary(np.array([2.0 - 1e-13]), null)
    assert ph[0] == (1 + 3) / 5                              # within eps counts as equal


def test_null_summary_zero_sd_and_nan():
    m, sd, z, ph, pl = null_summary(np.array([0.0, np.nan]), np.zeros((5, 2)))
    assert np.isnan(z[0]) and ph[0] == 1.0 and pl[0] == 1.0
    assert np.isnan(z[1]) and np.isnan(ph[1]) and np.isnan(pl[1])


def test_null_summary_shape_checks():
    with pytest.raises(ValueError):
        null_summary(np.zeros(3), np.zeros((5, 4)))
    with pytest.raises(ValueError):
        null_summary(np.zeros(3), np.zeros((1, 3)))


def test_length_summary():
    d_obs = np.array([[2.0, np.inf]])
    d_null = np.array([[[1.0, np.inf]], [[2.0, np.inf]], [[3.0, np.inf]]])
    m, sd, med, z, psh, plo = length_summary(d_obs, d_null, atol=1e-9)
    assert m[0, 0] == 2.0 and med[0, 0] == 2.0 and z[0, 0] == 0.0
    assert psh[0, 0] == (1 + 2) / 4 and plo[0, 0] == (1 + 2) / 4
    assert all(np.isnan(x[0, 1]) for x in (m, sd, med, z, psh, plo))
    _, _, _, _, psh, plo = length_summary(np.array([0.5]), np.array([[1.0], [2.0]]), atol=1e-9)
    assert psh[0] == 1 / 3 and plo[0] == 1.0
    _, _, _, _, psh, plo = length_summary(np.array([2.0]), np.array([[2.0 + 4e-9], [3.0]]), atol=5e-9)
    assert psh[0] == 2 / 3 and plo[0] == 1.0             # within atol counts as equal
    with pytest.raises(ValueError):
        length_summary(np.array([2.0]), np.array([[1.0], [3.0]]), atol=np.nan)
