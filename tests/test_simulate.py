"""Tests for lockkernel.simulate (new in 1.8.0): the Kuramoto model
integrated directly, against the exact Lorentzian result and against the
exact branch of this package."""
import math

import numpy as np
import pytest

from lockkernel import kernels, lineshapes, parametric
from lockkernel.simulate import (kuramoto_sweep, natural_frequencies,
                                 simulate_kuramoto)


def test_lorentzian_order_parameter_is_exact_formula():
    # Lorentzian of half width gamma = 1/2: K_c = 2 gamma = 1 and
    # R = sqrt(1 - K_c / K) for the infinite population
    line = lineshapes.lorentzian(1.0)
    assert abs(float(parametric.threshold(line, kernels.kuramoto())) - 1) \
        < 1e-12
    w = natural_frequencies(line, 2000)
    for k in (1.5, 3.0):
        r = simulate_kuramoto(w, k, 150.0, 0.05, seed=1)
        assert abs(r["r_mean"] - math.sqrt(1 - 1 / k)) < 0.01
    # below the threshold only finite-size scatter remains
    r = simulate_kuramoto(w, 0.5, 150.0, 0.05, seed=1)
    assert r["r_mean"] < 0.1


def test_gaussian_against_the_exact_branch():
    line = lineshapes.gaussian(1.0)
    kc = float(parametric.threshold(line, kernels.kuramoto()))
    sig = 1 / (2 * math.sqrt(2 * math.log(2)))
    assert abs(kc - math.sqrt(8 / math.pi) * sig) < 1e-12   # 2/(pi g(0))
    s = kuramoto_sweep(line, [1.5 * kc, 2.0 * kc], n=4000, t_max=150.0,
                       dt=0.05)
    for k, r in zip(s["coupling"], s["r_mean"]):
        exact = float(parametric.branch_at_coupling(
            line, kernels.kuramoto(), k)[1])
        assert abs(r - exact) < 0.01


def test_all_to_all_adjacency_is_the_mean_field():
    w = natural_frequencies(lineshapes.gaussian(1.0), 200)
    a = simulate_kuramoto(w, 2.0, 5.0, 0.01, seed=4)
    b = simulate_kuramoto(w, 2.0, 5.0, 0.01, seed=4,
                          adjacency=np.ones((200, 200)))
    assert np.max(np.abs(np.angle(np.exp(1j * (a["theta"] - b["theta"]))))) \
        < 1e-10
    sp = pytest.importorskip("scipy.sparse")
    c = simulate_kuramoto(w, 2.0, 5.0, 0.01, seed=4,
                          adjacency=sp.csr_matrix(np.ones((200, 200))))
    assert np.max(np.abs(np.angle(np.exp(1j * (a["theta"] - c["theta"]))))) \
        < 1e-10


def test_free_rotation_is_exact_and_rk4_is_fourth_order():
    w = natural_frequencies(lineshapes.lorentzian(1.0), 50)
    th0 = np.random.default_rng(2).uniform(0, 2 * np.pi, 50)
    r = simulate_kuramoto(w, 0.0, 10.0, 0.5, theta0=th0)
    want = np.mod(th0 + w * 10.0, 2 * np.pi)
    assert np.max(np.abs(np.angle(np.exp(1j * (r["theta"] - want))))) \
        < 1e-9
    # the error of the coupled run falls by about 2^4 per halving of dt
    ref = simulate_kuramoto(w, 2.0, 4.0, 0.0025, theta0=th0)["theta"]
    errs = []
    for dt in (0.08, 0.04, 0.02):
        th = simulate_kuramoto(w, 2.0, 4.0, dt, theta0=th0)["theta"]
        errs.append(np.max(np.abs(np.angle(np.exp(1j * (th - ref))))))
    ratios = [errs[0] / errs[1], errs[1] / errs[2]]
    assert all(12 < q < 20 for q in ratios), ratios


def test_sampling_and_refusals():
    line = lineshapes.gaussian(1.0)
    w = natural_frequencies(line, 1000)
    assert np.all(np.diff(w) > 0) and abs(np.median(w)) < 1e-12
    a = natural_frequencies(line, 100, "random", seed=7)
    b = natural_frequencies(line, 100, "random", seed=7)
    assert np.array_equal(a, b)
    with pytest.raises(ValueError):
        natural_frequencies(line, 1)
    with pytest.raises(ValueError):
        natural_frequencies(line, 10, "grid")
    with pytest.raises(ValueError):
        simulate_kuramoto(w, -1.0, 10.0, 0.1)
    with pytest.raises(ValueError):
        simulate_kuramoto(w, 1.0, 1.0, 2.0)
    with pytest.raises(ValueError):
        simulate_kuramoto(w, 1.0, 10.0, 0.1, adjacency=np.ones((3, 3)))
    with pytest.raises(ValueError):
        simulate_kuramoto(w, 1.0, 10.0, 0.1, theta0=np.zeros(3))
