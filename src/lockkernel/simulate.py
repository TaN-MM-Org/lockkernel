"""Simulate the oscillators themselves: the Kuramoto model (new in 1.8.0).

The theory half of this package solves the self consistency exactly. This
module integrates the equations of motion of N phase oscillators, so the
theory can be checked against the dynamics and so measured onsets can be
compared with a finite population:

    d theta_i / dt = omega_i + (K / N) sum_j A_ij sin(theta_j - theta_i),

with natural frequencies omega_i drawn from a `LineShape`, coupling K and,
by default, all-to-all coupling (A_ij = 1), where the sum is
K R sin(psi - theta_i) with the order parameter R e^(i psi) =
(1/N) sum_j e^(i theta_j). This is the model whose stationary self
consistency is the `kuramoto()` kernel W(u) = sqrt(1 - u^2) with
chiN = K (Y. Kuramoto, Chemical Oscillations, Waves, and Turbulence,
Springer (1984); S. H. Strogatz, Physica D 143, 1 (2000)), so
`threshold(line, kuramoto())` is K_c = 2 / (pi g(0)) and
`branch_at_coupling` gives the order parameter of an infinite population.

Integrator: the "Lawson" exponential fourth-order Runge-Kutta method. The
free rotation omega_i t is taken exactly and the slow phases
phi_i = theta_i - omega_i t are stepped by classical RK4, so oscillators far
in the tails of a line (a Lorentzian line has some with omega_i dt >> 1) do
not limit the step; the step is set by the coupling, dt << 1 / K. The
all-to-all sum costs O(N) per stage through the order parameter; an
adjacency matrix costs O(N^2) (or the number of links, for a SciPy sparse
matrix).

Frequencies: "quantiles" (default) puts omega_i at the quantiles
(i - 1/2) / N of the line, the usual deterministic sampling that removes
the sample-to-sample scatter of the frequencies; "random" draws them with
a seeded generator. Initial phases are uniform on [0, 2 pi) from the same
seed (or given).

The tests compare the simulated steady order parameter with the exact
Lorentzian result R = sqrt(1 - K_c / K), K_c = 2 gamma, and with the exact
branch of this package for a Gaussian line, within the finite-size scatter.
"""
from __future__ import annotations

import math

import numpy as np

__all__ = ["natural_frequencies", "simulate_kuramoto", "kuramoto_sweep"]


def natural_frequencies(line, n: int, sampling: str = "quantiles",
                        seed=0) -> np.ndarray:
    """N natural frequencies from a line shape with a float distribution
    (`line.ppf`): at the quantiles (i - 1/2)/N, or random with `seed`."""
    n = _whole(n, "n", 2)
    if sampling == "quantiles":
        q = (np.arange(n) + 0.5) / n
        w = np.asarray(line.ppf(q), dtype=float)
    elif sampling == "random":
        rng = np.random.default_rng(seed)
        w = np.asarray(line.ppf(rng.random(n)), dtype=float)
    else:
        raise ValueError("sampling must be 'quantiles' or 'random'")
    if not np.all(np.isfinite(w)):
        raise ValueError("the line gave non-finite frequencies")
    return w


def _whole(v, name, least):
    if isinstance(v, bool) or not float(v).is_integer() or v < least:
        raise ValueError(f"{name} must be a whole number >= {least}")
    return int(v)


def simulate_kuramoto(omega, coupling: float, t_max: float, dt: float, *,
                      theta0=None, seed=0, adjacency=None,
                      t_average: float | None = None,
                      record_every: int = 1) -> dict:
    """Integrate the Kuramoto model (module docstring).

    omega : natural frequencies (rad per unit time), shape (N,); see
        `natural_frequencies`.
    coupling : K >= 0.
    t_max, dt : length of the run and the step (dt << 1/K; the result
        reports K dt).
    theta0 : initial phases (default uniform from `seed`).
    adjacency : optional (N, N) matrix A (NumPy or SciPy sparse); the
        coupling is then (K/N) sum_j A_ij sin(theta_j - theta_i).
    t_average : average R over the last t_average of the run (default
        the second half).
    record_every : keep every this many steps of R(t).

    Returns a dict: t, r (R at the recorded times), r_mean and r_std
    (mean and standard deviation of R over the averaging window),
    theta (final phases), k_dt.
    """
    w = np.asarray(omega, dtype=float).ravel()
    n = w.size
    if n < 2 or not np.all(np.isfinite(w)):
        raise ValueError("omega must be at least 2 finite frequencies")
    k = float(coupling)
    if not (math.isfinite(k) and k >= 0):
        raise ValueError("coupling must be finite and >= 0")
    t_max, dt = float(t_max), float(dt)
    if not (math.isfinite(t_max) and math.isfinite(dt) and 0 < dt < t_max):
        raise ValueError("need 0 < dt < t_max")
    steps = int(round(t_max / dt))
    every = _whole(record_every, "record_every", 1)
    if theta0 is None:
        th0 = np.random.default_rng(seed).uniform(0, 2 * np.pi, n)
    else:
        th0 = np.asarray(theta0, dtype=float).ravel()
        if th0.shape != (n,) or not np.all(np.isfinite(th0)):
            raise ValueError("theta0 must be N finite phases")
    adj = None
    if adjacency is not None:
        adj = adjacency
        if getattr(adj, "shape", None) != (n, n):
            raise ValueError("adjacency must be an (N, N) matrix")
    ta = 0.5 * t_max if t_average is None else float(t_average)
    if not 0 < ta <= t_max:
        raise ValueError("t_average must lie in (0, t_max]")

    def force(theta):
        z = np.exp(1j * theta)
        if adj is None:
            zbar = np.mean(z)
            return k * np.imag(zbar * np.conj(z))
        s = adj @ z
        s = np.asarray(s).ravel()
        return (k / n) * np.imag(s * np.conj(z))

    phi = th0.copy()                     # phi = theta - omega t
    t = 0.0
    rec_t, rec_r = [0.0], [float(abs(np.mean(np.exp(1j * th0))))]
    avg = []
    start = steps - int(round(ta / dt))
    for i in range(steps):
        k1 = force(phi + w * t)
        k2 = force(phi + 0.5 * dt * k1 + w * (t + 0.5 * dt))
        k3 = force(phi + 0.5 * dt * k2 + w * (t + 0.5 * dt))
        k4 = force(phi + dt * k3 + w * (t + dt))
        phi = phi + dt / 6.0 * (k1 + 2 * k2 + 2 * k3 + k4)
        t = (i + 1) * dt
        theta = phi + w * t
        r = float(abs(np.mean(np.exp(1j * theta))))
        if i >= start:
            avg.append(r)
        if (i + 1) % every == 0:
            rec_t.append(t)
            rec_r.append(r)
    avg = np.asarray(avg)
    return {"t": np.asarray(rec_t), "r": np.asarray(rec_r),
            "r_mean": float(avg.mean()), "r_std": float(avg.std()),
            "theta": np.mod(phi + w * t, 2 * np.pi), "k_dt": k * dt}


def kuramoto_sweep(line, couplings, n: int, t_max: float, dt: float, *,
                   sampling: str = "quantiles", seed=0,
                   t_average: float | None = None) -> dict:
    """The steady order parameter of N oscillators from `line` at each
    coupling, each run from the same frequencies and initial phases.

    Returns a dict: coupling, r_mean, r_std (arrays), omega."""
    w = natural_frequencies(line, n, sampling, seed)
    ks = np.asarray(couplings, dtype=float).ravel()
    th0 = np.random.default_rng(seed).uniform(0, 2 * np.pi, w.size)
    out_m, out_s = [], []
    for k in ks:
        r = simulate_kuramoto(w, k, t_max, dt, theta0=th0,
                              t_average=t_average, record_every=10 ** 9)
        out_m.append(r["r_mean"])
        out_s.append(r["r_std"])
    return {"coupling": ks, "r_mean": np.asarray(out_m),
            "r_std": np.asarray(out_s), "omega": w}
