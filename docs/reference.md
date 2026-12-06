# What is in the package

The top level imports the `measured` names below and the submodules
`lineshapes`, `kernels`, `parametric` and `measured`. Import
`lockkernel.cumulant`, `lockkernel.ensemble`, `lockkernel.exact` and
`lockkernel.simulate` directly.

**Line shapes and kernels** (`lockkernel.lineshapes`, `lockkernel.kernels`)

- `LineShape`: a symmetric density with its value at the center
  (`p0()`), and, where available, a floating-point `cdf` and `ppf`.
  Makers: `lorentzian`, `gaussian`, `student_t`, `box`,
  `bimodal_gaussian` and (new in 1.4.0) `voigt(fwhm_gauss,
  fwhm_lorentz)`; `LINESHAPES` maps names to them. Every maker gives a
  floating-point distribution (`frozen`); `bimodal_gaussian` has one
  since 1.7.0.
- `VoigtDistribution(sigma, gamma)` (new in 1.6.0, example 14): the
  floating-point distribution of a Voigt line (`pdf`, `cdf`, `sf`,
  `ppf`), with `sigma` the standard deviation of the Gaussian part and
  `gamma` the half width of the Lorentzian part. `voigt(...).frozen` is
  one.
- `BimodalDistribution(a, width)` (new in 1.7.0, example 19): the same
  for two normal distributions of standard deviation `width` at `+a` and
  `-a`. `bimodal_gaussian(sep, width).frozen` is one, with `a = |sep|/2`.
- `Kernel`: an even kernel with `W(0) = 1`, its tail exponent, its
  support, `mass()` and `second_moment()` (the integral of
  `u^2 W(u)`, finite only for compact support, fast decay or `s > 3`).
  New in 1.4.0: `breaks`, points where `W` has a kink, which the
  integrals use as break points (empty for the shipped kernels). New in
  1.7.0 (example 17): `tail_amplitude`, a function that returns the exact
  `C` in `W ~ C |u|^-s` at the current precision, or `None` when it is
  not known. Makers: `conservative`, `kuramoto`,
  `power_tail(s)`, `gaussian_kernel`; `KERNELS` maps names to them.
- `heterogeneous(base, degree_exponent, eta=1, k_min=1)`: the kernel
  averaged over a power-law spread of coupling strengths (example 6).
  Since 1.4.0 any base kernel is reduced to one average over the base
  kernel, `a X^-a integral_0^X x^(a-1) W(x) dx` with `a = (gamma-2)/eta`
  and `X = |v|/k_min^eta`, which stays accurate far out in the tail.
  Since 1.7.0 the averaged kernel carries its exact tail amplitude.
- `predicted_beta(s, center_order=2)`: the exponent the rule gives for
  tail `s` (`None` meaning no algebraic tail). `center_order` (new in
  1.7.0, example 16) is the power `n` in `p(0) - p(delta) ~ |delta|^n`
  at the line's center: 2 for a rounded top, 4 for two Gaussian peaks
  exactly two widths apart, `math.inf` for a flat top.

**The exact solution** (`lockkernel.parametric`, mpmath precision)

- `G_of_Omega`, `H_of_Omega`: the two integrals the solution is built
  on: `G(Omega) = integral p(Omega u) W(u) du` and
  `H = Omega G`, so that `chiN = 1/G` and `R = H`.
- `threshold`, `branch_point`, `sweep`, `extract_beta`: the
  threshold, one point `(chiN, R, eps)` of the branch, the branch at
  `Omega = 10^e` for a list of `e`, and the local exponents along it.
  `eps` is computed from `G(0) - G(Omega)` directly, so it keeps the
  working precision however small it is.
- `c_coefficient`, `amplitude`: for the conservative kernel, the
  number `c` whose sign sets the order of the onset, and the amplitude
  `A = pi p(0)^2 / c`.
- `tail_integral`, `amplitude_general`: the amplitude for a kernel
  with tail exponent `1 < s < 3` (since 1.5.0 also on a line with
  compact support, such as `box`).
- `amplitude_curvature`: the amplitude when `beta = 1/2` (no tail,
  or a tail `s > 3`, on a line with a rounded top; example 7).
- `fold_interval`: samples the branch and, if it folds back, returns
  the coupling range of the hysteresis, the turning points and the
  jump in `R` (`None` if the branch does not fold; example 8).
- New in 1.4.0 (example 12): `branch_at_coupling(line, kernel, chiN)`
  and `branch_at_eps(line, kernel, eps)`: the branch point
  `(chiN, R, eps, Omega)` at a given coupling or reduced coupling;
  `local_exponent(line, kernel, Omega)`: `eps` and the exact local
  slope `d log R / d log eps`; `eps_window(line, kernel, rel_tol=0.01)`:
  the largest `eps` (and its `Omega`) up to which that slope stays
  within `rel_tol` of `beta`.
- New in 1.5.0 (tutorial 3): `branch_table(line, kernel, eps_min,
  eps_max, rel_tol=1e-5)`: the exact branch `R(eps)` from `eps_min` to
  `eps_max` as a checked table (a `BranchTable`), evaluated in ordinary
  floating point with `R(eps)` and `log_R_and_slope(eps)`. Between nodes
  it is a cubic Hermite interpolant of `log R` in `log eps`, built from
  the exact values and exact local exponents. Each interval is checked
  against an exact branch point at its middle and halved until they
  differ by at most `rel_tol` in `log R`; `max_error` reports the
  largest difference found.

**Fitting measured data** (`lockkernel.measured`, also at the top level)

- `fit_branch(chi, r, reference, sigma_r=None, min_decade=1.0,
  sigma_chi=None)`: returns a `BranchFit` with `chi_c`, `beta`,
  `amplitude`, their errors, `n_points`, `eps_range`,
  `residual_rms_log` (the root-mean-square misfit in `log R`) and
  `reference`. Since 1.3.0 it also has `dof`, `chi2` and `p_value`
  (the last two `None` without `sigma_r`; example 10),
  `sigma_chi_used` and `calibration_rel`. `sigma_chi` gives the errors
  of the couplings (example 11).
- `with_calibration(fit, chi_scale_rel=0, r_scale_rel=0, chi_offset=0)`:
  the same fit with the relative uncertainties of an overall coupling
  scale and an overall `R` scale added to the error bars of `chi_c` and
  `A` (example 11). New in 1.7.0 (example 18): `chi_offset`, the
  absolute uncertainty of an offset common to all couplings, recorded in
  the new `BranchFit.calibration_offset`.
- New in 1.5.0 (tutorial 3): `fit_exact_branch(chi, r, reference,
  table, sigma_r=None, fit_r_scale=False, sigma_chi=None)`: fits the
  exact branch of a model (a `BranchTable`) to measured points over
  their whole range. The free parameter is the coupling scale `k`
  (`chiN = k chi`), and with `fit_r_scale=True` also an `R` scale `q`.
  It returns an `ExactBranchFit` with `chi_scale`, `r_scale`, the
  threshold `chi_c` in the recorded units, their errors, `chi2`, `dof`
  and `p_value` (the last two `None` without `sigma_r`), `eps_range`,
  `residual_rms_log` and `table_error`. New in 1.6.0 (example 13):
  `sigma_chi`, the errors of the couplings, and `sigma_chi_used`.
- `kernel_tail_from_beta(beta, sigma_beta=0, n_sigma=2,
  center_order=2)`: the tail exponent `s` and its error.
  `center_order` (new in 1.7.0, example 16) as in `predicted_beta`.
- `beta_relative_sigma(n_points, decades, sigma_log)`,
  `points_for_beta(target_sigma_beta, decades, sigma_log)`: the
  error bar of `beta` for a planned measurement with the threshold
  known, and the number of points for a target error bar.
- `plan_fit(n_points, eps_min, eps_max, beta, sigma_log,
  fit_threshold=True)`, `points_for_fit(target_sigma_beta, eps_min,
  eps_max, beta, sigma_log)`: the same for the fit `fit_branch`
  actually does, with the threshold fitted: `plan_fit` returns a
  `FitPlan` with `sigma_beta`, `sigma_chi_c_rel` and
  `sigma_amplitude_rel` (example 5).

**Kuramoto oscillators** (`lockkernel.simulate`, new in 1.8.0)

- `natural_frequencies(line, n, sampling="quantiles", seed=0)`: n
  natural frequencies from a line, at its quantiles `(i - 1/2)/n` or
  drawn at random.
- `simulate_kuramoto(omega, coupling, t_max, dt, theta0=None, seed=0,
  adjacency=None, t_average=None, record_every=1)`: integrates
  `d theta_i/dt = omega_i + (K/N) sum_j A_ij sin(theta_j - theta_i)`
  (all-to-all by default, or with an adjacency matrix, dense or SciPy
  sparse) by the Lawson fourth-order Runge-Kutta method, with the free
  rotation `omega_i t` taken exactly. Returns `R(t)`, the mean and
  spread of `R` over the averaging window, the final phases and
  `K dt`. This is the dynamics whose stationary self-consistency is
  the `kuramoto()` kernel with `chiN = K`.
- `kuramoto_sweep(line, couplings, n, t_max, dt)`: the steady `R` at
  each coupling from the same frequencies and starting phases
  (example 20).

**Quantum spin dynamics** (`lockkernel.cumulant`, `lockkernel.ensemble`,
`lockkernel.exact`)

- `System`, `State`, `coherent_state_x`, `evolve`: groups ("classes")
  of emitters with equal detuning, the cumulant state, the start with
  all spins along +x, and the time evolution. Emitters detuned far
  outside the locking range can be kept as free spins that precess
  exactly without being integrated, so the line's tails are not cut.
- `evolve_meanfield`: the same with all correlations dropped.
- `coherence` (the order parameter `R`), `wineland_xi2`,
  `collective_moments`: what is read from a state;
  `physicality` and `valid_window` flag when the truncated state stops
  being physical.
- `class_table`, `build_system`: turn a line shape into a finite
  set of detuning classes that keeps the whole population. Since 1.7.0
  they check their inputs (see the refusals below).
- `symmetric_exact` (all detunings equal, any number of emitters),
  `full_exact` (full quantum problem, up to about twelve emitters; since
  1.5.0 it builds sparse operators, and 10 emitters take about 10 s
  instead of about 130 s) and
  `class_exact` (emitters grouped by detuning, a few tens): exact
  references. `class_exact` is tested against `full_exact` since 1.3.0.

Each function's docstring (`help(lockkernel.fit_branch)`, for example)
gives its inputs and conventions.
