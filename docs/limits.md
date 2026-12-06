# Limits, and when it refuses

## When it refuses, and why

`lockkernel` raises an error instead of guessing when:

- measured data come without a `reference` of at least 8 characters
  saying where they come from;
- fewer than 6 points are given, or `chi` and `r` differ in length
  (three parameters with error bars need more);
- the couplings are not finite, positive and strictly increasing, or
  an order parameter is not finite and positive (points below the
  threshold, `R = 0`, carry no exponent information; drop them);
- `sigma_r` is not finite and positive, or not on the same grid as `r`;
- the fit does not converge, or its covariance is singular (the data
  cannot pin down the three parameters separately);
- the fitted exponent runs into the limits of the search, 0.05 or 20
  (new in 1.3.0; the data are not a power law of this kind, for
  example because `R` hardly changes, as at a jump);
- `sigma_chi` is given without `sigma_r`, is negative, or is larger
  than a quarter of `chi - chi_c` at some point (new in 1.3.0);
- `with_calibration` gets a negative uncertainty (since 1.7.0 also a
  negative or non-finite `chi_offset`), or a fit that already includes
  one;
- the fitted threshold is indistinguishable from the smallest
  coupling: the data do not reach the onset;
- the fitted points span less than `min_decade` decades of `eps`
  (default one): exponent and amplitude cannot be told apart on so
  short a range;
- a fitted `beta` is consistent with 1/2 (only the class `s >= 3` is
  identified), clearly below 1/2 (no kernel gives that; the fit has
  probably left the near-threshold range), or not positive. Since 1.7.0
  `center_order` moves the value 1/2 to `1/n` for another line top;
- a planned measurement has fewer than 3 points (6 with the threshold
  fitted, as `fit_branch` needs), a number of points that is not a
  whole number, a non-positive or reversed range, a non-positive
  scatter or `beta`, a non-positive target, or would need more than
  10^7 points;
- `extract_beta` meets a point with `eps <= 0`: the branch is at or
  below the threshold there, because it bends back (a first-order
  onset, example 8) or is flat (`R` jumps at the threshold), and there
  is no exponent to measure;
- `amplitude_curvature` is asked for a line with `p''(0) >= 0` (a flat
  top or a dip at the center; since 1.6.0 also a `p''(0)` that is zero
  to the working precision) or a kernel with tail `s <= 3`, and
  `second_moment` for a kernel with tail `s <= 3` (it diverges);
- `fold_interval` finds a fold on a line with compact support (`box`),
  which it cannot refine, or cannot bracket a turning point on its
  grid, or (new in 1.6.0) gets an `n` that is not a whole number of at
  least 3, or a `lo` and `hi` that are not finite with `lo < hi`;
- `power_tail(s)` or `predicted_beta(s)` is asked for `s <= 1` (the
  kernel mass would be infinite), or `heterogeneous` for `gamma <= 2`,
  a non-positive `eta` or `k_min`, or a resulting tail `s <= 1`;
- (new in 1.7.0) `predicted_beta` or `kernel_tail_from_beta` gets a
  `center_order` that is not a positive number; `predicted_beta` is
  asked for a kernel without a tail on a flat-topped line
  (`center_order=math.inf`), where the order parameter jumps; or
  `kernel_tail_from_beta` on a flat top gets a `beta` consistent with 0;
- a line shape is given a width that is not finite and positive;
- `tail_integral` is asked for `s` outside `1 < s < 3`, where it
  diverges;
- (new in 1.4.0) `G_of_Omega`, `H_of_Omega`, `branch_point` or
  `local_exponent` get a negative or non-finite `Omega` (1.3.0 returned
  twice the right `G` for a negative one); a `LineShape` is built with a
  scale that is not finite and positive; `voigt` gets a width that is
  not finite and positive;
- (new in 1.4.0) `branch_at_coupling` gets a coupling at or below the
  threshold, or `branch_at_eps` an `eps <= 0`; either meets a branch
  that bends back or is flat (a first-order or jump onset; see
  `fold_interval`) or does not converge;
- (new in 1.4.0) `local_exponent` or `eps_window` gets a line with
  compact support (it is not differentiable), or a point where the
  branch does not rise; `eps_window` finds the local exponent outside
  the band already at the start of its search, or gets `rel_tol`
  outside `(0, 1)`;
- (new in 1.5.0) `branch_table` gets a line with compact support, a
  range that is not `0 < eps_min < eps_max`, a `rel_tol` outside
  `(0, 1e-3]` or a `step` outside `(0, 2]` decades, meets a branch that
  folds or is flat, or cannot reach `rel_tol` after halving an interval
  30 times; a `BranchTable` is asked for `R` outside its range (it does
  not extrapolate);
- (new in 1.5.0) `fit_exact_branch` gets fewer than 5 points, couplings
  or order parameters that fail the checks of `fit_branch`, couplings
  that span a larger ratio than the table can hold, a best fit at the
  edge of the table's range (build the table wider), a fit that does not
  converge, or a table whose `max_error` is more than 1 % of the
  smallest relative error of `R` (of the rms misfit without `sigma_r`),
  where the table could bias the fit. Since 1.6.0 it also refuses
  `sigma_chi` given without `sigma_r`, negative, or larger than a
  quarter of `chi - chi_c` at some point, as `fit_branch` does;
- (new in 1.5.0) `full_exact` gets detunings that are not a non-empty
  one-dimensional list of finite numbers, or a non-finite `chiN` or
  time;
- `amplitude_general` is asked for a kernel without a tail in
  `1 < s < 3`, or (new in 1.3.0) its default tail amplitude `C`, read
  off the kernel at `|u| = 10^6`, differs by more than a relative 1e-6
  from the value at `10^9` (pass `C` yourself then; since 1.7.0 this
  applies only to a kernel without `tail_amplitude`, since the shipped
  kernels with a tail all carry it), or (new in 1.6.0)
  is asked for a line with `I_s <= 0`, such as two peaks four widths
  apart, where the branch leaves the threshold backwards;
- `class_exact` gets class populations that are not whole numbers;
- (new in 1.7.0) `class_table` gets class counts that are not whole
  numbers of at least 1, region edges that are not finite and positive,
  or (without free classes) a `delta_max` not beyond `core_edge`;
  `build_system` an emitter number that is not finite and positive, a
  non-finite `chiN` or a `free_factor` that is not finite and positive;
  `symmetric_exact` an `N` that is not a whole number of at least 1, or
  a non-finite `chiN` or time;
- a line shape without a floating-point distribution (a `LineShape`
  you build yourself without `frozen`; `voigt` has one since 1.6.0 and
  `bimodal_gaussian` since 1.7.0) is asked for `cdf`, `ppf` or a class
  table;
- the solver of the differential equations fails in `evolve` or
  `evolve_meanfield`.

## Limits

- `simulate_kuramoto` (since 1.8.0) uses a fixed step: keep `K dt`
  small (0.1 in the tests). Its result carries the finite-size scatter
  of N oscillators, about `1/sqrt(N)` below the threshold and smaller
  above it, and near the threshold the approach to the steady state
  slows down, so a run must be long compared with `1/(K_c eps)`. It
  simulates the Kuramoto (sine) coupling only; other kernels of the
  theory half are self-consistency conditions without a built-in
  dynamics here (the spin kernel has `lockkernel.cumulant`). The theory
  half does not test whether a stationary state is stable: on the
  two-peaked line of example 8 with the Kuramoto kernel, our runs of
  20000 oscillators from random phases at `chiN = 6` and 8, below
  the stationary threshold 11.79, synchronized onto the upper branch
  (R = 0.9077 and 0.9554, the exact upper branch to four digits), so
  the incoherent state `R = 0`, a stationary solution there, was not
  stable.
- The power law `R ~ eps^beta` is the leading behavior near the
  onset. Data taken far above it bend away and bias `beta`. The
  one-decade rule and the residuals guard the fit, not your choice of
  range.
- The fit's error bars are the standard asymptotic ones; they are
  right when the power law holds and the noise estimate is right.
- `extract_beta` converges slowly near `s = 3`, where the exponent
  carries logarithmic corrections.
- The rule `beta = 1/2` for `s >= 3` (and `predicted_beta`,
  `kernel_tail_from_beta`, `amplitude_curvature`) assumes a line with a
  rounded top, `p''(0) < 0`. On a line that is flat at the center, as
  `box` is, a tail gives `beta = 1/(s-1)` for every `s > 1`, and a
  kernel without a tail gives a jump. Since 1.7.0 `predicted_beta` and
  `kernel_tail_from_beta` take the shape of the top as `center_order`
  (example 16), but the package does not find it from the line: you give
  it. `amplitude_curvature` still covers only the rounded top; there is
  no amplitude for `beta = 1/n` with `n` other than 2. A line whose top
  is not a single power of `|delta|` (a top that is rounded only very
  slightly) has a crossover that the rule does not describe.
- `plan_fit` gives the asymptotic error bars, exact to first order in
  the noise. They were checked against simulated fits at 1 % scatter;
  at much larger scatter the real fit can do worse.
- In the undamped spin model the truncated cumulant equations become
  unstable at long times; check `physicality` / `valid_window` before
  trusting a long run. The time-averaged kernel is an assumption,
  checked against the full dynamics (the mean-field tests above), not
  a theorem.
- `c_coefficient` and `amplitude` are good to about 60 significant
  digits at most, however high `mp.dps` is set (20 before 1.7.0): the
  first 1e-20 line widths next to the center are added in closed form to
  leading order, which leaves out a piece of relative size about 1e-60.
- `fold_interval` finds a fold only if its grid shows it: structure
  below `Omega = 10^lo` or narrower than the grid spacing is missed, and
  with several folds only the first and last turning points are used.
  It needs a differentiable line. It costs `n` plus about 40
  high-precision integrals (about 17 s at the default `n = 400` on the
  two-peaked line).
- `fit_branch` propagates coupling errors `sigma_chi` to first order.
  The tests check this at a tenth of `chi - chi_c`, and hand checks
  with 1000 seeded fits held to within 6 % up to three tenths. It is
  refused above a quarter.
- `with_calibration` treats calibration as one scale factor for all
  couplings, one for all `R` and (since 1.7.0) one offset for all
  couplings, each to first order and independent of the others. A
  calibration error that differs from point to point is not a
  calibration: give it as `sigma_chi` or `sigma_r`. An offset in `R` (a
  background) is not covered: it changes the shape of `R(eps)`. Before
  1.7.0 this section said that a coupling offset changes the exponent; it
  does not (example 18). `fit_exact_branch` has no offset parameter: there
  the threshold is fixed by the model, so an offset of the couplings
  changes the fit.
- For a kernel you build yourself, without `tail_amplitude`, the default
  tail amplitude of `amplitude_general` is still read off the kernel at
  `|u| = 10^6` (for `power_tail(s)` this was low by a relative
  `10^(-6 s)`, which the power `1/(s-1)` multiplies: 2.5e-6 in `A` for
  `s = 1.1`). Give the kernel a `tail_amplitude`, or pass `C`. The
  shipped kernels with a tail carry the exact value since 1.7.0, except
  a coupling average whose two tails are equal, `(gamma-2)/eta = s0`,
  which falls like `log|u| |u|^-s` and has no single `C`.
- Each mpmath density value of `voigt` takes extra digits far out in
  the tail, which makes integrals over a Voigt line several times
  slower than over a Gaussian one. Its floating-point distribution
  (since 1.6.0) costs one numerical integral per value of `sf` or `cdf`
  (about 0.1 ms) and a few dozen per value of `ppf`, so a class table
  with 800 core classes takes about a second, where the SciPy
  distributions of the other lines take milliseconds. Its tail
  probabilities are good to about 1e-13 (relative); `cdf` close to 1 is
  `1 - sf`, which has only absolute precision there, as with SciPy's
  own distributions. The same holds for the distribution of
  `bimodal_gaussian` (since 1.7.0), which is as good as SciPy's normal
  tail (1e-13 relative out to 37 widths) and fast.
- `branch_at_coupling` and `branch_at_eps` assume a continuous onset,
  where `eps` rises with `Omega`; on a folded branch they refuse when
  they meet `eps <= 0`, but where a branch folds above the threshold (an
  S shape) they return one of the solutions. Check with
  `fold_interval` first if the line has several peaks.
- `local_exponent` and `eps_window` need a differentiable line, and
  `eps_window` assumes the local exponent leaves the band once and
  for all as `eps` grows (true for the closed forms tested). It follows
  the branch in half decades of `Omega`, so a band left and re-entered
  within half a decade is not seen.
- `branch_table` checks its interpolant at one point inside each
  interval, where the error of a cubic Hermite interpolant is largest,
  and assumes the error elsewhere in the interval is not much larger
  (the tests allow twice `rel_tol` against closed forms and find about
  once). It needs a differentiable line and a continuous onset over the
  whole range. Its cost grows as `rel_tol` shrinks, roughly as
  `rel_tol^(-1/4)` nodes, each a few high-precision integrals.
- `fit_exact_branch` fits only the coupling scale (and, if asked, the
  `R` scale): the shape of the line and the kernel are fixed by the
  table, so a rejected model can be wrong in either. Its error bars are
  the asymptotic ones, checked against seeded fits at 1 % noise. Since
  1.6.0 it takes coupling errors (`sigma_chi`), propagated to first
  order as in `fit_branch`: the tests check this at a tenth of
  `chi - chi_c`, and it is refused above a quarter. Build the table over
  a wider range of `eps` than the data cover, since a best fit at its
  edge is refused.
- Up to 1.6.0, far above the line width, `G(Omega)` lost digits (3e-10
  at `Omega = 1e12` line widths and 2.3 % at `1e15`, at 15 digits). Since
  1.7.0 it keeps the working precision there; the tests check it out to
  `Omega = 1e30` on Lorentzian and Gaussian lines.
- In the mean-field dynamics of a two-peaked line (example 19) the tests
  check where the synchronized state settles, started with every spin in
  phase. They do not check the unsynchronized side of the hysteresis
  loop, or where the dynamics goes below the lower turning point: at
  `chiN = 3` the run of example 19 has not settled after 600 time units
  (over the second half `R` averages 0.35, with a standard deviation of
  0.18), and the package says nothing about it.
- `amplitude_curvature` takes `p''(0)` from mpmath's numerical
  derivative, and since 1.6.0 treats a value below `2^(20 - prec)
  p(0)/scale^2` in size as zero (about 1e-10 of `p(0)/scale^2` at 15
  digits). A line whose curvature is truly that small is refused; for
  one just above it the amplitude is huge and holds only extremely
  close to the threshold. The size is judged against the line's
  nominal `scale`, so a custom `LineShape` should give a `scale` close
  to its real width.
- `build_system`'s docstring refers to a convergence check in
  `scripts/vlasov_check.py`; since 1.6.0 it says that the script
  belongs to the research repository. It is not part of this package.
