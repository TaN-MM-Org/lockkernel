# How the results are checked

268 automated tests run on every push and pull request, on Python 3.9
to 3.14, and once more on Python 3.10 with the oldest NumPy (1.22.0),
SciPy (1.8.0) and mpmath (1.2.1) the package allows. The numerical
checks compare the package with something independent of it: a closed
form, an exact identity, a second calculation done a different way,
exact diagonalisation, or seeded simulation. The rest check that the
refusals fire, plus checks of the version number, that importing the
package does not import matplotlib, and that the installed metadata
lists both license files. The main checks:

**The Kuramoto simulator (new in 1.8.0)**
- For a Lorentzian line (K_c = 1 exactly) 2000 simulated oscillators
  give `R` within 0.01 of `sqrt(1 - 1/K)` at K = 1.5 and 3, and below
  0.1 at K = 0.5; for a Gaussian line, whose threshold is checked
  against `2/(pi g(0)) = sqrt(8/pi) sigma` (1e-12), 4000 oscillators
  give `R` within 0.01 of the exact branch at 1.5 and 2 K_c.
- An all-to-all adjacency matrix (dense and SciPy sparse) gives the
  phases of the mean-field sum (1e-10); with no coupling the phases
  rotate exactly (1e-9); halving the step divides the error of a
  coupled run by 12 to 20 (fourth order).


**The exact solution** (30 digits unless stated)

- Kernel masses: `pi` (conservative) and `pi/2` (Kuramoto) to 1e-25;
  `power_tail(s)` for `s` = 1.5, 2, 3, 4 against
  `2 (pi/s) / sin(pi/s)` to 1e-14.
- The Kuramoto threshold is twice the conservative one to 1e-25, on
  three lines.
- Conservative kernel, Lorentzian line: the branch matches
  `chiN = a + Omega`, `R = 1 - a/chiN` to 1e-28 for `Omega` from 1e-1
  to 1e-6. Kuramoto kernel, Lorentzian line: `R = sqrt(1 - chiN_c/chiN)`
  to 1e-26 for `Omega` from 1e-1 to 1e-4.
- The amplitude takes the closed values 1, `pi/2`, 4/3 and `pi^2/4` on
  Lorentzian, Gaussian, Student-t and box lines, to a relative 1e-9,
  and (new in 1.1.1) 1 and `pi/2` to a relative 1e-12 at mpmath's
  default 15 digits (Lorentzian lines of width 1 and 1000, and a
  Gaussian).
- `c` from its integral equals the slope of `G(Omega)/pi` at
  `Omega` = 1e-6 and 2e-6 to a relative 1e-9, on four lines; `R/eps` at `Omega = 1e-6` is
  within a relative 1e-5 of the amplitude.

**New in 1.2.0** (15 digits unless stated; the references are closed
forms evaluated separately from the package's integrals)

- `eps`, `chiN` and `R` on the Lorentzian line match `eps = Omega/a`,
  `chiN = a + Omega`, `R = Omega/(a + Omega)` to a relative 1e-13 for
  `Omega` from 1e-6 to 1e-14, and to 1e-28 at 30 digits down to
  `Omega` = 1e-20.
- Box line, kernels `1/(1+|u|^s)` with `s` = 1.5, 2.5, 4 and 6: `G`
  and `eps` match the closed form `G = X 2F1(1, 1/s; 1+1/s; -X^s)`,
  `X = 1/Omega`, to a relative 1e-13 at `Omega` = 1e-1, 1e-3 and 1e-5
  (down to `eps` of about 1e-26). On this flat-topped line
  `extract_beta` gives `1/(s-1)` = 1/3 and 1/5 for `s` = 4 and 6, within
  1e-6.
- Two-peaked line: `c_coefficient` matches `(1 - 2x D(x))/pi` to 1e-13
  for separations 1, 2 and 4; the sign of `c` flips across the
  separation 2.61386 (the maximum of Dawson's function, located by root
  finding); `G` matches the Voigt closed form to a relative 1e-13.
- `fold_interval`: every number it returns (couplings, order
  parameters, `Omega` of the turning points and of the jump) matches
  the Voigt closed form, with turning points found by root finding on
  its derivative, to a relative 1e-12, for a branch that leaves the
  threshold backwards (two peaks 4 widths apart) and for an S-shaped
  branch (a three-peak line); it returns `None` for a monotonic branch.
- `extract_beta` refuses the backward branch and the flat one (box
  line, Kuramoto kernel, where `eps` is exactly 0).
- `second_moment` matches `pi/8` (Kuramoto), `sqrt(pi)/2` (Gaussian
  kernel) and `2 (pi/s)/sin(3 pi/s)` (`s` = 4, 6) to 1e-12.
  `amplitude_curvature` is 1 for the Kuramoto kernel on a Lorentzian
  line and `sqrt(pi)`, `sqrt(2)` on Gaussian lines of two widths, to
  1e-12; at 20 digits it matches `R/sqrt(eps)` at `Omega = 1e-6` to a
  relative 1e-10 for three kernel-line pairs, and to 2e-6 for `s = 4`.

**New in 1.3.0** (15 digits unless stated; every reference is a closed
form or a calculation done another way)

- Kernel masses for slow tails, `power_tail(s)` with `s` = 1.05, 1.1,
  1.25 and 1.5, against `2 (pi/s)/sin(pi/s)` to a relative 1e-14, and
  1e-28 at 30 digits. The averaged Kuramoto kernel of example 6 with
  `gamma` = 3.4, 3.8 and 4.4 against its mass
  `(pi/2)(gamma-2)/(gamma-3)` to 1e-13. `second_moment` for `s` = 3.1,
  3.25 and 3.5 against `2 (pi/s)/sin(3 pi/s)` to 1e-13.
- For `s = 1.1` on a Lorentzian line the threshold equals
  `s sin(pi/s)/4` to 1e-13, and `chiN/chiN_c - 1` on the branch equals
  `eps` from its separate integral to 1e-10.
- `tail_integral` against the closed forms on Lorentzian and Gaussian
  lines of widths 0.001, 1 and 1000, for `s` from 1.1 to 2.99, to a
  relative 1e-13 (and 1e-27 at 30 digits). `amplitude_general` against
  its closed form on the Lorentzian line for `s` = 1.1, 1.5, 2.5 and
  2.9, to 1e-12.
- `amplitude_general` refuses the conservative kernel averaged over
  coupling strengths, whose tail amplitude (a closed form, also checked
  by quadrature) is not reached at `|u| = 10^6`, and accepts the
  averaged Kuramoto kernel, whose tail is an exact power law (its
  default `C` matches the closed form `(gamma-2) B(s/2, 3/2)/2` to give
  the same amplitude to 1e-12).
- `class_exact` matches `full_exact` (8 emitters, two sets of classes)
  to 1e-10 in `R` and 1e-9 in `xi^2`, with the times in any order.
- `fit_branch`: `chi2` matches the sum recomputed from the returned
  parameters; over 300 seeded fits under the model the p-values pass a
  Kolmogorov-Smirnov test for uniformity and `chi2` averages to `dof`
  within four standard errors; on the exact conservative branch with
  1 % noise, points up to `eps = 0.01` give `p > 0.05` and `beta`
  within 3 error bars of 1, points up to `eps = 0.5` give
  `p < 1e-10` and `beta` more than 10 error bars off.
- With coupling noise of a tenth of `chi - chi_c` at the first point,
  the error bars of `chi_c`, `beta` and `A` with `sigma_chi` match the
  scatter of 300 seeded fits within 12 %, while without it `sigma_beta`
  is more than 15 % too small. `sigma_chi = 0` gives exactly the plain
  fit. A fit refuses data generated with `beta` = 0.02, 0.04 and 25.
- Refitting data with all couplings scaled by 1.07 scales `chi_c` by
  1.07 to 1e-9 and leaves `beta` and `A` unchanged to 1e-7; scaling `R`
  scales only `A`. `with_calibration` adds in quadrature to 1e-12.

**New in 1.4.0** (15 digits unless stated; every reference is a closed
form, a special function evaluated by mpmath at 40 digits or more, an
independent implementation, or the 1.3.0 code path)

- Averaged kernels (`heterogeneous`) against closed forms for the
  conservative, `1/(1+|u|^2.5)` and Gaussian base kernels: a Gauss
  hypergeometric function `2F1(1, b; 1+b; -v^s0)`, `b = (gamma-2)/(eta s0)`,
  and an incomplete gamma function, for eight pairs of `gamma` and
  `eta` and `v` from 0.3 to 1e12, to a relative 1e-13. The Kuramoto
  average with `k_min` = 2 and 0.5 against the weight integral itself
  (30-digit quadrature) to 1e-13; masses against
  `m0 k_min^eta (gamma-2)/(gamma-2-eta)` to 1e-13; with `k_min = 2`,
  `amplitude_general` now accepts the exact power-law tail and its
  default `C` equals the closed form.
- Voigt line: the density against a 120-digit evaluation out to 1e30
  line widths (1e-14), SciPy's `voigt_profile` (1e-12), the
  convolution integral of the Gaussian and the Lorentzian (1e-13), its
  normalization (1e-12) and its Lorentzian tail (1e-13), for four width
  ratios. With the conservative kernel: threshold, `chiN`, `R` and
  `eps` on the branch against the closed form
  `G = pi erfcx(y)/(sigma sqrt(2 pi))`, `y = (gamma + Omega)/(sigma sqrt 2)`,
  to 1e-12 or better; `c` and the amplitude against their closed forms
  (1e-12). With the Kuramoto kernel, `amplitude_curvature` against its
  closed form (1e-12) and against `R/sqrt(eps)` on the branch (1e-10).
- `local_exponent` against `1/(1+eps)` and `(1/2)/(1+eps)` (Lorentzian
  line, conservative and Kuramoto kernels) to 1e-13, against the Voigt
  closed form to 1e-12, and against a central difference along the
  branch at 30 digits (Gaussian line, `s = 2.5`) to 1e-12.
- `branch_at_coupling` and `branch_at_eps` against `chiN = a + Omega`
  and `R = sqrt(eps/(1+eps))` on the Lorentzian line (1e-13), against
  the Voigt closed form inverted by mpmath's root finder at 40 digits
  (1e-12), and round trips through `branch_point` (1e-12).
  `eps_window` against `rel_tol/(1 - rel_tol)` (1e-8).
- `branch_point` and `sweep` give bit-identical results to the 1.3.0
  code path (kept in the test) on five line-kernel pairs, and
  `points_for_beta` the same counts as 1.3.0's search.
- `bimodal_gaussian(-4)` gives exactly the results of
  `bimodal_gaussian(4)`; the class table with the free edge beyond
  `delta_max` holds `2 sf(free edge)` in its free classes (1e-9) and
  reproduces the locking integral within 5e-5; `physicality` and
  `valid_window` on a coherent state (covariance eigenvalue 0, Bloch
  length 1) and on a state outside the Bloch sphere.
- The two tutorials run and print what this README shows, and their
  results agree with the truth of their synthetic data.

**New in 1.5.0** (15 digits unless stated; every reference is a closed
form derived in the test, an independent SciPy fit, seeded simulation,
or the 1.4.0 code path)

- `tail_integral` on lines with compact support: the box line against
  `w^-s/(s-1)`, and a semicircle line against
  `-(2/pi) B((1-s)/2, 3/2) w^-s` (a Beta integral continued
  analytically), for widths 0.001, 1 and 1000 and `s` from 1.1 to 2.99,
  to a relative 1e-13; at `s = 2` both equal `pi c` from the direct
  integral of `c_coefficient`. `amplitude_general` on the box line with
  `s` = 1.5 and 2.5 against its closed form, and against the limit
  `R/eps^(1/(s-1))` of the closed-form branch at `Omega = 1e-40` (60
  digits), to 1e-13.
- `branch_table` on the Lorentzian line with the Kuramoto kernel against
  `R = sqrt(eps/(1+eps))` at 3001 points from `eps = 1e-4` to 1, within
  twice its `rel_tol` of 1e-7; its node values to 1e-13 and node slopes
  against `(1/2)/(1+eps)` to 1e-12. On a Gaussian line with the Kuramoto
  kernel, against `G = p(0) (pi/2) e^-z (I0(z) + I1(z))`,
  `z = Omega^2/(4 sigma^2)` (derived in the test from the integral
  representation of the modified Bessel functions, and checked there
  against 40-digit quadrature), at 25 points to 2e-7.
- `fit_exact_branch` against an independent SciPy fit of the same data
  with the closed-form branch: the coupling scale, the `R` scale and
  chi2 agree within bounds derived from the table's error, and the
  error bars to a relative 1e-4. Over 400 seeded fits, the scatter of
  `log k` and `log q` matches the median error bar within 12 %
  (observed: 3 % and 1 %), the means are unbiased and `chi2` averages
  to `dof`. Kuramoto data from `eps = 1e-3` to 0.5 reject the
  conservative kernel's branch (`p < 1e-10`) and accept their own
  (`p > 0.01`), while `fit_branch`'s power law on the same points is
  rejected and more than 10 error bars off. Without `sigma_r` the error
  bars are the residual-scaled ones.
- `points_for_fit` reaches its cap: targets that need 6291457, 8000000
  and 10^7 points get those counts, with the error bar in closed form
  (see [Corrections](#corrections-in-earlier-versions)).
- `full_exact` against the 1.4.0 code (kept in the test), for four sets
  of up to 8 emitters and times up to 11: `R` to 1e-11 and `xi^2` to a
  relative `1e-11/R^2` (`xi^2` is ill-conditioned where `R` is small).
- The three tutorials run and print what this README shows. In
  tutorial 3 the right model is kept and the wrong line rejected, and
  `k`, the threshold and the `R` scale come out within three error
  bars of their true values.

**New in 1.6.0** (15 digits unless stated; every reference is a closed
form, an independent calculation done another way, or seeded
simulation)

- `fit_exact_branch` with coupling errors: `sigma_chi = 0` gives exactly
  the plain fit. On the Lorentzian line with the Kuramoto kernel, an
  independent SciPy fit with the closed-form branch and the closed-form
  `d log R / d log chi = 1/(2 eps)` gives the same `k`, `q`, error bars
  and chi2, within bounds derived from the table's error (observed:
  about 2e-5 of an error bar). Over 300 seeded data sets with coupling
  noise of a tenth of `chi - chi_c` at the first point, the scatter of
  `log k` and `log q` matches the median error bar within 12 % (observed
  7 % and 3 %), the means lie within four standard errors of the truth
  and `chi2` averages to `dof`; without `sigma_chi` the error bar of `k`
  is less than half its scatter (observed about a fifth).
- `VoigtDistribution`: `sf` and `cdf` against the convolution of the
  Gaussian density with the Cauchy distribution function, computed by
  mpmath at 30 digits, to a relative 1e-13 from the center out to 1e8
  widths, and against the Lorentzian tail `gamma/(pi x)` out to 1e200
  widths, for four width ratios (observed 2e-15); `ppf` round trips to
  1e-13 down to `q = 1e-300`; a Kolmogorov-Smirnov test on 20000 seeded
  samples of a normal plus an independent Cauchy variable accepts it
  and rejects the Gaussian and Lorentzian parts alone.
- A Voigt class table reproduces the locking integral of the
  conservative kernel against the closed form
  `pi erfcx(y)/(sigma sqrt(2 pi))` within 2e-5 (observed 5e-8 to 3e-6),
  and mean-field dynamics on it settles on the `R` of the exact branch
  within 5e-3 at 2 and 3 times the threshold (observed 5e-4 and 1e-5).
- `amplitude_general` refuses a line with `I_s < 0` (two peaks 4
  widths apart, where `I_2 = 1 - 2 x D(x) < 0` in closed form and the
  branch has `eps < 0`); `amplitude_curvature` refuses
  `bimodal_gaussian(2.0)`, whose `p''(0)` is exactly zero, and still
  matches its closed form on two peaks 1, 1.9 and 1.999 widths apart
  (1e-10); `fold_interval` refuses a degenerate or reversed grid.

**New in 1.7.0** (15 digits unless stated; every reference is a closed
form, a special function evaluated by mpmath, SciPy, or seeded
simulation)

- `amplitude` at 40 and 60 digits: 1 on Lorentzian lines of widths 1 and
  1000 and `pi/2` on a Gaussian line, to `1e-35` at 40 digits (measured
  2.3e-41 at most) and `1e-58` at 60 (measured 1.7e-60 at most);
  `c_coefficient` against `tail_integral(line, 2)/pi`, a different
  integral (measured 4.7e-61 at 60 digits).
- `G_of_Omega` from `Omega = 1e-3` to `1e30` against
  `1/(1/2 + Omega)` (Lorentzian line, conservative kernel),
  `1/(1/2 + sqrt(1/4 + Omega^2))` (Lorentzian line, Kuramoto kernel) and
  the Bessel form `p(0) (pi/2) e^-z (I0(z) + I1(z))` (Gaussian line,
  Kuramoto kernel): to 3e-14 at 15 digits (measured 5.4e-15) and 1e-29
  at 30 (measured 8.9e-31); on a Gaussian line with the conservative
  kernel against SciPy's `erfcx` (measured 1.1e-15); `R` and `eps` on
  the branch at `Omega = 1e12`.
- The exponent on other line tops (`predicted_beta(s, center_order)`)
  against the exact branch at `Omega = 1e-6` and 20 digits: on two
  Gaussian peaks two widths apart (`n = 4`) `1/4` for the Kuramoto,
  Gaussian and `s = 6` kernels, `1/3` for `s = 4` and `2/3` for
  `s = 2.5`; on the Laplace line `e^-|delta|/2` (`n = 1`) 1 for the
  Kuramoto kernel and `s = 3`, and 2 for `s = 1.5`. The tolerances
  follow the size of the next correction, of order `Omega^|s-1-n|`
  (measured from 1.8e-12 to 2.8e-3). `kernel_tail_from_beta` inverts
  `predicted_beta` for `n` = 1, 2, 4 and `inf`, and keeps its 1.6.0
  messages for `n = 2`.
- Tail amplitudes: `amplitude_general` with `power_tail(s)` on a
  Lorentzian line against its closed form without passing `C` (measured
  7.6e-15 at `s = 1.1`, against 2.5e-6 in 1.6.0); the tail amplitude of
  ten coupling averages against closed forms (a sine, a Gamma function, a
  Beta function, `a/(a - s0)`) to 1e-13, and against `W(v) v^s` at
  `v = 1e20` within ten times the expected correction `X^-|a - s0|`.
- The offset: refitting data with every coupling shifted by `d` shifts
  `chi_c` by `d` (measured 5.7e-13 relative), leaves `beta` unchanged
  (7.4e-9) and scales `A` by `((chi_c + d)/chi_c)^beta` (5.5e-8);
  `with_calibration(chi_offset=...)` adds in quadrature to 1e-12.
- `BimodalDistribution`: `sf` and `cdf` against `(erfc((x-a)/(w sqrt 2))
  + erfc((x+a)/(w sqrt 2)))/4` at 30 digits, out to 37 widths, to 3e-13
  (measured 1.1e-13, SciPy's own normal tail there); `ppf` round trips
  down to `q = 1e-300` (measured 7.2e-14); a Kolmogorov-Smirnov test on
  20000 seeded samples accepts it (`p = 0.98`) and rejects a single
  normal of the same variance. Its class tables reproduce the locking
  integral against the Faddeeva closed form within 5e-5 (measured 6.8e-7
  to 2.2e-5), and mean-field dynamics settles on the exact branch within
  5e-3: at twice the threshold for peaks one width apart (measured
  3.2e-5), and on the upper branch of the fold for peaks four widths
  apart at `chiN = 4.5` and 7 (measured 1.6e-3 and 3e-5).
- The Voigt density at its center for width ratios
  `fwhm_lorentz/fwhm_gauss` of 1e6, 1e8 and 1e10 against a 120-digit
  evaluation (1e-14; measured 1.1e-16).
- The new refusals of `class_table`, `build_system` and
  `symmetric_exact`.

**The exponent rule** (25 digits, Gaussian line, `Omega` down to 1e-6)

- `beta = 1/(s-1)` or 1/2 for the kernel family with `s` = 1.5, 1.8,
  2.0, 2.2, 2.5, 4 and 6, to a relative 5e-3, 1e-3, 1e-4, 1e-3, 2e-3,
  1e-4 and 1e-6 respectively. At the borderline `s = 3` the local
  exponent lies between 0.5 and 0.56.
- The conservative kernel gives 1, and the Kuramoto and Gaussian
  kernels give 1/2, within 1e-4 on three lines; for `s = 2.5` three
  lines agree within 1e-3.
- The general amplitude matches the branch at `Omega = 1e-7` for
  `s` = 1.8, 2.0 and 2.2 (relative 1e-4, 1e-5, 1e-4) on three lines,
  and equals the `s = 2` form within a relative 1e-6.
- The averaged kernel of example 6 has the tail `(gamma-2)/eta` or
  `s0` in five cases (within 1.5e-2 from its measured slope), and
  gives `beta = 1/(gamma-3)` within 5e-3 for `gamma = 3.8`.

**Fitting measured data** (the theory half checks the lab half)

- On exact branches with no noise, `fit_branch` recovers `beta = 1`
  (conservative) and `beta = 2/3` (`s = 2.5`) within 0.02, and the
  threshold within a relative 1e-3; `s` comes back within 0.1 of 2.5.
- With 2 % seeded noise, the fitted `beta` is within four of its own
  error bars of 1, between 0.9 and 1.1, with an error bar below 0.05.
- `kernel_tail_from_beta(1.0, 0.02)` returns `s = 2` and error 0.02 to
  1e-12.
- The planning formula matches 6000 seeded simulated fits within 5 %,
  and `points_for_beta` returns the smallest `n` that meets the target
  (checked on both sides).
- (New in 1.2.0) On noiseless data reaching `eps = 1e-7`, the error
  bars `fit_branch` reports, and those `plan_fit` predicts, equal the
  ones built from mpmath's numerical derivatives at 30 digits to a
  relative 1e-6. With the threshold known, `plan_fit` equals
  `beta_relative_sigma` to 1e-12. Over 300 seeded noisy fits (1 %
  scatter), the scatter of `chi_c`, `beta` and `A` matches `plan_fit`,
  and the median reported error bar matches the scatter, within 12 %.
  `points_for_fit` is checked on both sides, and the error bar is
  checked to fall with every added point from 6 to 400. `sigma_beta`
  and `sigma_A` from `plan_fit` do not depend on `beta` and
  `sigma_chi_c` scales as `1/beta` (to 1e-12).

**Dynamics and discretization**

- Cumulant solver, all detunings equal, against the exact result:
  `xi^2` within 0.2, 0.015 and 0.0015 for 50, 200 and 1000 emitters
  (and `R` within a quarter of that), with the error falling with `N`
  (more than 50 times smaller at 1000 than at 50).
- Cumulant solver, 8 and 10 emitters at several detunings, against
  full diagonalisation: `R` within 1e-7 and `xi^2` within 1e-4 at
  `t = 0.05`; at `t = 0.2` the difference is larger but below 1e-2.
- The equations keep the exact symmetries of the pair correlations to
  a relative 1e-12, and an uncorrelated start gives `xi^2 = 1` and
  `R = 1` to 1e-12.
- The class table keeps the whole population (sums to 1 within 1e-12)
  and reproduces the locking integral within 0.2 %.
- Mean-field dynamics on a Lorentzian line settles at `R = 1 - 1/r`
  within 5e-3 for couplings `r` = 1.2, 2 and 3 times the threshold,
  and stays below 0.05 at 0.6 times the threshold.

## Corrections in earlier versions

**1.7.0 fixed five errors and one wrong statement.** Numbers are at
mpmath's default 15 digits unless stated.

- `c_coefficient`, and so `amplitude`, left out the first 1e-20 line
  widths of its integral, so it was good to about 20 digits however high
  the precision: at 40 digits `amplitude(lorentzian())` was
  `1 + 1.3e-20`. The piece is now added in closed form (example 15).
- `G_of_Omega` far above the line width integrated part of its range on
  a linear scale across many decades, against an absolute error estimate
  while `G` falls like `1/Omega`. On a Lorentzian line of FWHM 1 with the
  conservative kernel it was 3.2e-10 (relative) off at `Omega = 1e12` and
  2.3 % off at `1e15`; with the Kuramoto kernel 1.3e-8 at `1e12`. It now
  keeps the working precision (example 15). For `Omega` up to the line
  width nothing changes.
- The Voigt density set its guard digits from the real part of its
  complex argument only. Near the center of a line whose Lorentzian part
  is much wider than its Gaussian part it lost digits: `p(0)` was 5.5e-11
  (relative) off for `fwhm_lorentz/fwhm_gauss = 1e8` and 1.9e-7 for
  `1e10`. The guard now counts the imaginary part too.
- `amplitude_general` without `C` read the tail amplitude off the kernel
  at `|u| = 10^6`, low by a relative `10^(-6 s)` for `power_tail(s)`:
  `A` was 2.5e-6 off at `s = 1.1` and 2.0e-9 at `s = 1.5`. It now uses
  the kernel's exact `C` (example 17), and coupling averages that used to
  be refused as "not converged" get their amplitude.
- `class_table`, `build_system` and `symmetric_exact` took inputs that
  gave silent nonsense. `class_table(lorentzian(1.0), M_tail=0)` dropped
  the 10.5 % of the population beyond 3 widths and renormalized the
  rest, so its center was 12 % too dense; a negative `core_edge` reversed
  the core classes and dropped the tail; `build_system` with a negative
  `N` gave negative populations; `symmetric_exact(2.5, ...)` gave a
  contrast of 1.015, above its maximum of 1. All are now refused.
- The Limits section said that an offset in the couplings "changes
  `eps` and so the exponent". It changes `eps` only by a constant
  factor, which the amplitude takes up, and the exponent not at all; the
  fitted threshold moves by the offset (example 18).

All 222 earlier tests pass, with three changes: the version check now
expects 1.7.0; `test_general_amplitude_tail_amplitude_check` now checks
the "not converged" refusal on a copy of the kernel without its
`tail_amplitude`, and also that the kernel with it gives the amplitude of
the closed-form `C`; and `test_voigt_refusals` checks the refusal of
`cdf` on a line built without a distribution instead of on
`bimodal_gaussian`, which has one now. Examples 1 to 14 print the same
as with 1.6.0.

**1.6.0 fixed three errors.** Numbers are at mpmath's default 15
digits.

- `amplitude_general` evaluated its formula on a line where the
  integral `I_s` is negative. There the branch leaves the threshold
  backwards (a first-order onset), and there is no `R = A eps^beta`
  above the threshold to have an amplitude. On two Gaussian peaks 4
  widths apart, `bimodal_gaussian(4.0)`, it returned the complex number
  -0.0344395904572419 + 0.0596511204638073j for `power_tail(2.5)`, and
  0.47817278336837 for `power_tail(1.5)`, which looks like an amplitude
  but belongs to no branch above the threshold. It now refuses.
  (`amplitude`, the conservative kernel's form, still returns
  `pi p(0)^2 / c` with its sign, as example 3 uses.)
- `amplitude_curvature` took rounding noise in `p''(0)` for a curvature.
  Two Gaussian peaks two widths apart, `bimodal_gaussian(2.0)`, have a
  top that is flat to fourth order, `p''(0) = 0` exactly; numerically it
  came out -2.5e-29, and the amplitude with the Kuramoto kernel came out
  1.05252859094956e14. A `p''(0)` below about 1e-10 of `p(0)/scale^2`
  (at 15 digits) now counts as zero and is refused. For comparison,
  `|p''(0)|` is 8 `p(0)/scale^2` on a Lorentzian line and 5.5 on a
  Gaussian one. At 20 digits and
  more the old code already refused this line.
- `fold_interval` did not check its grid. With `lo = hi` it sampled one
  point `n` times and returned `None` ("no fold") for a line that folds:
  `bimodal_gaussian(4.0)` with `lo = hi = -2`, whose hysteresis runs from
  3.4934 to 5.8956 (example 8). `lo > hi` and `n = 1` raised unrelated
  errors. It now needs a whole number `n >= 3` and finite `lo < hi`.

All 195 earlier tests pass, except that the version check now expects
1.6.0 and one test that expected `voigt(...).cdf` to be refused now
checks `bimodal_gaussian` instead (the Voigt line has a distribution
now). Examples 1 to 12 print the same as with 1.5.1.

**1.5.0 fixed two errors.** Numbers are at mpmath's default 15 digits.

- `tail_integral`, and so `amplitude_general`, was wrong on a line with
  compact support. It integrates `-p'` by parts, which misses the jump
  of the `box` line at its edge: on a box of half width 1, `I_s` came
  out 0 at every `s` (the closed form is `1/(s-1)`, so 2 at `s = 1.5`),
  and `amplitude_general(box(1.0), power_tail(2.5))` raised
  `ZeroDivisionError` (the closed form is 2.08481122566036). Such a
  line is now integrated in the direct form, with the part outside the
  support in closed form. Every earlier release had this error.
- `points_for_fit` refused targets that need between 6291457 and 10^7
  points, saying that over 10^7 would be needed: its search doubled the
  number of points from 6291456 straight past 10^7. For example,
  `points_for_fit(1.3297e-5, 1e-4, 1e-2, beta=1, sigma_log=0.05,
  fit_threshold=False)` was refused and now returns 8000001 points
  (the closed form of `beta_relative_sigma` gives 8000000; at 8 million
  points `plan_fit` agrees with it to about 1e-7). Searching that far
  takes about 100 s.

All 172 earlier tests pass (one changed only in the version number it
checks), and examples 1 to 12 print the same as with 1.4.0.

**1.4.0 fixed four silent errors.** Numbers are at mpmath's default 15
digits.

- `heterogeneous` integrated the weight over the coupling strengths on a
  linear scale out to infinity, which lost accuracy far out in the
  kernel's tail. Against the closed forms, the conservative kernel
  averaged with `gamma = 2.6`, `eta = 0.5` was 2.9 % low at `v = 1e9`,
  and its mass was 18.84621 instead of 18.84956 (so its threshold 1.8e-4
  high; the mass took 107 s, now 7 s). The Gaussian kernel averaged
  with `gamma = 2.5`, `eta = 0.25` was 2.5 % low at `v = 1e4` and 9.5 %
  from `1e6` on. The Kuramoto average with `k_min = 2`, `gamma = 3.8`
  was 2.8e-4 off at `v = 1e9`, so `amplitude_general` refused it as
  "not converged", and its mass was 2.8e-6 high. All now match the
  closed forms to about 1e-15. The `k_min = 1` Kuramoto average of
  example 6 was already exact and is unchanged.
- `bimodal_gaussian` with a negative separation (the same line as the
  positive one) got a negative integration scale: for `sep = -4`,
  `G(0.1)` was 0.390375 instead of 0.195187, `c` was -0.0878293 instead
  of -0.0891192, and `branch_point` with the Kuramoto kernel raised
  `TypeError`.
- `G_of_Omega` with a negative `Omega` returned twice the value at
  `|Omega|` (3.3333 instead of 1.6667 at -0.1 on the Lorentzian line).
  A negative or non-finite `Omega` is now refused.
- `class_table` (and `build_system`, for couplings above about 125 line
  widths) counted part of the population twice when the edge of the
  free classes lay beyond `delta_max`: with the edge at 5000 and
  `delta_max` at 1000 the raw total was 1.000197, and the locking
  integral was 2.1e-4 off instead of 1.4e-5.

All 128 earlier tests pass (one changed only in the version number it
checks), and examples 1 to 11 print the same as with 1.3.0.

**1.3.0 fixed five silent errors.** Numbers are at mpmath's default 15
digits unless stated.

- `Kernel.mass()` integrated a slow tail directly out to infinity. For
  `power_tail(1.1)` the mass was 20.0312 instead of 20.2745 (1.2 % low;
  3.7e-4 at 30 digits), so the threshold on a Lorentzian line of FWHM 1
  was 0.0784174 instead of 0.0774765, and did not match the branch's own
  `eps`. `second_moment()` had the same problem just above `s = 3`
  (19.7910 instead of 20.0343 for `s = 3.1`). The tail is now mapped
  onto a finite interval, as `G(Omega)` already was, and both match
  their closed forms to the working precision.
- `tail_integral` integrated a singularity `delta^(2-s)` at the center
  directly. On a Lorentzian line of FWHM 1, `I_s` was 47.063 instead
  of 47.715 at `s = 2.9` and 86.97 instead of 98.49 at `s = 2.95`. A
  change of variables now removes the singularity.
- Through these two, `amplitude_general` was wrong at the edges of
  `1 < s < 3`, where the power `1/(s-1)` amplifies errors: on a
  Gaussian line 8.4219 instead of 9.6179 for `s = 1.1`, and 0.45574
  instead of 0.45258 for `s = 2.9`. Its default tail amplitude was also
  used without a check: for the conservative kernel averaged over
  coupling strengths (`gamma = 3.8`) it was 6.2 % low, and the
  amplitude 8.3 % high. It now refuses such a kernel unless `C` is
  given.
- `fit_branch` returned the limit of its search as the exponent when
  the best fit lay beyond it: for `R = 0.8 eps^0.04` it reported
  `beta = 0.0500 +- 0.0040`, and for `eps^25`, `beta = 20 +- 1.5`. It
  now refuses.
- `class_exact` skipped a time earlier than the one before it and
  returned the later state: for times `[1.0, 0.2]` (the system of
  example 9) both entries gave `R = 0.677579`; the right value at
  `t = 0.2` is 0.984316. It now accepts times in any order.

All earlier tests pass unchanged, and examples 1 to 9 print the same
as with 1.2.0.

**1.2.0 fixed four silent inaccuracies.** Numbers below are at
mpmath's default 15 digits unless stated.

- `branch_point` formed `eps` as `chiN/chiN_c - 1` and lost about
  `log10(1/eps)` digits: on the Lorentzian line `eps` was 2e-4
  (relative) off at `Omega = 1e-9` and wrong by a factor of about 220 at
  `1e-12`. `G_of_Omega` itself was 4e-10 off at `Omega = 1e-12`,
  because a segment spanning many decades was integrated on a linear
  scale. On the box line with `s = 4`, `extract_beta` quoted 0.3194
  instead of 1/3, and with `s = 6` it raised `ZeroDivisionError`. Both
  quantities now keep the working precision (see the new checks above).
  The earlier tests and examples ran at 20 to 30 digits with `eps` no
  smaller than about 1e-12, where the loss did not show: all of them
  still pass unchanged, and README examples 1, 2, 3, 6 and 9 print the
  same as before.
- `extract_beta` returned slopes close to 1 (1.0016, 1.00016, 1.000016
  for `Omega` = 1e-3 down to 1e-6, at 20 digits) for the backward
  branch of the two-peaked line (a first-order onset, `eps < 0`), and
  raised `ZeroDivisionError` on a flat branch. It now refuses both.
- `fit_branch` took its derivatives by finite differences, which near
  the threshold are not small steps: with points down to `eps = 1e-7`
  it reported `sigma_chi_c` about 17 % and `sigma_beta` about 2 % too
  small, and on example 4's data the fit stopped marginally short of
  the least-squares minimum. It now uses exact derivatives. In example 4 the threshold
  error bar goes from 3.5e-9 to 3.8e-9 (beta 0.67322 -> 0.67325, its
  error bar 0.00275 -> 0.00279).
- `fold_interval`, for a branch that leaves the threshold backwards,
  returned the first grid point instead of the threshold as the end of
  the low branch (5.89464 instead of 5.89561 in example 8, and so a
  jump to 0.84800 instead of 0.84805). A turning point it could not
  refine was silently replaced by a grid point; it now raises. It is
  also much faster: on the line of example 8 with `n = 60` and the
  default range it took 79 s in 1.1.1 and takes 3.5 s now (17 s at the
  default `n = 400`).

**1.1.1 fixed the amplitude at ordinary precision.**
`c_coefficient` (and so `amplitude`) lost about 40 digits to a
cancellation near the center of the line. At mpmath's default 15
digits, `amplitude(lorentzian())` returned about 0.0005 instead of 1;
at 20 digits it was off by about 0.16 %; a Lorentzian 1000 wide lost
digits even at 30. The tests ran at 30 digits with a unit-width line
and did not see it. The integral now runs with 25 extra digits, and a
test at 15 digits was added. If you computed amplitudes or `c` below
30 digits with 1.1.0 or earlier, please re-run them.

1.1.1 also corrects this README: several tolerances it quoted were not
the ones the tests use, it described `class_exact` as tested, and the
CI did not run Python 3.10. The full history is in
[CHANGELOG.md](../CHANGELOG.md).
