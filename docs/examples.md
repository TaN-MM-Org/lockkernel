# Examples

Each example below runs as written, and the output shown is what it
printed with lockkernel 1.7.0 (examples 1 to 14 print the same as with
1.6.0, and 1 to 12 as with 1.4.0 and 1.5.x; examples 15 to 19 are new).
Line widths, couplings and noise levels are illustrative values, not
taken from any experiment.

## 1. Threshold and exponent from the theory

```python
import mpmath as mp
from lockkernel.lineshapes import lorentzian, gaussian
from lockkernel.kernels import conservative, kuramoto, power_tail, predicted_beta
from lockkernel.parametric import threshold, extract_beta

mp.mp.dps = 25    # working precision of mpmath, in decimal digits

line = lorentzian(fwhm=1.0)
print("threshold, conservative kernel:", mp.nstr(threshold(line, conservative()), 15))
print("threshold, Kuramoto kernel:    ", mp.nstr(threshold(line, kuramoto()), 15))

# Local slopes d log R / d log eps at Omega = 1e-3 ... 1e-6 (closest to onset last).
slopes = extract_beta(gaussian(1.0), power_tail(2.5), [-3, -4, -5, -6])
print("local exponents:", [mp.nstr(b, 8) for b in slopes])
print("predicted 1/(s-1):", predicted_beta(2.5))
```

```
threshold, conservative kernel: 0.5
threshold, Kuramoto kernel:     1.0
local exponents: ['0.67152587', '0.6681861', '0.66714445']
predicted 1/(s-1): 0.6666666666666666
```

The threshold is `1/(p(0) m)`: the kernel enters only through its
mass, so the Kuramoto threshold (mass `pi/2`) is twice the
conservative one (mass `pi`) on every line. `extract_beta` steps the
exact branch towards the onset and returns the local slope between
neighboring points; the list settling down is the evidence that the
exponent has been reached. List the exponents of `Omega` so that the
one closest to the onset comes last, because the last entry is the
one to quote. Here it is within 0.1 % of `2/3`.

## 2. The exact branch against a closed form

```python
import mpmath as mp
from lockkernel.lineshapes import lorentzian
from lockkernel.kernels import conservative
from lockkernel.parametric import branch_point

mp.mp.dps = 30
line, kern = lorentzian(fwhm=1.0), conservative()
a = mp.mpf(1) / 2                        # half width of this line
for Omega in ["1e-2", "1e-4", "1e-6"]:
    chiN, R, eps = branch_point(line, kern, mp.mpf(Omega))
    gap = abs(R - (1 - a / chiN))
    print(f"Omega={Omega}: chiN={mp.nstr(chiN, 10)}  R={mp.nstr(R, 10)}  "
          f"eps={mp.nstr(eps, 6)}  matches 1 - a/chiN to 1e-28: {gap < 1e-28}")
```

```
Omega=1e-2: chiN=0.51  R=0.01960784314  eps=0.02  matches 1 - a/chiN to 1e-28: True
Omega=1e-4: chiN=0.5001  R=0.000199960008  eps=0.0002  matches 1 - a/chiN to 1e-28: True
Omega=1e-6: chiN=0.500001  R=1.999996e-6  eps=2.0e-6  matches 1 - a/chiN to 1e-28: True
```

The branch is traced by choosing the locking bandwidth `Omega` and
reading off the coupling and the order parameter. No equation is
solved, so nothing is lost to cancellation near the threshold. For
conservative spins on a Lorentzian line the answer is known in closed
form (`chiN = a + Omega`, `R = 1 - a/chiN`), and the package matches
it to 1e-28 at 30 digits.

## 3. Amplitude, and whether the onset is smooth

```python
import mpmath as mp
from lockkernel.lineshapes import lorentzian, gaussian, bimodal_gaussian
from lockkernel.parametric import amplitude, c_coefficient

for line in (lorentzian(1.0), gaussian(1.0)):
    print(f"{line.name:10s} A = {mp.nstr(amplitude(line), 12)}")
print("pi/2       =", mp.nstr(mp.pi / 2, 12))

# Two Gaussian peaks (width 1) at +-sep/2: the sign of c decides the order.
for sep in (1.0, 4.0):
    c = c_coefficient(bimodal_gaussian(sep))
    kind = "continuous onset" if c > 0 else "first order (hysteretic) onset"
    print(f"sep = {sep}: c = {mp.nstr(c, 6)} -> {kind}")
```

```
lorentzian A = 1.0
gaussian   A = 1.57079632679
pi/2       = 1.57079632679
sep = 1.0: c = 0.245044 -> continuous onset
sep = 4.0: c = -0.0891192 -> first order (hysteretic) onset
```

For conservative spins the exponent is 1, so near the onset
`R = A eps`, with `A = pi p(0)^2 / c`. This example runs at mpmath's
default 15 digits; before version 1.1.1 `amplitude` and
`c_coefficient` needed about 30 digits to be right (see
[Corrections](checks.md#corrections-in-earlier-versions)). For two unit-width
Gaussian peaks at `+-a`, `c = (1 - 2x D(x))/pi` with `x = a/sqrt(2)`
and `D` Dawson's function, and the tests hold `c_coefficient` to this
formula. So the onset turns first order when the peaks are more than
2.61386 widths apart, where Dawson's function has its maximum.
Example 8 follows the first-order case through its hysteresis loop.

## 4. Fit a measured branch

```python
import numpy as np
from lockkernel import fit_branch, kernel_tail_from_beta
from lockkernel.lineshapes import lorentzian
from lockkernel.kernels import power_tail
from lockkernel.parametric import sweep, threshold

# Stand-in "measurement": 14 points of the exact branch for a kernel with
# tail s = 2.5 (so beta = 2/3), with 2 % seeded noise on R.
line, kern = lorentzian(1.0), power_tail(2.5)
pts = sweep(line, kern, np.linspace(-5.0, -2.4, 14))
chi = np.array([float(p[0]) for p in pts])
r = np.array([float(p[1]) for p in pts])
rng = np.random.default_rng(1)
r_meas = r * np.exp(rng.normal(0.0, 0.02, r.size))

fit = fit_branch(chi, r_meas, reference="illustrative: exact branch + 2 % noise",
                 sigma_r=0.02 * r_meas)
print(f"threshold chi_c = {fit.chi_c:.5f} +- {fit.sigma_chi_c:.1e}"
      f"   (exact {float(threshold(line, kern)):.5f})")
print(f"exponent  beta  = {fit.beta:.3f} +- {fit.sigma_beta:.3f}   (exact 0.667)")
print(f"amplitude A     = {fit.amplitude:.3f} +- {fit.sigma_amplitude:.3f}")
print(f"eps range {fit.eps_range[0]:.2e} .. {fit.eps_range[1]:.2e}, "
      f"rms log residual {fit.residual_rms_log:.3f}")

s, s_err = kernel_tail_from_beta(fit.beta, fit.sigma_beta)
print(f"kernel tail s = {s:.2f} +- {s_err:.2f}   (true 2.5)")
```

```
threshold chi_c = 0.59441 +- 3.8e-09   (exact 0.59441)
exponent  beta  = 0.673 +- 0.003   (exact 0.667)
amplitude A     = 0.652 +- 0.019
eps range 1.56e-07 .. 1.09e-03, rms log residual 0.011
kernel tail s = 2.49 +- 0.01   (true 2.5)
```

`fit_branch` fits `R = A (chi/chi_c - 1)^beta` for the threshold,
exponent and amplitude together. With your own data, pass your
couplings and order parameters, and a `reference` that says where
they come from (it is required). The error bars are the standard
asymptotic ones of a least-squares fit: they are right when the power
law holds over the fitted range and `sigma_r` is right. Without
`sigma_r`, the scatter of the points sets them. Since 1.2.0 they are
built from exact derivatives; 1.1.1 printed `3.5e-09` for the
threshold here (see [Corrections](checks.md#corrections-in-earlier-versions)). Here the fitted
exponent is 2.4 of its own error bars from the exact 2/3; the tests
allow four (see [How the results are checked](checks.md)).
`kernel_tail_from_beta` turns the exponent into the kernel's tail
exponent `s = 1 + 1/beta`, with error `sigma_beta / beta^2`.

## 5. Plan the measurement, and a refusal

```python
from lockkernel import (beta_relative_sigma, points_for_beta, kernel_tail_from_beta,
                        plan_fit, points_for_fit)

# How many points, spread evenly in log(eps) over 2 decades, with 5 %
# scatter in R, for an error bar of 0.01 on beta (threshold known)?
n, achieved = points_for_beta(0.01, decades=2.0, sigma_log=0.05)
print(f"points needed: {n} (error bar {achieved:.5f}); "
      f"with {n - 1}: {beta_relative_sigma(n - 1, 2.0, 0.05):.5f}")

# The same range (eps = 1e-4 .. 1e-2), but with the threshold fitted too,
# as fit_branch does it:
plan = plan_fit(n, 1e-4, 1e-2, beta=2/3, sigma_log=0.05)
print(f"{n} points, threshold fitted: beta +- {plan.sigma_beta:.4f}, "
      f"chi_c +- {plan.sigma_chi_c_rel:.1e} (relative)")
n_fit, plan = points_for_fit(0.01, 1e-4, 1e-2, beta=2/3, sigma_log=0.05)
print(f"points needed with the threshold fitted: {n_fit} "
      f"(error bar {plan.sigma_beta:.5f})")

# A fitted beta = 0.52 +- 0.02 cannot name a kernel tail:
try:
    kernel_tail_from_beta(0.52, 0.02)
except ValueError as err:
    print("refused:", err)
```

```
points needed: 12 (error bar 0.00999); with 11: 0.01035
12 points, threshold fitted: beta +- 0.0197, chi_c +- 1.4e-05 (relative)
points needed with the threshold fitted: 57 (error bar 0.00995)
refused: beta = 0.52 +- 0.02 is consistent with 1/2, which identifies only the CLASS s >= 3 (compact support or decay faster than |u|^-3); no single tail exponent can be named from it
```

`beta_relative_sigma` gives the error bar of a straight-line slope on a
log-log plot. Despite its name, the result is the absolute error of
`beta`, not a relative one. It assumes the threshold is known, and
`points_for_beta` finds the smallest number of points that meets the
target on that assumption.

`fit_branch` fits the threshold as well, and that costs precision:
the same 12 points give an error bar about twice as large. `plan_fit`
gives the error bars `fit_branch` will report (for `beta`, and
relative ones for `chi_c` and `A`), before any data are taken, from
the planned range of `eps` and the expected `beta`. `points_for_fit`
turns that into a number of points: 57 instead of 12 here. How much
fitting the threshold costs depends on how many decades the points
span: for 12 points the error bar grows about 2.0 times over two
decades, 1.6 over three, and 1.3 over five. These are the standard
asymptotic error bars, held in the tests against 300 seeded simulated
fits (within 12 %).

## 6. A spread of coupling strengths changes the exponent

```python
import mpmath as mp
from lockkernel.lineshapes import gaussian
from lockkernel.kernels import kuramoto, heterogeneous, predicted_beta
from lockkernel.parametric import extract_beta

mp.mp.dps = 25
# Kuramoto oscillators whose coupling weights k follow P(k) ~ k^-3.8 (k >= 1).
ker = heterogeneous(kuramoto(), degree_exponent=3.8)
print("tail exponent s of the averaged kernel:", round(ker.tail, 12))
print("predicted beta:", round(predicted_beta(ker.tail), 12))
beta = extract_beta(gaussian(1.0), ker, [-3, -4, -5, -6])[-1]
print("beta from the branch:", mp.nstr(beta, 6))
```

```
tail exponent s of the averaged kernel: 1.8
predicted beta: 1.25
beta from the branch: 1.24989
```

When oscillators couple with different strengths `k`, drawn from a
power law `P(k) ~ k^-gamma`, the kernel that decides the onset is an
average over them. A strongly coupled oscillator stays locked far out
in detuning, so the averaged kernel gets a tail even when each
oscillator's own kernel has none: `s = min(s0, (gamma-2)/eta)`, with
`s0` the tail of the single-oscillator kernel (infinite for Kuramoto).
Here `s = 1.8`, so `beta = 1/(s-1) = 1.25`, which is `1/(gamma-3)`.

## 7. The amplitude when beta = 1/2

```python
import mpmath as mp
from lockkernel.lineshapes import lorentzian, gaussian
from lockkernel.kernels import kuramoto, gaussian_kernel
from lockkernel.parametric import amplitude_curvature, branch_point

mp.mp.dps = 20
for line, kern in [(lorentzian(1.0), kuramoto()), (gaussian(1.0), kuramoto()),
                   (gaussian(1.0), gaussian_kernel())]:
    A = amplitude_curvature(line, kern)
    _, R, eps = branch_point(line, kern, mp.mpf("1e-6"))
    print(f"{kern.name:9s} kernel, {line.name:10s} line: A = {mp.nstr(A, 12)}, "
          f"R/sqrt(eps) at Omega = 1e-6: {mp.nstr(R / mp.sqrt(eps), 12)}")
print("sqrt(pi) =", mp.nstr(mp.sqrt(mp.pi), 12))
```

```
kuramoto  kernel, lorentzian line: A = 1.0, R/sqrt(eps) at Omega = 1e-6: 0.999999999999
kuramoto  kernel, gaussian   line: A = 1.77245385091, R/sqrt(eps) at Omega = 1e-6: 1.7724538509
gaussian  kernel, gaussian   line: A = 1.41421356237, R/sqrt(eps) at Omega = 1e-6: 1.41421356237
sqrt(pi) = 1.77245385091
```

For a kernel with no tail, or a tail `s > 3`, the onset is
`R = A eps^(1/2)`. The first correction to the self-consistency then
comes from the curvature of the line at its center, `p''(0)`, and
`amplitude_curvature` returns
`A = G0^(3/2) sqrt(2 / (-p''(0) M2))`, where `G0 = p(0) m` and
`M2 = integral u^2 W(u) du` is the kernel's second moment
(`Kernel.second_moment()`). For the Kuramoto kernel on a Lorentzian
line this is 1, the closed form `R = sqrt(1 - chiN_c/chiN)`. On a
Gaussian line the width cancels, which leaves `sqrt(pi)` (Kuramoto
kernel) and `sqrt(2)` (Gaussian kernel) at any width. The branch
approaches these values with corrections of relative size
`Omega^2`, or `Omega^(s-3)` for a tail `3 < s < 5`.

## 8. A first-order onset: the hysteresis loop

```python
import mpmath as mp
from lockkernel.lineshapes import bimodal_gaussian
from lockkernel.kernels import conservative
from lockkernel.parametric import fold_interval, threshold, extract_beta

line = bimodal_gaussian(4.0)      # two Gaussian peaks (width 1) at -2 and +2
f = fold_interval(line, n=30, lo=-2, hi=1)
print("threshold             :", mp.nstr(threshold(line, conservative()), 10))
print("hysteresis from chiN =", mp.nstr(f["chiN_lo"], 10), "to", mp.nstr(f["chiN_hi"], 10))
print("R jumps from 0 to      :", mp.nstr(f["R_jump"], 10))
print("R where the high branch ends:", mp.nstr(f["R_high_at_lo"], 10))
try:
    extract_beta(line, conservative(), [-3, -4, -5])
except ValueError as err:
    print("refused:", str(err)[:72], "...")
```

```
threshold             : 5.89561378
hysteresis from chiN = 3.493404803 to 5.89561378
R jumps from 0 to      : 0.8480505911
R where the high branch ends: 0.3342759883
refused: eps = -0.0016464 <= 0 at Omega = 10^-3: the branch is at or below the th ...
```

With the peaks 4 widths apart `c < 0` (example 3). The branch leaves
the threshold backwards, then turns round at `chiN = 3.4934`. In the
usual reading of such a fold (the package computes where the
solutions are, not whether they are stable), raising the coupling
keeps the unsynchronized state up to the threshold, where `R` jumps to
0.848; lowering it again keeps the synchronized state down to
`chiN = 3.4934` (where `R = 0.334`) before it collapses. `fold_interval` samples the branch on `n` points
between `Omega = 10^lo` and `10^hi` and then finds the turning points
and the jump exactly. The tests check every number it returns against
an independent closed form (the Voigt profile). There is no exponent
on such a branch, and `extract_beta` says so instead of returning
one.

## 9. The quantum spin model against exact diagonalisation

```python
import numpy as np
from lockkernel.cumulant import System, coherent_state_x, evolve, coherence, wineland_xi2
from lockkernel.exact import full_exact

# 8 emitters, two at each of four detunings, all starting along +x.
deltas = np.array([-1.0, -1.0, -0.3, -0.3, 0.3, 0.3, 1.0, 1.0])
chiN, times = 1.5, np.array([0.05, 0.2, 1.0])

u, count = np.unique(deltas, return_counts=True)
sysm = System(delta=u, n=count.astype(float), chiN=chiN)
states = evolve(coherent_state_x(sysm), sysm, times[-1], t_eval=times,
                rtol=1e-11, atol=1e-14)
R_ex, xi_ex = full_exact(deltas, chiN, times)
for t, st, r, xi in zip(times, states, R_ex, xi_ex):
    print(f"t={t:4.2f}  R: cumulant {coherence(st, sysm):.6f} exact {r:.6f}   "
          f"xi^2: cumulant {wineland_xi2(st, sysm):.4f} exact {xi:.4f}")
```

```
t=0.05  R: cumulant 0.999012 exact 0.999012   xi^2: cumulant 0.9374 exact 0.9374
t=0.20  R: cumulant 0.984309 exact 0.984316   xi^2: cumulant 0.7818 exact 0.7824
t=1.00  R: cumulant 0.674467 exact 0.677579   xi^2: cumulant 0.5328 exact 0.5771
```

The dynamics modules treat the conservative case as a quantum model:
two-level emitters (spin one-half) with equal all-to-all exchange
coupling and spread detunings, with no damping. The **cumulant**
solver follows the average of each emitter group plus the pair
correlations between emitters, and drops higher correlations. That
makes it fast for large numbers of emitters, but it is an
approximation. For small groups `full_exact` solves the full quantum
problem by exact diagonalisation (computing the quantum states of the
whole group directly, which is only affordable for a few emitters).
The two agree at short times and drift apart later, as a truncation
should. `xi^2` is the **Wineland spin-squeezing parameter**:
1 for uncorrelated spins, below 1 when the spins are entangled in a way
that improves phase measurements.

## 10. Are the data consistent with the power law?

```python
import numpy as np
from lockkernel import fit_branch

# Conservative spins on a Lorentzian line of FWHM 1: chi_c = 1/2 and,
# exactly, R = eps/(1+eps). 14 points from eps = 1e-4, 1 % seeded noise.
rng = np.random.default_rng(4)
for eps_max in (0.01, 0.1, 0.5):
    eps = np.geomspace(1e-4, eps_max, 14)
    r = eps / (1 + eps) * np.exp(rng.normal(0.0, 0.01, eps.size))
    fit = fit_branch(0.5 * (1 + eps), r, sigma_r=0.01 * r,
                     reference="illustrative: closed form + 1 % noise")
    print(f"eps up to {eps_max:4}: beta = {fit.beta:.4f} +- {fit.sigma_beta:.4f}, "
          f"chi2 = {fit.chi2:5.1f} for {fit.dof} dof, p = {fit.p_value:.2g}")
```

```
eps up to 0.01: beta = 1.0001 +- 0.0037, chi2 =  11.1 for 11 dof, p = 0.44
eps up to  0.1: beta = 0.9833 +- 0.0019, chi2 =  48.3 for 11 dof, p = 1.3e-06
eps up to  0.5: beta = 0.9546 +- 0.0014, chi2 = 584.2 for 11 dof, p = 3.4e-118
```

The true exponent is 1. When the points reach far above the threshold,
the branch bends away from the power law, and the fit returns a biased
exponent with a small error bar: 0.9833 +- 0.0019 is 9 error bars from
1. The error bar alone does not show this. The chi-square test does.
When `sigma_r` is given, `fit_branch` also returns `chi2` (the weighted
sum of squared misfits in `log R`), its degrees of freedom `dof`
(points minus 3) and `p_value`, the chance of a misfit at least this
large if the law and the stated errors were right. A very small
`p_value` means one of the two is wrong: drop the points farthest from
the threshold, or check `sigma_r`. Without `sigma_r` the scatter of the
points sets the error scale, so there is nothing to test, and `chi2`
and `p_value` are `None`.

## 11. Errors in the couplings, and calibration

```python
import numpy as np
from lockkernel import fit_branch, with_calibration

# Stand-in measurement: R = 0.65 eps^(2/3) above chi_c = 0.5, at 14
# recorded couplings. Each true coupling differs from the recorded one by
# a seeded error of 5e-6 (a tenth of the distance to the threshold at the
# first point), and R carries 1 % seeded noise.
rng = np.random.default_rng(2)
chi = 0.5 * (1 + np.geomspace(1e-4, 1e-1, 14))
sigma_chi = np.full(chi.size, 5e-6)
chi_true = chi + rng.normal(0.0, 1.0, chi.size) * sigma_chi
r = 0.65 * (chi_true / 0.5 - 1) ** (2 / 3) * np.exp(rng.normal(0.0, 0.01, chi.size))

ref = "illustrative: power law + seeded noise"
plain = fit_branch(chi, r, ref, sigma_r=0.01 * r)
full = fit_branch(chi, r, ref, sigma_r=0.01 * r, sigma_chi=sigma_chi)
for name, f in (("errors of R only:", plain), ("errors of R and chi:", full)):
    print(f"{name:20s} beta = {f.beta:.4f} +- {f.sigma_beta:.4f}, "
          f"chi_c = {f.chi_c:.7f} +- {f.sigma_chi_c:.1e}, p = {f.p_value:.2g}")

# The couplings share a 2 % calibration uncertainty, R a 5 % one:
cal = with_calibration(full, chi_scale_rel=0.02, r_scale_rel=0.05)
print(f"with calibration:    chi_c +- {cal.sigma_chi_c:.1e}, "
      f"A = {cal.amplitude:.3f} +- {cal.sigma_amplitude:.3f}, "
      f"beta +- {cal.sigma_beta:.4f} (unchanged)")
```

```
errors of R only:    beta = 0.6698 +- 0.0020, chi_c = 0.4999987 +- 1.2e-06, p = 0.00051
errors of R and chi: beta = 0.6658 +- 0.0026, chi_c = 0.5000034 +- 3.7e-06, p = 0.15
with calibration:    chi_c +- 1.0e-02, A = 0.649 +- 0.033, beta +- 0.0026 (unchanged)
```

Near the threshold `R` rises steeply with the coupling, so a small
error in the coupling moves `R` a lot: by `beta sigma_chi / (chi -
chi_c)` in `log R`. Pass the coupling errors as `sigma_chi` and
`fit_branch` adds this term to each point's error (to first order, and
repeats the fit until the weights settle). Here, without it, the error
bars are too small and the chi-square test says so (`p = 0.00051`).
With it the fit is consistent (`p = 0.15`) and the exponent lands within
its error bar of 2/3. `fit_branch` refuses `sigma_chi` larger than a
quarter of `chi - chi_c` at any point, where first order is not enough.

`with_calibration` adds the uncertainty of an overall scale factor: one
common to all couplings (for example the conversion of a laser power
into `chiN`), and one common to all `R` (for example a detection
efficiency). Scaling every coupling scales the fitted threshold by the
same factor and leaves `beta` and `A` exactly as they were; scaling
`R` scales only `A`. So the two calibrations add to the error bars of
`chi_c` and `A` in quadrature, and the exponent is immune to both. The
tests check both statements by refitting scaled data.

## 12. A Voigt line, the branch at a set coupling, and the power-law range

```python
import mpmath as mp
from lockkernel.lineshapes import voigt
from lockkernel.kernels import conservative, kuramoto
from lockkernel.parametric import (threshold, amplitude, branch_at_coupling,
                                   local_exponent, eps_window)

line = voigt(fwhm_gauss=1.0, fwhm_lorentz=0.3)   # Gaussian and Lorentzian FWHM
print("threshold, conservative:", mp.nstr(threshold(line, conservative()), 10))
print("threshold, Kuramoto:    ", mp.nstr(threshold(line, kuramoto()), 10))
print("amplitude A, conservative:", mp.nstr(amplitude(line), 10))

# What R does the Kuramoto model give at 1 % above its threshold?
chi = 1.01 * threshold(line, kuramoto())
chiN, R, eps, Omega = branch_at_coupling(line, kuramoto(), chi)
print(f"at chiN = {mp.nstr(chiN, 8)}: R = {mp.nstr(R, 8)}, eps = {mp.nstr(eps, 8)}")
print("local exponent there:", mp.nstr(local_exponent(line, kuramoto(), Omega)[1], 8))

# How far above the threshold is the branch a power law (slope within 1 %)?
eps_max, _ = eps_window(line, kuramoto(), rel_tol=0.01)
print("power law within 1 % up to eps =", mp.nstr(eps_max, 4))
```

```
threshold, conservative: 0.4397423632
threshold, Kuramoto:     0.8794847264
amplitude A, conservative: 1.415383889
at chiN = 0.88827957: R = 0.15528283, eps = 0.01
local exponent there: 0.49058262
power law within 1 % up to eps = 0.005279
```

Real inhomogeneous lines are often Voigt lines: a Gaussian spread of
frequencies, each with its own Lorentzian width. `voigt` takes the two
full widths at half maximum. For the conservative kernel its branch is
known in closed form (`G` is the same Voigt function at the Lorentzian
half width plus `Omega`), and the tests hold the package to it.

The theory half gives the branch as a function of the locking bandwidth
`Omega`. In the lab you set the coupling instead.
`branch_at_coupling(line, kernel, chiN)` finds the branch point at a
given coupling and returns `(chiN, R, eps, Omega)`; `branch_at_eps` does
the same for a given `eps`, which keeps full precision right at the
threshold. Both assume a smooth (continuous) onset and refuse
couplings at or below the threshold.

`local_exponent(line, kernel, Omega)` returns `eps` and the exact local
slope `d log R / d log eps` at that point, computed from `dG/dOmega`
(no finite differences). Near the onset it tends to `beta`; farther up
the branch bends. `eps_window` finds where the slope first differs from
`beta` by `rel_tol`. Points below that `eps` see a local slope within
`rel_tol` of `beta`, so a power-law fit there is biased by less than
that. Here the Kuramoto branch is within 1 % of `beta = 1/2` only up to
`eps = 0.0053`. Choose the measured range from it, then the number of
points from `plan_fit` (tutorial 2 does both).

## 13. Coupling errors in the whole-branch fit

```python
import numpy as np
import mpmath as mp
from lockkernel import fit_exact_branch
from lockkernel.lineshapes import lorentzian
from lockkernel.kernels import kuramoto
from lockkernel.parametric import branch_table

# Kuramoto kernel on a Lorentzian line of FWHM 1: chiN_c = 1 and, exactly,
# R = sqrt(eps/(1+eps)) (example 7). The coupling is recorded in volts, with
# chiN = k * volts and k = 0.0025 per volt, so the threshold is 400 V. Each
# true coupling differs from the recorded one by a seeded error sigma_chi (a
# tenth of the distance to the threshold at the first point), and R carries
# 1 % seeded noise.
mp.mp.dps = 15
table = branch_table(lorentzian(1.0), kuramoto(), 1e-4, 1.0, rel_tol=1e-7)
k = 2.5e-3
volts = (1 + np.geomspace(1e-3, 0.5, 12)) / k
sigma_chi = np.full(volts.size, 0.1 * (volts[0] - 1 / k))
rng = np.random.default_rng(1)
eps = k * (volts + rng.normal(0.0, 1.0, volts.size) * sigma_chi) - 1
r = np.sqrt(eps / (1 + eps)) * np.exp(rng.normal(0.0, 0.01, volts.size))

ref = "illustrative: closed-form branch + seeded noise"
for name, sx in (("errors of R only:", None), ("errors of R and chi:", sigma_chi)):
    f = fit_exact_branch(volts, r, ref, table, sigma_r=0.01 * r, sigma_chi=sx)
    print(f"{name:20s} threshold = {f.chi_c:.3f} +- {f.sigma_chi_c:.3f} V, "
          f"chi2 = {f.chi2:4.1f} for {f.dof} dof, p = {f.p_value:.2g}")
```

```
errors of R only:    threshold = 399.989 +- 0.007 V, chi2 =  6.7 for 11 dof, p = 0.82
errors of R and chi: threshold = 399.993 +- 0.022 V, chi2 =  4.4 for 11 dof, p = 0.96
```

Example 11 showed why coupling errors matter near the threshold, for
the power law of `fit_branch`. Since 1.6.0 `fit_exact_branch` takes
them too, as `sigma_chi`. To first order an error in a coupling moves
`log R` by `b(eps) sigma_chi / (chi - chi_c)`, where `b(eps)` is the
local slope `d log R / d log eps` of the branch, read off the table.
Near the threshold `b` is `beta`, and this is the term of example 11.
Each point's error grows by this term, and the fit is repeated until
the weights settle.

Here both fits pass the chi-square test, but the error bar of the
threshold is three times larger with `sigma_chi`. The smaller one is
wrong. Over 300 seeded data sets in the tests (with the `R` scale
fitted as well), the threshold fitted without `sigma_chi` scatters by
about 4.6 times the error bar it reports, and its chi-square test
catches this in only 60 % of them. With `sigma_chi` the error bar
matches the scatter within 7 %, and 5 % of the p-values fall below
0.05, as they should. Coupling errors larger than a quarter of
`chi - chi_c` are refused, as in `fit_branch`. An error shared by all
couplings is a scale factor, which the fitted `k` already absorbs.

## 14. A Voigt line in the dynamics

```python
import numpy as np
import mpmath as mp
from lockkernel.lineshapes import voigt
from lockkernel.kernels import conservative
from lockkernel.parametric import threshold, branch_at_coupling
from lockkernel.ensemble import build_system
from lockkernel.cumulant import evolve_meanfield

line = voigt(fwhm_gauss=1.0, fwhm_lorentz=0.3)     # the line of example 12
dist = line.frozen                                 # new in 1.6.0
print(f"P(|delta| > 10) = {2 * dist.sf(10.0):.6e}, quartile {dist.ppf(0.75):.6f}")

# Mean-field dynamics of 1e10 emitters at twice the threshold coupling.
chiN = 2 * float(threshold(line, conservative()))
sysm = build_system(line, 1e10, chiN, M_core=400, M_tail=24, delta_max=2600.0)
t = np.linspace(0.0, 300.0, 500)
s, _ = evolve_meanfield(sysm, 300.0, t_eval=t)
# the far detuned classes precess freely; add their part of R by hand
free = 0.5 * np.exp(1j * np.outer(sysm.spec_delta, t))
R = 2 * np.abs(sysm.n @ s + sysm.spec_n @ free) / sysm.N
print(f"{sysm.M} classes, {sysm.K} free; mean R over the second half: {R[t > 150].mean():.4f}")
print("exact branch at this coupling:", mp.nstr(branch_at_coupling(line, conservative(), chiN)[1], 4))
```

```
P(|delta| > 10) = 9.565888e-03, quartile 0.380434
448 classes, 16 free; mean R over the second half: 0.6278
exact branch at this coupling: 0.6283
```

Since 1.6.0 a Voigt line has a floating-point distribution,
`line.frozen`, a `VoigtDistribution` with `pdf`, `cdf`, `sf` and
`ppf`. So `class_table` and `build_system` can turn it into detuning
classes for the dynamics, as they do for the other lines. Each `sf`
value is one numerical integral of SciPy's `voigt_profile`, written so
that the far tail keeps its relative precision. The tests hold it to
the convolution of the Gaussian density with the Cauchy distribution
(computed separately at 30 digits) to 1e-13, out to 1e8 widths. The
mean-field run settles, within its residual oscillation, on the `R`
that the exact branch gives at this coupling. The tests hold the two
within 5e-3 at 2 and 3 times the threshold, as for the Lorentzian line
(observed 5e-4 and 1e-5). A class table with 800 core classes takes
about a second to build.

## 15. Precision beyond 20 digits, and far above the line width

```python
import mpmath as mp
from lockkernel.lineshapes import lorentzian, gaussian
from lockkernel.kernels import conservative
from lockkernel.parametric import amplitude, G_of_Omega

# The amplitude beyond 20 digits: 1 on a Lorentzian line, pi/2 on a Gaussian one.
mp.mp.dps = 50
print("A - 1      =", mp.nstr(amplitude(lorentzian(1.0)) - 1, 3))
print("A/(pi/2)-1 =", mp.nstr(amplitude(gaussian(1.0)) / (mp.pi / 2) - 1, 3))

# Far above the line width: G = 1/(1/2 + Omega) on a Lorentzian line of FWHM 1.
mp.mp.dps = 15
for Omega in ("1e9", "1e12", "1e15"):
    Om = mp.mpf(Omega)
    err = G_of_Omega(lorentzian(1.0), conservative(), Om) * (mp.mpf(1) / 2 + Om) - 1
    print(f"Omega = {Omega}: relative error of G {mp.nstr(err, 2)}")
```

```
A - 1      = -2.67e-51
A/(pi/2)-1 = -1.34e-51
Omega = 1e9: relative error of G -2.2e-16
Omega = 1e12: relative error of G -2.2e-16
Omega = 1e15: relative error of G -2.2e-16
```

Two corrections of 1.7.0. `c_coefficient`, and so `amplitude`, leaves
out the first 1e-20 line widths of its integral, where the integrand
cancels badly. Up to 1.6.0 that piece was simply dropped, so the
amplitude was good to about 20 digits however high `mp.dps` was set (at
50 digits the first line printed `1.27e-20`). Next to the center the
integrand is `p''(0)/2` to a relative `1e-40`, so the piece is now added
in closed form, and the amplitude is good to about 60 digits.

Far above the line width, `G(Omega)` falls like `1/Omega`, and part of
its integral spans many decades. Up to 1.6.0 that part was taken on a
linear scale, and mpmath's quadrature, which stops on an absolute error
estimate, was not told how small the result is. On this line the
relative error of `G` was `-3.2e-13`, `-3.2e-10` and `0.023` at the
three `Omega` above. Now that part is integrated in `log(u)` and scaled
to order one, and `G` keeps the working precision out to at least
`Omega = 1e30`. Nothing changes for `Omega` up to the line width, where
the onset is.

## 16. Lines whose top is not rounded

```python
import math
import mpmath as mp
from lockkernel import kernel_tail_from_beta
from lockkernel.lineshapes import bimodal_gaussian, box
from lockkernel.kernels import kuramoto, power_tail, predicted_beta
from lockkernel.parametric import extract_beta

mp.mp.dps = 20
# Two Gaussian peaks exactly two widths apart: p(0) - p(d) ~ d^4 at the center.
line = bimodal_gaussian(2.0)
for kern in (kuramoto(), power_tail(4.0), power_tail(2.5)):
    beta = extract_beta(line, kern, [-3, -4, -5, -6])[-1]
    print(f"{kern.name:9s} branch {mp.nstr(beta, 8)}, "
          f"predicted {predicted_beta(kern.tail, center_order=4):.6f}")

# A flat-topped (box) line: beta = 1/(s-1) also beyond s = 3.
beta = float(extract_beta(box(1.0), power_tail(5.0), [-3, -4, -5, -6])[-1])
print(f"box line, s = 5: beta = {beta:.8f}")
s, s_err = kernel_tail_from_beta(beta, 0.002, center_order=math.inf)
print(f"kernel tail from beta: s = {s:.3f} +- {s_err:.3f}")
try:
    kernel_tail_from_beta(beta, 0.002)        # the rounded-top default
except ValueError as err:
    print("rounded top refuses:", str(err).split(", which")[0])
```

```
kuramoto  branch 0.25, predicted 0.250000
power4    branch 0.33333359, predicted 0.333333
power2.5  branch 0.66666666, predicted 0.666667
box line, s = 5: beta = 0.25000000
kernel tail from beta: s = 5.000 +- 0.032
rounded top refuses: beta = 0.25 +- 0.002 lies significantly below 1/2
```

The rule `beta = 1/(s-1)` or `1/2` assumes a line with a rounded top,
`p(0) - p(delta) ~ delta^2` at the center. The same argument works for
any power `n` in `p(0) - p(delta) ~ |delta|^n`: the kernel's tail wins
while `s < n + 1`, and the center of the line wins beyond, so

`beta = 1/(s-1)` for `1 < s < n+1`, and `beta = 1/n` for `s >= n+1`.

`predicted_beta` and `kernel_tail_from_beta` take this power as
`center_order` (new in 1.7.0; default 2). Two Gaussian peaks exactly two
widths apart have `n = 4`, since there
`p(delta) = p(0) e^(-delta^2/2) cosh(delta) = p(0) (1 - delta^4/12 + ...)`
(width 1). The exact branch agrees: `1/4` for the Kuramoto kernel, `1/3`
for `s = 4`, and `2/3` for `s = 2.5`, where the tail wins. A box line is
flat around its center (`n = math.inf`): every tail gives
`beta = 1/(s-1)`, here `1/4` for `s = 5`, and with
`center_order=math.inf` the tail can be read back off it. With the
default, a rounded top, a `beta` below 1/2 is refused as before. The
tests also check a line with a cusp at its center (`n = 1`, the Laplace
line `e^-|delta| / 2`).

## 17. Exact tail amplitudes

```python
import mpmath as mp
from lockkernel.lineshapes import gaussian
from lockkernel.kernels import conservative, heterogeneous
from lockkernel.parametric import amplitude_general

mp.mp.dps = 15
# Conservative spins whose coupling weights follow P(k) ~ k^-3.8: the averaged
# kernel falls like C |u|^-1.8, but reaches that only slowly.
ker = heterogeneous(conservative(), degree_exponent=3.8)
v = mp.mpf(10) ** 6
print("W(v) v^s at v = 1e6:", mp.nstr(ker.W(v) * v ** ker.tail, 8))
print("exact tail amplitude C:", mp.nstr(ker.tail_amplitude(), 8))
print("closed form 1.8 pi / (2 sin(0.9 pi)):",
      mp.nstr(mp.mpf("1.8") * mp.pi / (2 * mp.sin(mp.mpf("0.9") * mp.pi)), 8))
print("amplitude A on a Gaussian line:", mp.nstr(amplitude_general(gaussian(1.0), ker), 8))
```

```
W(v) v^s at v = 1e6: 8.581905
exact tail amplitude C: 9.1497666
closed form 1.8 pi / (2 sin(0.9 pi)): 9.1497666
amplitude A on a Gaussian line: 0.55853057
```

`amplitude_general` needs the tail amplitude `C` in `W ~ C |u|^-s`. Up
to 1.6.0 it read `C` off the kernel at `|u| = 10^6`. For this averaged
kernel that value is 6 % low, so `amplitude_general` refused it unless
`C` was passed by hand. For `power_tail(s)` it is low by a relative
`10^(-6 s)`, which made `A` 2.5e-6 off at `s = 1.1`. Since 1.7.0 a
`Kernel` can carry its exact `C` (`tail_amplitude`, a function that
evaluates it at the current precision): 1 for `conservative` and
`power_tail`, and for the averages of `heterogeneous` a closed form or
one integral, `C = a k_min^(eta a) int_0^inf x^(a-1) W(x) dx` with
`a = (gamma-2)/eta` when the spread of coupling strengths sets the tail,
or `a C0 k_min^(eta s0) / (a - s0)` when the base kernel's own tail
`C0 |x|^-s0` does. The tests hold it to closed forms for four base
kernels. The amplitude 0.55853 is the value that 1.3.0's notes give for
this case from the closed-form `C`.

## 18. An offset in the couplings

```python
import numpy as np
from lockkernel import fit_branch, with_calibration

# The power law of example 11 (chi_c = 0.5, beta = 2/3, A = 0.65), 1 % noise.
rng = np.random.default_rng(3)
eps = np.geomspace(1e-4, 1e-1, 14)
r = 0.65 * eps ** (2 / 3) * np.exp(rng.normal(0.0, 0.01, eps.size))
chi = 0.5 * (1 + eps)
ref = "illustrative: power law + seeded noise"

# The same data with every coupling read 0.002 too low (an offset):
for name, x in (("as recorded:", chi), ("offset -0.002:", chi - 0.002)):
    f = fit_branch(x, r, ref, sigma_r=0.01 * r)
    print(f"{name:15s} chi_c = {f.chi_c:.6f}, beta = {f.beta:.6f}, A = {f.amplitude:.6f}")

# The zero of the coupling is known to +- 1e-5:
f = with_calibration(fit_branch(chi, r, ref, sigma_r=0.01 * r), chi_offset=1e-5)
print(f"with the offset error: chi_c +- {f.sigma_chi_c:.1e}, "
      f"A +- {f.sigma_amplitude:.3f}, beta +- {f.sigma_beta:.4f} (unchanged)")
```

```
as recorded:    chi_c = 0.499998, beta = 0.669255, A = 0.656151
offset -0.002:  chi_c = 0.497998, beta = 0.669255, A = 0.654393
with the offset error: chi_c +- 1.0e-05, A +- 0.007, beta +- 0.0020 (unchanged)
```

An offset common to all couplings (the zero of a power meter, say) moves
the fitted threshold by the same amount, and nothing else in
`chi - chi_c`. The reduced coupling `eps = (chi - chi_c)/chi_c` changes
only by a constant factor, which the amplitude takes up:
`A` changes by `((chi_c + d)/chi_c)^beta`, here by the factor 0.99732.
The exponent does not change at all. (Up to 1.6.0 this README said that
an offset changes the exponent. It does not, and the tests check it by
refitting shifted data.) `with_calibration(fit, chi_offset=...)`, new in
1.7.0, adds the uncertainty of such an offset: to `chi_c` directly and to
`A` as `A beta chi_offset / chi_c`, in quadrature with the rest.

## 19. Hysteresis in the dynamics of a two-peaked line

```python
import numpy as np
import mpmath as mp
from lockkernel.lineshapes import bimodal_gaussian
from lockkernel.kernels import conservative
from lockkernel.parametric import G_of_Omega
from lockkernel.ensemble import build_system
from lockkernel.cumulant import evolve_meanfield

line = bimodal_gaussian(4.0)     # example 8: hysteresis from chiN = 3.4934 to 5.8956
dist = line.frozen               # new in 1.7.0
print(f"P(|delta| > 5) = {2 * dist.sf(5.0):.6e}, quartile {dist.ppf(0.75):.6f}")

# Mean-field dynamics of 1e10 emitters, all starting in phase, below the threshold.
sysm = build_system(line, 1e10, 4.5, M_core=400, M_tail=24, delta_max=2000 * line.scale)
t = np.linspace(0.0, 600.0, 500)
s, _ = evolve_meanfield(sysm, 600.0, t_eval=t)
free = 0.5 * np.exp(1j * np.outer(sysm.spec_delta, t))
R = 2 * np.abs(sysm.n @ s + sysm.spec_n @ free) / sysm.N
print(f"chiN = 4.5: mean R over the second half {R[t > 300].mean():.4f}")

# The upper branch of the exact solution at the same coupling
mp.mp.dps = 15
chi = lambda o: 1 / G_of_Omega(line, conservative(), o)
Om = mp.findroot(lambda o: chi(o) - 4.5, (2, 9), solver="anderson")
print("upper branch at chiN = 4.5: R =", mp.nstr(Om / chi(Om), 4))
```

```
P(|delta| > 5) = 1.349898e-03, quartile 2.000079
chiN = 4.5: mean R over the second half 0.7202
upper branch at chiN = 4.5: R = 0.7218
```

Since 1.7.0 `bimodal_gaussian` has a floating-point distribution,
`line.frozen`, a `BimodalDistribution` with `pdf`, `cdf`, `sf` and
`ppf`, so the two-peaked line can be turned into detuning classes for
the dynamics. Its tail is the sum of SciPy's normal tails, and the
tests hold it to the closed form with `erfc` (computed by mpmath) out to
37 widths. Example 8 found that this branch folds: between
`chiN = 3.4934` and the threshold 5.8956 there is a synchronized state
as well as the unsynchronized one. Started with every spin in phase, the
mean-field dynamics at `chiN = 4.5`, below the threshold, stays
synchronized and settles, within its residual oscillation, on the upper
branch of the exact solution. The tests hold the two within 5e-3 here
and at `chiN = 7` (measured 1.6e-3 and 3e-5).

## 20. The oscillators themselves: simulation against the exact branch

```python
import math
from lockkernel import kernels, lineshapes, parametric
from lockkernel.simulate import kuramoto_sweep

# 5000 Kuramoto oscillators, natural frequencies at the quantiles of the line
lor = lineshapes.lorentzian(1.0)       # half width 1/2: K_c = 1 exactly
s = kuramoto_sweep(lor, [1.5, 2.0, 3.0], n=5000, t_max=150.0, dt=0.05)
for k, r, sd in zip(s["coupling"], s["r_mean"], s["r_std"]):
    print(f"Lorentzian K = {k:.1f}: simulated R = {r:.4f} +/- {sd:.4f}, "
          f"exact sqrt(1 - 1/K) = {math.sqrt(1 - 1 / k):.4f}")

gau = lineshapes.gaussian(1.0)
kc = float(parametric.threshold(gau, kernels.kuramoto()))
s = kuramoto_sweep(gau, [1.2 * kc, 1.5 * kc], n=5000, t_max=150.0, dt=0.05)
for k, r in zip(s["coupling"], s["r_mean"]):
    exact = parametric.branch_at_coupling(gau, kernels.kuramoto(), k)[1]
    print(f"Gaussian K = {k / kc:.1f} K_c: simulated R = {r:.4f}, "
          f"exact branch {float(exact):.4f}")
```

```
Lorentzian K = 1.5: simulated R = 0.5772 +/- 0.0058, exact sqrt(1 - 1/K) = 0.5774
Lorentzian K = 2.0: simulated R = 0.7072 +/- 0.0048, exact sqrt(1 - 1/K) = 0.7071
Lorentzian K = 3.0: simulated R = 0.8165 +/- 0.0035, exact sqrt(1 - 1/K) = 0.8165
Gaussian K = 1.2 K_c: simulated R = 0.6623, exact branch 0.6626
Gaussian K = 1.5 K_c: simulated R = 0.8498, exact branch 0.8497
```

New in 1.8.0. `lockkernel.simulate` integrates the Kuramoto model for a
finite population, so the exact theory can be checked against the
dynamics it describes. For a Lorentzian line the infinite-population
answer is the closed form `R = sqrt(1 - K_c/K)`; for a Gaussian line it
is the exact branch of `lockkernel.parametric` with the `kuramoto()`
kernel. With 5000 oscillators the simulated order parameter agrees with
both to about 3e-4, inside its own scatter over time. The tests repeat
this with 2000 and 4000 oscillators, check that all-to-all coupling
through an adjacency matrix gives the same phases as the mean-field
sum, that the free rotation is exact, and that the error falls 2^4
times per halving of the step.

