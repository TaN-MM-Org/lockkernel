# Tutorials

Three worked analyses live in [`examples/`](../examples). Each makes a
seeded synthetic measurement with the package's exact branch, analyzes
it the way you would analyze real data, and prints the result with its
uncertainty. Each runs in under about 20 s, and a test checks that
it prints the output below.

## Tutorial 1: conservative or overdamped?

[`examples/tutorial_which_kernel.py`](../examples/tutorial_which_kernel.py).
An ensemble has a measured Voigt line (Gaussian FWHM 1.00 +- 0.02,
Lorentzian FWHM 0.30 +- 0.02) and a measured onset: 12 couplings from
`1e-4` to `1e-2` above the threshold, 1 % noise on `R`, coupling errors
and a 1 % coupling-scale calibration. Is it made of conservative spins
(`beta = 1`, kernel mass `pi`) or overdamped phase oscillators
(Kuramoto, `beta = 1/2`, mass `pi/2`)? The fit gives two independent
answers: the exponent, and the kernel mass `m = 1/(p(0) chi_c)` from
the threshold and the measured line. The amplitude that the Kuramoto
model predicts (`amplitude_curvature`) is a third check.

```
fitted threshold chi_c = 0.879490 +- 0.0088 (with 1 % scale calibration)
fitted exponent  beta  = 0.4957 +- 0.0048, chi2 = 4.3 for 9 dof, p = 0.89
exponent: Kuramoto (1/2) is 0.9 sigma off, conservative (1) is 104 sigma off
kernel tail refused: beta = 0.4957 +- 0.004827 is consistent with 1/2, which identifies only the CLASS s >= 3
line center p(0) = 0.72386 +- 0.016
kernel mass m = 1/(p(0) chi_c) = 1.571 +- 0.038
mass: Kuramoto (pi/2 = 1.571) is 0.00 sigma off, conservative (pi = 3.142) is 41 sigma off
amplitude: fitted A = 1.5224 +- 0.0421, Kuramoto prediction 1.5676 (1.1 sigma)
```

## Tutorial 2: plan, measure, read off the kernel tail

[`examples/tutorial_plan_and_fit.py`](../examples/tutorial_plan_and_fit.py).
Conservative spins on a Lorentzian line. `eps_window` gives the range of
`eps` where the branch is a power law within 1 %, and `points_for_fit`
the number of couplings for an error bar of 0.007 on `beta` at 2 %
noise. The exact branch at those couplings (`branch_at_coupling`), with
seeded noise, is fitted, and the kernel tail `s = 1 + 1/beta` is read
off. For contrast, the same number of points spread up to `eps = 0.5`
gives a biased exponent, and the chi-square test flags it.

```
plan: power law within 1 % up to eps = 0.0101 (closed form 0.0101)
plan: 16 points for beta +- 0.007 (planned error bar 0.00700)
fit inside the window:  beta = 1.0012 +- 0.0070, chi2 = 5.9 for 13 dof, p = 0.95
kernel tail s = 2.00 +- 0.01 (conservative spins: s = 2)
fit up to eps = 0.5:    beta = 0.9554 +- 0.0027, chi2 = 180.7 for 13 dof, p = 1.2e-31
```

## Tutorial 3: the whole branch, a model test and the coupling calibration

[`examples/tutorial_whole_branch.py`](../examples/tutorial_whole_branch.py)
(new in 1.5.0). Overdamped oscillators (Kuramoto kernel) with a
Gaussian spread of natural frequencies. The coupling is recorded as a
drive voltage, and the factor `k` that turns volts into `chiN` is not
known. The synthetic data are 12 points from `eps = 0.002` to
`eps = 0.5`, with 1 % noise on `R`. The power law of `fit_branch`
holds only near the threshold, so over this range it gives a biased
exponent, and its chi-square test rejects it. `branch_table` and
`fit_exact_branch` fit the exact branch of a model to all the points,
with `k` free. Of two candidate lines, the Gaussian one fits and the
Lorentzian one is rejected (`p = 0` means a probability below the
smallest floating-point number). The accepted model then gives `k`, the
threshold in volts and, with the `R` scale free as well, a check of
the `R` calibration.

```
power law, all 12 points: beta = 0.4115 +- 0.0024, chi2 = 276.4 for 9 dof, p = 2.6e-54
exact branch, Kuramoto kernel, Gaussian line:   chi2 = 9.9 for 11 dof, p = 0.54
exact branch, Kuramoto kernel, Lorentzian line: chi2 = 16065.0 for 11 dof, p = 0
coupling scale k = 0.037101 +- 0.000001 per volt (true 0.0371)
threshold chi_c = 18.2653 +- 0.0005 V (true 18.2658 V)
with the R scale free: q = 1.0005 +- 0.0035, threshold 18.2654 +- 0.0006 V
```

The shape of `R(eps)` depends only on the shape of the line, not on its
width, so the model test does not need the width. The width enters
only `k` (through the model's threshold `1/(p(0) m)`); here it is taken
as measured separately. Since 1.6.0 `fit_exact_branch` also takes
coupling errors (`sigma_chi`, example 13); this tutorial does not use
them.
