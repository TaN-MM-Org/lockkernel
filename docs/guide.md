# Words, units and conventions

## A short guide to the words used here

- **Detuning** `delta`: how far one oscillator's natural frequency
  is from the center of the group.
- **Line shape** `p(delta)`: the distribution of detunings across
  the group (the name comes from spectroscopy, where it is the shape
  of a spectral line). The package ships a Lorentzian, a Gaussian, a
  Voigt line (a Gaussian convolved with a Lorentzian, new in 1.4.0), a
  Student-t (heavy tails), a box (flat) and a two-peaked Gaussian, and
  you can build your own `LineShape`.
- **Coupling** `chiN`: the coupling per oscillator times the number
  of oscillators. The **threshold** `chiN_c` is the coupling where
  synchronization starts.
- **Order parameter** `R`: how synchronized the group is, from 0 for no
  common motion to 1 for perfect step. It is zero below the threshold.
- **Reduced coupling** `eps = chiN/chiN_c - 1`: the relative
  distance above the threshold. Near the onset `R ~ A eps^beta`, with
  **amplitude** `A` and **exponent** `beta`.
- **Locking bandwidth** `Omega = chiN * R`: the range of detunings
  over which an oscillator follows the group.
- **Locking kernel** `W(u)`: the time-averaged share of an
  oscillator that lines up with the group, as a function of its
  detuning in units of the locking bandwidth, `u = delta/Omega`.
  `W(0) = 1` (an oscillator at the center follows perfectly) and `W`
  is even. Its **mass** `m` is its area, `m = integral W(u) du`. Its
  **tail exponent** `s` describes how fast it falls far out:
  `W ~ |u|^-s`. The package's kernels are:
  - *conservative* `W = 1/(1+u^2)`, for spins with no damping
    (`s = 2`, mass `pi`);
  - *Kuramoto* `W = sqrt(1-u^2)` for `|u| < 1` and 0 outside, for
    overdamped phase oscillators, whose motion is dominated by friction
    (the classic Kuramoto model; no tail at all, mass `pi/2`);
  - the test family `W = 1/(1+|u|^s)`, and a Gaussian kernel;
  - a kernel averaged over a broad, power-law spread of coupling
    strengths between oscillators (`heterogeneous`).
- **The rule that links them** (from the `parametric` module's
  derivation, and tested below): the threshold is
  `chiN_c = 1/(p(0) m)`, and the exponent is
  `beta = 1/(s-1)` for `1 < s < 3` and `beta = 1/2` for `s >= 3` or
  for a kernel with no algebraic tail. So a measured `beta` above 1/2
  names the tail, `s = 1 + 1/beta`, while `beta = 1/2` only says
  "`s >= 3`" and cannot name one value. The value 1/2 needs a line
  with a rounded top at its center (`p''(0) < 0`, true for every
  shipped line except `box`, and `bimodal_gaussian` with its peaks two
  or more widths apart, which has a flat top at exactly two widths and a
  dip beyond). On a line that is flat at the center,
  such as `box`, a tail gives `beta = 1/(s-1)` for every `s > 1`
  (so below 1/2 once `s > 3`), and a kernel with no tail gives a jump
  instead of a power law (see [Limits](limits.md#limits)). Since 1.7.0 the rule
  takes the shape of the top as a parameter (example 16).
- **Order of the onset**: for the conservative kernel, the sign of
  one number `c` (an integral over the line shape) decides it:
  `c > 0` gives a smooth (continuous) onset, `c < 0` a jump with
  hysteresis (first order).
- **Cumulant dynamics**, **Wineland parameter**: terms from the
  quantum-spin half of the package; see
  [What is in the package](reference.md).

## Install and conventions

```
pip install lockkernel
```

It needs Python 3.9 or newer, NumPy 1.22 or newer, SciPy 1.8 or newer
and mpmath 1.2 or newer, and nothing else.

- **Units.** Detunings, line widths, couplings `chiN` and the locking
  bandwidth `Omega` share one frequency unit of your choice (the line
  width is a natural one). In the dynamics modules, time is in the
  inverse of that unit (the Hamiltonian is written with hbar = 1).
- **Precision.** The theory half (`parametric`, `kernels`,
  `lineshapes`) works in mpmath's arbitrary precision and returns
  mpmath numbers. Set the working precision with `mpmath.mp.dps`
  (decimal digits). The reduced coupling `eps` keeps that precision
  however close to the threshold it is (since 1.2.0), so the working
  precision does not need to exceed the number of decades you step
  towards the onset. The lab half and the dynamics work in ordinary
  floating point with NumPy.
- **Line shapes** are normalized probability densities; `lorentzian`
  and `gaussian` take a full width at half maximum, `box` a half
  width, and `voigt` the full widths of its Gaussian and Lorentzian
  parts.
