# lockkernel

[![PyPI](https://img.shields.io/pypi/v/lockkernel.svg)](https://pypi.org/project/lockkernel/) [![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.22829483-blue)](https://doi.org/10.5281/zenodo.22829483) [![tests](https://github.com/TaN-MM-Org/lockkernel/actions/workflows/ci.yml/badge.svg)](https://github.com/TaN-MM-Org/lockkernel/actions)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

`lockkernel` is a Python package about **synchronization**: many
oscillators, each with a slightly different natural frequency, start to
move in step once the coupling between them is strong enough. Below a
certain coupling (the **threshold**) nothing happens; above it, a
collective motion appears and grows. The package answers the questions
one asks about that onset:

- At what coupling does synchronization start?
- How fast does it grow above that point? Near the threshold the growth
  follows a power law, and the power is called the **exponent**
  (`beta`).
- Is the onset smooth, or does the system jump and show hysteresis
  (a first-order onset)?
- Given a **measured** onset, from an experiment or a simulation, what
  are the threshold and the exponent, with error bars? What does the
  exponent say about the system? How many measurements does a target
  error bar need?

Since 1.8.0 it also simulates the oscillators themselves
(`lockkernel.simulate`: the Kuramoto model for a finite population,
all-to-all or on a network), so the exact theory can be checked
against the dynamics.

It has two halves. The **theory half** computes the onset exactly from
two inputs: the spread of natural frequencies, and the **locking
kernel**, a function that says how strongly an oscillator follows the
group depending on how far its own frequency is from the group's. The
collective motion must be the one the oscillators themselves produce
(the "self-consistency condition"), and one substitution turns that
condition into an exact formula (a "parametric solution") for any
frequency spread and any kernel. The exponent depends only on how fast
the kernel falls off far from its center (its **tail**).

The **lab half** (`lockkernel.measured`) works the other way round. It
fits measured points for the threshold and the exponent, reads the
kernel's tail back off the exponent, and plans how many points a
target error bar costs. It also:

- tests whether the data agree with the power law at their stated
  noise;
- carries the uncertainties of the measured couplings, and of a
  calibration scale and offset, into the error bars;
- fits a measured onset over its whole range with the exact solution
  of a model, not only near the threshold, which tests the model and
  calibrates the coupling scale;
- says, for a model, what `R` you get at the coupling you set, and how
  far above the threshold the power law still holds.

The exact solution covers smooth lines, flat-topped and two-peaked
lines and Voigt lines, and keeps its precision far above the line
width.

When the data cannot support the number asked for, it stops with an
error message that says why, rather than returning a number that looks
fine but is not.

## Install

```
pip install lockkernel
```

It needs Python 3.9 or newer, NumPy 1.22 or newer, SciPy 1.8 or newer
and mpmath 1.2 or newer, and nothing else.

Units and conventions are listed in [the guide](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/guide.md).

## A first look

**1. Threshold and exponent from the theory**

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

More in [the examples](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/examples.md).

## Where to read on

- [Examples](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/examples.md): 19 short examples, each with the output it prints.
- [Tutorials](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/tutorials.md): complete analyses, from data to a result with error bars.
- [Words, units and conventions](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/guide.md): the terms used here, explained in plain words, and every unit and sign convention.
- [What is in the package](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/reference.md): every function, grouped by task.
- [How the results are checked](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/checks.md): what each test compares with and how closely, and the mistakes fixed in earlier versions.
- [Limits](https://github.com/TaN-MM-Org/lockkernel/blob/main/docs/limits.md): when the package refuses an input and why, and what it deliberately does not do.
- [CHANGELOG](https://github.com/TaN-MM-Org/lockkernel/blob/main/CHANGELOG.md): what changed in each version.

## Where it comes from

This package is the maintained distribution of the reference
implementation for the locking-kernel universality study
([Tanvir-Mahmud-Mahim/locking-kernel-universality](https://github.com/Tanvir-Mahmud-Mahim/locking-kernel-universality),
concept DOI
[10.5281/zenodo.22696369](https://doi.org/10.5281/zenodo.22696369)),
whose scripts, archived run records and figures remain with the
study. The core modules were carried over unchanged in v1.1.0 (1.1.1
changes only `c_coefficient`; 1.2.0 changes how `G`, `eps` and the
fold are computed, and adds `amplitude_curvature` and
`Kernel.second_moment`; 1.3.0 changes how the kernel mass, the second
moment and `tail_integral` are integrated, and how `class_exact` steps
through time; 1.4.0 changes how `heterogeneous` averages the kernel,
fixes the scale of `bimodal_gaussian` and the free classes of
`class_table`, and adds `voigt` and the branch tools; 1.5.0 changes how
`tail_integral` treats a line with compact support and how
`full_exact` builds its operators, and adds `branch_table`; 1.6.0 adds
the floating-point distribution of `voigt` and new refusals in
`amplitude_general`, `amplitude_curvature` and `fold_interval`; 1.7.0
changes how `G` is integrated far above the line width, how
`c_coefficient` treats the center of the line and how many guard digits
the Voigt density takes, and adds the floating-point distribution of
`bimodal_gaussian`, the kernels' exact tail amplitudes and the input
checks of `class_table`, `build_system` and `symmetric_exact`); the
`measured` module and the packaging are new here. Copyright as in [NOTICE](NOTICE).

## Citing, support and license

If `lockkernel` helps your work, please cite it with the concept DOI
[10.5281/zenodo.22829483](https://doi.org/10.5281/zenodo.22829483),
which always resolves to the latest release; every release is archived
on Zenodo. [CITATION.cff](CITATION.cff) has the details.

Written and maintained by Tanvir Mahmud Mahim (Department of
Electrical and Electronic Engineering, BRAC University), who reviews
every change and takes the final decision on scope and releases.
Design questions are discussed in the open in issues and pull
requests, and the standing rule of
[CONTRIBUTING.md](CONTRIBUTING.md) binds the maintainer exactly as it
binds contributors: a change that touches the physics arrives with a
test, and a claim arrives with its source.

Support runs through the
[issue tracker](https://github.com/TaN-MM-Org/lockkernel/issues).
Usage questions are welcome alongside bug reports; a docstring that
left a unit or a convention unclear is treated as a documentation
bug, not user error.

Licensed under Apache-2.0. See [LICENSE](LICENSE) and [NOTICE](NOTICE).
