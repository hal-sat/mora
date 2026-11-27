# MoRa

Programs for finding **Mo**des of **Ra**yleigh waves.

MoRa computes the phase velocities, medium responses and ellipticities of
Rayleigh waves in a layered half-space and, for a viscoelastic medium (a
profile with Qp and Qs), their attenuation coefficients. The modes are the
roots of a delta-matrix secular function, and the number of roots is checked
with the argument principle, so that a missing mode is detected instead of
going unnoticed.

## Method

- **Secular function**: the fast delta-matrix algorithm of Buchen and
  Ben-Hador (1996), written for a complex wavenumber and complex velocities.
  It has no pole, and it has no branch cut other than those of the
  half-space. Every sign change on the real axis is therefore a root, and
  the roots inside a closed path can be counted.
- **Elastic medium**: sign changes between samples whose density follows the
  number of modes predicted after Fan et al. (2007), refined by the TOMS 748
  algorithm. The roots are then counted along a path around the real axis;
  if the count is larger than the number of roots found, the interval is
  bisected by counts until the missing roots (typically two modes that
  almost touch each other) are isolated.
- **Viscoelastic medium**: the roots `k = omega / c - i alpha` are searched
  for in the region

  ```
  Re(omega / beta_N) < Re(k) < omega / (0.8 min Re(beta)),
  -0.01 < alpha / Re(k) < max attenuation ratio (0.3 by default),
  ```

  where `beta_N` is the complex S-wave velocity of the half-space. Newton
  iterations start from the roots of the previous frequency and from the
  roots of the elastic medium; the roots in the region are then counted, and
  the region is divided until all of them are found. A root therefore does
  not need an elastic counterpart, and modes that cross each other are found
  independently.

- **Medium response**: the response of the free surface to a traction is
  the ratio of minors that are propagated from the half-space to the surface
  by the compound-matrix method of Dunkin (1965); the medium response of a
  mode is its residue, which is evaluated from the derivative of the secular
  function at the root.
- **Ellipticity**: the residue has the rank one, so that the ratio of the
  horizontal to the vertical displacement of a mode at the free surface is
  the ratio of two of the same minors at the root.

The modes are numbered in ascending order of the phase velocity at each
frequency.

## Requirements

- C++20 compiler and CMake 3.16 or later
- Boost (header-only parts of Boost.Math)

## Build

```bash
cmake -S . -B build
```

```bash
cmake --build build -j
```

```bash
ctest --test-dir build
```

The executable is `build/mora`.

## Usage

```bash
build/mora -if demo/OrgM1.profile
```

```bash
build/mora -if demo/OrgM1_viscoelastic.profile
```

```bash
build/mora -if demo/OrgM1_frequency_dependent_q.profile -f0 10
```

The results are written to `<name>_results_mora/` next to the input file
(`-od` changes the directory). The program can be called from any directory.

- `-nfp`: number of frequency intervals `nf`; the frequencies are
  `fmin + (fmax - fmin) / nf * i` for `i = 0` to `nf` (default 250)
- `-lbf`, `-ubf`: `fmin` and `fmax` in Hz (default 0 and 25)
- `-mm`: only the given number of modes with the lowest phase velocities.
  The search is then limited to the part of the range that contains them
- `-nmr`: do not compute the medium responses
- `-ne`: do not compute the ellipticities
- `-el`: ignore Qp, Qs and their exponents, and treat the medium as elastic
- `-f0`: reference frequency in Hz at which Vp, Vs, Qp and Qs of the profile
  are defined; the velocities then depend on the frequency so that the
  medium is causal (see Input). Without it the complex velocities do not
  depend on the frequency. It is required if an exponent of Q is not zero
  (viscoelastic medium only)
- `-mar`: largest `alpha / Re(k)` of the modes that are searched for
  (default 0.3, at which the amplitude falls to about 15 % over one
  wavelength; viscoelastic medium only)
- `--no-verify`: skip the count of the roots of an elastic medium. It is
  several times faster but may miss modes

## Input

One line per layer, from the top; the last line is the half-space. Add Qp
and Qs to every layer for a viscoelastic medium (Q <= 0 means that the
layer is elastic).

```
# Thickness (m), Vp (m/s), Vs (m/s), rho (t/m^3), Qp, Qs
40, 800, 300, 1.5, 10, 10
infty, 1500, 700, 1.8, 30, 30
```

With `-f0` these are the phase velocities and the quality factors at the
reference frequency `f0`, and the model of Kjartansson (1979), in which Q
does not depend on the frequency, gives the velocities at the other
frequencies.

### Frequency-dependent Q

Add the exponents `alpha_Qp` and `alpha_Qs` (between 0 and 1) to every layer
for quality factors that increase with the frequency `f`, nearly as
`Q (f / f0)^alpha_Q`. `-f0` is then required.

```
# Thickness (m), Vp (m/s), Vs (m/s), rho (t/m^3), Qp, Qs, alpha_Qp, alpha_Qs
40, 800, 300, 1.5, 10, 10, 0.5, 0.5
infty, 1500, 700, 1.8, 30, 30, 0, 0.3
```

- The model is the power law of Mueller (1983, his equations 11 and 12)
  for the complex modulus `M = rho v^2` of each wave. With
  `theta0 = arctan(1 / Q)` and `x = (f0 / f)^alpha_Q`,
  `M(f) = M(f0) exp{theta0 [cot(alpha_Q pi / 2) - i] (1 - x)}`.
- The quality factor is `cot(theta0 x)`. It is Q of the profile at `f0`,
  and it follows the power law closely while it is much larger than 1 (for
  Q = 20, `alpha_Q` = 0.7 and `f0` = 1 Hz: 100.3 at 10 Hz and 3.91 at
  0.1 Hz, where the power law gives 100.2 and 3.99).
- The modulus is an analytic function of `i f`, so the medium is causal,
  and it tends to the constant-Q model as the exponent tends to zero. An
  exponent of 0 is the constant-Q model itself: a profile whose exponents
  are all zero gives the same results as one without them.
- Q decreases toward low frequencies and vanishes at
  `f0 (2 theta0 / pi)^(1 / alpha_Q)` (0.0073 `f0` for Q = 20 and `alpha_Q`
  = 0.7). The frequencies must be above the largest of these over the
  layers, which is written to `employed_params.txt`; otherwise the program
  stops with an error.
- Mueller has `1 / Q` where this program has `theta0`. The difference is of
  the order of `Q^-2`; the arctangent makes Q exact at `f0` and the limit of
  a vanishing exponent exact.

## Output

- `Rayl_phvs.csv`: frequency (Hz) followed by the phase velocity of each mode
- `Rayl_attens.csv` (viscoelastic medium only): frequency (Hz) followed by
  the attenuation coefficient (1/m) of each mode
- `Rayl_medium_responses.csv`: frequency (Hz) followed by the absolute value
  of the medium response `A` of each mode for a vertical point force and the
  vertical displacement at the free surface. Its unit follows from those of
  the input: 1/(kPa m) for m, m/s and t/m^3. The power of a mode is
  proportional to `c A^2`, where `c` is its phase velocity
- `Rayl_ellipticities.csv`: frequency (Hz) followed by the ellipticity of
  each mode at the free surface, that is, the ratio of the amplitude of the
  horizontal displacement to that of the vertical one (H/V of the mode). It
  is positive for a prograde and negative for a retrograde particle motion,
  and `inf` where the vertical displacement vanishes
- `Rayl_ellipticity_phases.csv` (viscoelastic medium only): frequency (Hz)
  followed by the deviation, in degrees from -90 to 90, of the phase
  difference between the horizontal and the vertical displacement from a
  quarter of a cycle. With the ellipticity `E` and this angle `phi`, the
  horizontal displacement is `i E exp(i phi)` times the vertical one; `phi`
  is zero for an elastic medium
- `employed_params.txt`: parameters used for the computation

Modes that do not exist at a frequency are written as `nan`. At zero
frequency the phase velocity and the attenuation coefficient of the
fundamental mode are extrapolated from the next two frequencies, and the
other quantities are `nan`. If the number of modes cannot be confirmed at some frequencies,
a warning with their number is printed.

## Library

The same computation is available without files through
`mora::compute_curves()` (`include/mora/curves.hpp`), or per frequency
through `mora::elastic_phase_velocities()`,
`mora::viscoelastic_wavenumbers()`, `mora::medium_response()` and
`mora::ellipticity()`.

## Limitations

- Love waves are not supported.
- The medium response of a viscoelastic medium is the residue at the complex
  root; it has been checked against contour integrals of the surface
  response, but not against another program.
- The ellipticity is that of a single mode. The H/V spectral ratio of
  microtremors also depends on the contributions of the other modes and of
  Love waves, which are not computed.
- For a viscoelastic medium the sign of the ellipticity changes, and the
  phase jumps between 90 and -90 degrees, where the particle motion is
  linear; the ellipticity neither vanishes nor diverges there.
- For a viscoelastic medium, roots with a phase velocity above that of the S
  wave of the half-space, with `alpha / Re(k)` above the limit, or with a
  negative attenuation coefficient are not returned, although they are
  roots of the secular function.
- Qp and Qs, and their exponents, are independent of each other. Nothing
  checks that the attenuation of the bulk modulus that follows from them is
  positive at every frequency.
- The power law of Q is the approximation of Mueller (1983) for a large Q,
  taken as the definition of the medium. Q departs from the power law where
  it is not much larger than 1, and exponents below 0 (Q decreasing with
  the frequency) are not supported.
- The count relies on a path that is sampled finely enough. More than about
  ten roots that are much closer to each other than the predicted mean
  distance could escape it.

## Development

The code was written mainly by Claude Fable 5.2, an AI model of Anthropic,
under the direction of the author.

## License

MoRa is distributed under the MIT License; see `LICENSE`. The expressions of
the compound matrix of a layer follow those of mode-kissing and Computer
Programs in Seismology, both under the MIT License; see
`THIRD_PARTY_NOTICES`.

## References

- Buchen, P. W., and R. Ben-Hador (1996). Free-mode surface-wave
  computations, Geophys. J. Int. 124, 869-887.
- Dunkin, J. W. (1965). Computation of modal solutions in layered, elastic
  media at high frequencies, Bull. Seismol. Soc. Am. 55, 335-358.
- Harkrider, D. G. (1964). Surface waves in multilayered elastic media I,
  Bull. Seismol. Soc. Am. 54, 627-679.
- Herrmann, R. B. (2013). Computer Programs in Seismology: an evolving tool
  for instruction and research, Seismol. Res. Lett. 84, 1081-1088. The
  compound matrix follows the form used in its programs.
- Fan, Y., X. Chen, X. Liu, J. Liu, and X. Chen (2007). Approximate
  decomposition of the dispersion equation at high frequencies and the
  number of multimodes for Rayleigh waves, Chinese J. Geophys. 50, 222-230.
- Kjartansson, E. (1979). Constant Q-wave propagation and attenuation, J.
  Geophys. Res. 84, 4737-4748.
- Mueller, G. (1983). Rheological properties and velocity dispersion of a
  medium with power-law dependence of Q on frequency, J. Geophys. 54, 20-29.
- Pan, L., and X. Chen (2025). Efficient computation of dispersion curves in
  low-velocity-layered half-spaces, Bull. Seismol. Soc. Am. 115, 1381-1391.
  Its program (https://github.com/pan3rock/mode-kissing) was used to check
  the roots of elastic media.
