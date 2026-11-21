# swd_delta

Phase velocities of Rayleigh waves in a layered half-space and, for a
viscoelastic medium (a profile with Qp and Qs), their attenuation
coefficients. The modes are the roots of a delta-matrix secular function,
and the number of roots is checked with the argument principle, so that a
missing mode is detected instead of going unnoticed.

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

The executable is `build/swd_delta`.

## Usage

```bash
build/swd_delta -if demo/OrgM1.profile
```

```bash
build/swd_delta -if demo/OrgM1_viscoelastic.profile
```

The results are written to `<name>_results_delta/` next to the input file
(`-od` changes the directory). The program can be called from any directory.

- `-nfp`: number of frequency intervals `nf`; the frequencies are
  `fmin + (fmax - fmin) / nf * i` for `i = 0` to `nf` (default 250)
- `-lbf`, `-ubf`: `fmin` and `fmax` in Hz (default 0 and 25)
- `-el`: ignore Qp and Qs of the profile and treat the medium as elastic
- `-f0`: reference frequency in Hz at which Vp and Vs of the profile are
  defined; the causal constant-Q model of Kjartansson (1979) is then used.
  Without it the complex velocities do not depend on the frequency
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

## Output

- `Rayl_phvs.csv`: frequency (Hz) followed by the phase velocity of each mode
- `Rayl_attens.csv` (viscoelastic medium only): frequency (Hz) followed by
  the attenuation coefficient (1/m) of each mode
- `employed_params.txt`: parameters used for the computation

Modes that do not exist at a frequency are written as `nan`. At zero
frequency the fundamental mode is extrapolated from the next two
frequencies. If the number of modes cannot be confirmed at some frequencies,
a warning with their number is printed.

## Library

The same computation is available without files through
`swd::compute_curves()` (`include/swd_delta/curves.hpp`), or per frequency
through `swd::elastic_phase_velocities()` and
`swd::viscoelastic_wavenumbers()`.

## Limitations

- The medium response and the relative power of the modes are not computed.
- Love waves are not supported.
- For a viscoelastic medium, roots with a phase velocity above that of the S
  wave of the half-space, with `alpha / Re(k)` above the limit, or with a
  negative attenuation coefficient are not returned, although they are
  roots of the secular function.
- The count relies on a path that is sampled finely enough. More than about
  ten roots that are much closer to each other than the predicted mean
  distance could escape it.

## References

- Buchen, P. W., and R. Ben-Hador (1996). Free-mode surface-wave
  computations, Geophys. J. Int. 124, 869-887.
- Fan, Y., X. Chen, X. Liu, J. Liu, and X. Chen (2007). Approximate
  decomposition of the dispersion equation at high frequencies and the
  number of multimodes for Rayleigh waves, Chinese J. Geophys. 50, 222-230.
- Kjartansson, E. (1979). Constant Q-wave propagation and attenuation, J.
  Geophys. Res. 84, 4737-4748.
- Pan, L., and X. Chen (2025). Efficient computation of dispersion curves in
  low-velocity-layered half-spaces, Bull. Seismol. Soc. Am. 115, 1381-1391.
  Its program (https://github.com/pan3rock/mode-kissing) was used to check
  the roots of elastic media.
