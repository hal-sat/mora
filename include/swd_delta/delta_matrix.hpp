// Secular function of Rayleigh waves by the fast delta-matrix algorithm of
// Buchen and Ben-Hador (1996, Geophys. J. Int. 124, 869-887).
//
// Unlike the secular functions of the generalized R/T coefficient method, it
// has no pole, and it depends on the vertical wavenumbers of the finite
// layers only through even functions of them, so that it has no branch cut
// other than those of the half-space. Every sign change along the real axis
// is therefore a root, and the number of roots in a region of the complex
// wavenumber plane can be counted with the argument principle.

#ifndef SWD_DELTA_DELTA_MATRIX_HPP
#define SWD_DELTA_DELTA_MATRIX_HPP

#include "swd_delta/model.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <limits>

namespace swd {

namespace detail {

// cosh(x d), x sinh(x d) and sinh(x d) / x, all multiplied by
// exp(-Re(x) d), as functions of x^2 (they are even in x).
template<typename Scalar>
struct Hyperbolics
{
  Scalar c;
  Scalar xs;
  Scalar s_over_x;
  // Re(x) d, the exponent that was factored out.
  double exponent;
};

inline Hyperbolics<double>
hyperbolics(double x2, double d)
{
  Hyperbolics<double> h;
  if (x2 > 0.0) {
    double const x = std::sqrt(x2);
    double const e = std::exp(-2.0 * x * d);
    double const sh = 0.5 * (1.0 - e);
    h.c = 0.5 * (1.0 + e);
    h.xs = x * sh;
    h.s_over_x = sh / x;
    h.exponent = x * d;
  } else if (x2 < 0.0) {
    double const x = std::sqrt(-x2);
    double const sn = std::sin(x * d);
    h.c = std::cos(x * d);
    h.xs = -x * sn;
    h.s_over_x = sn / x;
    h.exponent = 0.0;
  } else {
    h.c = 1.0;
    h.xs = 0.0;
    h.s_over_x = d;
    h.exponent = 0.0;
  }
  return h;
}

inline Hyperbolics<std::complex<double>>
hyperbolics(std::complex<double> x2, double d)
{
  Hyperbolics<std::complex<double>> h;
  std::complex<double> x = std::sqrt(x2);
  if (x.real() < 0.0) {
    x = -x;
  }
  std::complex<double> const e = std::exp(-2.0 * x * d);
  std::complex<double> const phase =
    std::polar(1.0, x.imag() * d); // exp(x d) exp(-Re(x) d)
  std::complex<double> const sh = 0.5 * phase * (1.0 - e);
  h.c = 0.5 * phase * (1.0 + e);
  h.xs = x * sh;
  if (std::abs(x) * d > 1e-6) {
    h.s_over_x = sh / x;
  } else {
    // sinh(x d) / x = d (1 + (x d)^2 / 6 + ...)
    h.s_over_x = d * (1.0 + x2 * d * d / 6.0) * std::exp(-x.real() * d);
  }
  h.exponent = x.real() * d;
  return h;
}

// Square root with a non-negative real part: the vertical wavenumbers of the
// half-space, for which the wavefield decays with depth. NaN for a real
// negative argument (above the cut-off of the elastic medium).
inline double
decaying_sqrt(double x2)
{
  return x2 > 0.0 ? std::sqrt(x2) : std::numeric_limits<double>::quiet_NaN();
}

inline std::complex<double>
decaying_sqrt(std::complex<double> x2)
{
  std::complex<double> const x = std::sqrt(x2);
  return x.real() < 0.0 ? -x : x;
}

} // namespace detail

// Secular function at the angular frequency omega and the horizontal
// wavenumber k. Its roots are the modes of Rayleigh waves. The value is
// scaled by a smooth positive factor (the exponential growth of the finite
// layers is factored out), which changes neither the roots nor the argument.
//
// Scalar = double: elastic medium and real wavenumber; the value is real, and
// NaN if the phase velocity is not below the S-wave velocity of the
// half-space.
// Scalar = std::complex<double>: complex wavenumber k = omega / c - i alpha
// and complex velocities (time dependence exp(+i omega t)).
template<typename Scalar>
Scalar
secular_function(double omega, Scalar k, Medium<Scalar> const& medium)
{
  size_t const n = medium.size();
  Scalar const k2 = k * k;
  double const omega2 = omega * omega;

  // (k / k_beta)^2 = (beta / c)^2 of every layer.
  auto const beta_over_c_2 = [&](size_t i) {
    return k2 * medium.vs[i] * medium.vs[i] / omega2;
  };

  // Free surface: X = mu^2 (2 t, -t^2, 0, 0, -4, 2 t), t = 2 - (c / beta)^2.
  Scalar const mu0 = medium.rho[0] * medium.vs[0] * medium.vs[0];
  Scalar const t = 2.0 - 1.0 / beta_over_c_2(0);
  std::array<Scalar, 5> x{ 2.0 * t, -t * t, Scalar(0.0), Scalar(0.0),
                           Scalar(-4.0) };
  for (Scalar& v : x) {
    v *= mu0 * mu0;
  }

  for (size_t i = 0; i + 1 < n; ++i) {
    double const d = medium.thickness[i];
    Scalar const gamma2 = k2 - omega2 / (medium.vp[i] * medium.vp[i]);
    Scalar const nu2 = k2 - omega2 / (medium.vs[i] * medium.vs[i]);
    auto const p = detail::hyperbolics(gamma2, d);
    auto const s = detail::hyperbolics(nu2, d);

    double const eps = medium.rho[i + 1] / medium.rho[i];
    Scalar const eta = 2.0 * (beta_over_c_2(i) - eps * beta_over_c_2(i + 1));
    Scalar const a = eps + eta;
    Scalar const a1 = a - 1.0;
    Scalar const b = 1.0 - eta;
    Scalar const b1 = b - 1.0;

    // S wave
    Scalar const s1 = s.xs / k;       // (nu / k) sinh(nu d)
    Scalar const s2 = s.s_over_x * k; // sinh(nu d) / (nu / k)
    Scalar const p1 = s.c * x[1] + s1 * x[2];
    Scalar const p2 = s.c * x[3] + s1 * x[4];
    Scalar const p3 = s2 * x[1] + s.c * x[2];
    Scalar const p4 = s2 * x[3] + s.c * x[4];

    // P wave
    Scalar const r1 = p.xs / k;
    Scalar const r2 = p.s_over_x * k;
    Scalar const q1 = p.c * p1 - r1 * p2;
    Scalar const q2 = p.c * p4 - r2 * p3;
    Scalar const q3 = p.c * p3 - r1 * p4;
    Scalar const q4 = p.c * p2 - r2 * p1;

    // The terms q carry the factor exp(-(Re(gamma) + Re(nu)) d); the term
    // with x[0] must be scaled by it.
    Scalar const x0 = x[0] * std::exp(-(p.exponent + s.exponent));

    Scalar const y1 = a * q1 + a1 * x0;
    Scalar const y2 = a1 * q2 + a * x0;
    Scalar const z1 = b1 * q1 + b * x0;
    Scalar const z2 = b * q2 + b1 * x0;

    x[0] = b1 * y1 + b * y2;
    x[1] = a * y1 + a1 * y2;
    x[2] = eps * q3;
    x[3] = eps * q4;
    x[4] = b1 * z1 + b * z2;
  }

  // Half-space: only the solutions that decay with depth.
  Scalar const r =
    detail::decaying_sqrt(
      Scalar(k2 - omega2 / (medium.vp[n - 1] * medium.vp[n - 1]))) /
    k;
  Scalar const s =
    detail::decaying_sqrt(
      Scalar(k2 - omega2 / (medium.vs[n - 1] * medium.vs[n - 1]))) /
    k;

  return x[1] + s * x[2] - r * (x[3] + s * x[4]);
}

} // namespace swd

#endif
