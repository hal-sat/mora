#include "swd_delta/response.hpp"

#include <cmath>
#include <limits>
#include <numbers>

namespace swd {

namespace {

using Complex = std::complex<double>;

// U(0) / W(0) from the minors at a root; see ellipticity().
template<typename Scalar>
Scalar
ratio_of_minors(Scalar k, std::array<Scalar, 5> const& e)
{
  Scalar const ke2 = k * e[2];
  bool const vertical_dominates = std::abs(e[1]) >= std::abs(ke2);
  Scalar const numerator = vertical_dominates ? ke2 : Scalar(-e[3]);
  Scalar const denominator = vertical_dominates ? e[1] : ke2;
  if (denominator == Scalar(0.0)) {
    // Neither displacement (a root cannot have this) or no vertical one.
    return std::numeric_limits<double>::infinity();
  }
  return numerator / denominator;
}

} // namespace

SurfaceResponse
surface_response(double omega,
                 Complex k,
                 Medium<Complex> const& medium)
{
  std::array<Complex, 5> const e = surface_minors(omega, k, medium);
  double const omega2 = omega * omega;
  SurfaceResponse y;
  y.xx = e[3] / (omega2 * e[0]);
  y.zz = -e[1] / (omega2 * e[0]);
  y.xz = -k * e[2] / (omega2 * e[0]);
  return y;
}

std::complex<double>
medium_response(double omega, Complex k, Medium<Complex> const& medium)
{
  // Res Y_zz = -e[1] / (omega^2 de[0]/dk) at the root of e[0].
  //
  // e[0] is analytic, so that its derivative may be taken in any direction;
  // the imaginary one keeps the points away from the branch points of the
  // half-space, which lie on the real axis next to the modes that have just
  // cut in. The minors vary over a wavenumber of the order of the inverse
  // of the total thickness, which sets the step of the five-point formula.
  double thickness = 0.0;
  for (size_t i = 0; i + 1 < medium.size(); ++i) {
    thickness += medium.thickness[i];
  }
  double const h = 1e-4 / (thickness + 1.0 / std::abs(k));
  Complex const ih{ 0.0, h };

  double exponent = 0.0;
  std::array<Complex, 5> const e = surface_minors(omega, k, medium, &exponent);
  // The minors are returned with a positive factor that is not analytic in
  // k; bring the neighbouring values to the factor at k.
  auto const e0 = [&](Complex kk) {
    double exponent_kk = 0.0;
    Complex const value = surface_minors(omega, kk, medium, &exponent_kk)[0];
    return value * std::exp(exponent_kk - exponent);
  };
  Complex const derivative = (-e0(k + 2.0 * ih) + 8.0 * e0(k + ih) -
                              8.0 * e0(k - ih) + e0(k - 2.0 * ih)) /
                             (12.0 * ih);

  return -k * e[1] / (omega * omega * derivative);
}

double
medium_response(double omega, double c, Medium<double> const& medium)
{
  Medium<Complex> complex_medium;
  complex_medium.vp.assign(medium.vp.begin(), medium.vp.end());
  complex_medium.vs.assign(medium.vs.begin(), medium.vs.end());
  complex_medium.rho = medium.rho;
  complex_medium.thickness = medium.thickness;
  return medium_response(omega, Complex{ omega / c, 0.0 }, complex_medium)
    .real();
}

std::complex<double>
ellipticity(double omega, Complex k, Medium<Complex> const& medium)
{
  return ratio_of_minors(k, surface_minors(omega, k, medium));
}

double
ellipticity(double omega, double c, Medium<double> const& medium)
{
  double const k = omega / c;
  return ratio_of_minors(k, surface_minors(omega, k, medium));
}

Ellipticity
Ellipticity::from(std::complex<double> chi)
{
  // The sense of rotation is the sign of Re chi; with it taken out, the
  // phase lies between -90 and 90 degrees.
  double const sign = std::signbit(chi.real()) ? -1.0 : 1.0;
  Ellipticity result;
  result.ratio = sign * std::abs(chi);
  result.phase = std::atan2(sign * chi.imag(), sign * chi.real()) * 180.0 /
                 std::numbers::pi;
  return result;
}

} // namespace swd
