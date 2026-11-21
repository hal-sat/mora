#include "swd_delta/response.hpp"

#include <cmath>

namespace swd {

namespace {

using Complex = std::complex<double>;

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

} // namespace swd
