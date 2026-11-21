// Response of the free surface, and the quantities of a mode that follow
// from its residue.

#ifndef SWD_DELTA_RESPONSE_HPP
#define SWD_DELTA_RESPONSE_HPP

#include "swd_delta/delta_matrix.hpp"
#include "swd_delta/model.hpp"

#include <complex>

namespace swd {

// Surface response Y: (displacement of the free surface) = Y * (traction on
// it), with the amplitudes U, W, T and S defined by u_x = i U, u_z = W,
// tau_zx = i T and tau_zz = S, times exp(i (omega t - k x)). With the
// minors e of surface_minors(),
//   Y_xx = e[3] / (omega^2 e[0]),
//   Y_zz = -e[1] / (omega^2 e[0]),
//   Y_xz = Y_zx = -k e[2] / (omega^2 e[0]).
// Its poles are the modes.
struct SurfaceResponse
{
  std::complex<double> xx, xz, zz;
};

SurfaceResponse
surface_response(double omega,
                 std::complex<double> k,
                 Medium<std::complex<double>> const& medium);

// Medium response A = k Res Y_zz of the mode with the wavenumber k (a root
// of the secular function), for a vertical point force and the vertical
// displacement at the free surface (Harkrider, 1964). The amplitude of the
// vertical displacement at a distance r from a vertical point force F is
// |F| |A| / 2 * sqrt(2 / (pi |k| r)) times exp(-alpha r), so that the power
// of a mode is proportional to c |A|^2. It is real and negative for a mode
// of an elastic medium.
std::complex<double>
medium_response(double omega,
                std::complex<double> k,
                Medium<std::complex<double>> const& medium);

// The same for a mode of an elastic medium with the phase velocity c.
double
medium_response(double omega, double c, Medium<double> const& medium);

// Ellipticity U(0) / W(0) of the mode with the wavenumber k (a root of the
// secular function): the horizontal displacement of the free surface is
// i U(0) / W(0) times the vertical one. The residue of Y at a mode has the
// rank one, so that the ratio is that of its entries,
//   U(0) / W(0) = k e[2] / e[1] = -e[3] / (k e[2]),
// of which the form with the larger denominator is used.
//
// The particle motion is prograde if the real part is positive and
// retrograde if it is negative (-0.68 for a homogeneous half-space with the
// Poisson ratio 0.25). The value is real for an elastic medium (infinite
// where the vertical displacement vanishes); for a viscoelastic one see
// Ellipticity::from().
std::complex<double>
ellipticity(double omega,
            std::complex<double> k,
            Medium<std::complex<double>> const& medium);

// The same for a mode of an elastic medium with the phase velocity c.
double
ellipticity(double omega, double c, Medium<double> const& medium);

// Complex ellipticity chi = U(0) / W(0) as two real numbers that reduce to
// (chi, 0) for an elastic medium.
struct Ellipticity
{
  // sign(Re chi) |chi|: the ratio of the amplitudes of the horizontal and
  // the vertical displacement, positive for a prograde and negative for a
  // retrograde motion.
  double ratio;
  // atan(Im chi / Re chi) in degrees, from -90 to 90: the deviation of the
  // phase difference between the horizontal and the vertical displacement
  // from a quarter of a cycle.
  double phase;

  static Ellipticity from(std::complex<double> chi);
};

} // namespace swd

#endif
