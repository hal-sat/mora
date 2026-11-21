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

} // namespace swd

#endif
