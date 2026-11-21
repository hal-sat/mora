// Phase velocities and attenuation coefficients of Rayleigh waves in a
// viscoelastic layered half-space.

#ifndef SWD_DELTA_VISCOELASTIC_HPP
#define SWD_DELTA_VISCOELASTIC_HPP

#include "swd_delta/model.hpp"

#include <complex>
#include <vector>

namespace swd {

// A mode is a root k = omega / c - i alpha of the secular function (on the
// sheet where the wavefield decays with depth in the half-space) in the
// region
//   Re(omega / beta_N) < Re(k) < omega / (0.8 min Re(beta)),
//   min_attenuation_ratio < alpha / Re(k) < max_attenuation_ratio,
// where beta_N is the complex S-wave velocity of the half-space.
struct ViscoelasticOptions
{
  // alpha / Re(k) = 0.3 means that the amplitude falls to exp(-0.6 pi), about
  // 15 %, over one wavelength.
  double max_attenuation_ratio = 0.3;
  // Slightly negative, so that the roots with a small attenuation are well
  // inside the region. Roots with a negative attenuation are not returned.
  double min_attenuation_ratio = -0.01;
  // Relative tolerance of the wavenumbers.
  double tolerance = 1e-13;
  // Only the modes with the lowest phase velocities, up to this number
  // (0: all the modes). Only the part of the region that contains them is
  // then searched.
  int max_modes = 0;
};

struct ViscoelasticStats
{
  long evaluations = 0;
  // Roots found by dividing the region, i.e. not from the initial guesses.
  long found_by_division = 0;
  // Roots with a negative attenuation coefficient (not returned).
  long negative_attenuation = 0;
  // Frequencies at which the number of the roots could not be confirmed.
  long unconfirmed = 0;
};

// The modes at the angular frequency omega (the options.max_modes with the
// lowest phase velocities if it is given), in ascending order of the phase
// velocity. The number of roots in the region is counted with the
// argument principle, and the region is divided until every root is found.
// guesses are wavenumbers from which roots are searched for first (e.g. the
// roots at the previous frequency); they only save time.
std::vector<std::complex<double>>
viscoelastic_wavenumbers(double omega,
                         Medium<std::complex<double>> const& medium,
                         std::vector<std::complex<double>> const& guesses,
                         ViscoelasticOptions const& options = {},
                         ViscoelasticStats* stats = nullptr);

} // namespace swd

#endif
