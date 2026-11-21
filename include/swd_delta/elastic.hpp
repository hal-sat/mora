// Phase velocities of Rayleigh waves in an elastic layered half-space.

#ifndef SWD_DELTA_ELASTIC_HPP
#define SWD_DELTA_ELASTIC_HPP

#include "swd_delta/model.hpp"

#include <vector>

namespace swd {

struct ElasticOptions
{
  // Number of samples of the secular function per predicted mode in the
  // first pass.
  int samples_per_mode = 4;
  // Count the roots with the argument principle and search for those that
  // the first pass missed.
  bool verify = true;
  // Relative tolerance of the phase velocities.
  double tolerance = 1e-12;
  // Only the modes with the lowest phase velocities, up to this number
  // (0: all the modes). The search then stops above them.
  int max_modes = 0;
  // See WindingOptions::direct_step.
  double direct_step = 0.0;
};

struct ElasticStats
{
  // Evaluations of the secular function with a real / complex wavenumber.
  long real_evaluations = 0;
  long complex_evaluations = 0;
  // Roots that the first pass missed and that were found by counting.
  long recovered = 0;
  // Frequencies at which the number of the roots could not be confirmed.
  long unconfirmed = 0;
};

// Number of modes with a phase velocity below c that is predicted by the
// high-frequency approximation of Fan et al. (2007). It is not an integer.
double
predicted_mode_count(double omega, double c, Medium<double> const& medium);

// Phase velocities (ascending) of the modes at the angular frequency omega:
// the roots of the secular function between 0.8 times the lowest S-wave
// velocity and the S-wave velocity of the half-space (the lowest
// options.max_modes of them if it is given).
std::vector<double>
elastic_phase_velocities(double omega,
                         Medium<double> const& medium,
                         ElasticOptions const& options = {},
                         ElasticStats* stats = nullptr);

// Number of roots of the secular function with a phase velocity between
// c_low and c_high (which must not be roots), counted with the argument
// principle along a path around that part of the real axis. Returns -1 if
// the count could not be established.
int
count_elastic_roots(double omega,
                    Medium<double> const& medium,
                    double c_low,
                    double c_high,
                    ElasticStats* stats = nullptr);

} // namespace swd

#endif
