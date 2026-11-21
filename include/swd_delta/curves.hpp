// Dispersion (and attenuation) curves over a list of frequencies.

#ifndef SWD_DELTA_CURVES_HPP
#define SWD_DELTA_CURVES_HPP

#include "swd_delta/elastic.hpp"
#include "swd_delta/model.hpp"
#include "swd_delta/viscoelastic.hpp"

#include <optional>
#include <vector>

namespace swd {

struct CurveOptions
{
  // Treat the medium as elastic even if the profile has Qp and Qs.
  bool ignore_attenuation = false;
  // Reference frequency (Hz) of the velocities of the profile; see
  // elastic_medium(). Only for a viscoelastic medium.
  std::optional<double> reference_frequency;
  // Only the modes with the lowest phase velocities, up to this number
  // (0: all the modes).
  int max_modes = 0;
  // Compute the medium response of every mode.
  bool medium_response = true;
  ElasticOptions elastic;
  ViscoelasticOptions viscoelastic;
};

struct Curves
{
  std::vector<double> frequency;
  // phase_velocity[i][j]: phase velocity of the jth mode at frequency[i].
  // The modes are numbered in ascending order of the phase velocity at each
  // frequency, and the rows have as many entries as there are modes.
  std::vector<std::vector<double>> phase_velocity;
  // attenuation[i][j]: attenuation coefficient (1 / length) of the same
  // mode. Empty for an elastic medium.
  std::vector<std::vector<double>> attenuation;
  // medium_response[i][j]: absolute value of the medium response of the
  // same mode; see medium_response(). Empty if it was not computed.
  std::vector<std::vector<double>> medium_response;
  bool viscoelastic = false;

  ElasticStats elastic_stats;
  ViscoelasticStats viscoelastic_stats;

  // Largest number of modes at a frequency.
  size_t max_modes() const;
};

// The frequencies must be in ascending order and not negative. At zero
// frequency, which is degenerate, the fundamental mode is extrapolated
// linearly from the next two frequencies.
Curves
compute_curves(Profile const& profile,
               std::vector<double> const& frequencies,
               CurveOptions const& options = {});

} // namespace swd

#endif
