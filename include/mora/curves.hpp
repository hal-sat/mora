// Dispersion (and attenuation) curves over a list of frequencies.

#ifndef MORA_CURVES_HPP
#define MORA_CURVES_HPP

#include "mora/elastic.hpp"
#include "mora/model.hpp"
#include "mora/viscoelastic.hpp"

#include <optional>
#include <vector>

namespace mora {

struct CurveOptions
{
  // Treat the medium as elastic even if the profile has Qp and Qs.
  bool ignore_attenuation = false;
  // Reference frequency (Hz) of the velocities and the quality factors of
  // the profile; see viscoelastic_medium(). Only for a viscoelastic medium,
  // and required if Q of the profile depends on the frequency.
  std::optional<double> reference_frequency;
  // Only the modes with the lowest phase velocities, up to this number
  // (0: all the modes).
  int max_modes = 0;
  // Compute the medium response of every mode.
  bool medium_response = true;
  // Compute the ellipticity of every mode.
  bool ellipticity = true;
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
  // ellipticity[i][j]: ratio of the horizontal to the vertical displacement
  // of the same mode at the free surface, positive for a prograde and
  // negative for a retrograde motion (Ellipticity::ratio). It is infinite
  // where the vertical displacement vanishes. Empty if it was not computed.
  std::vector<std::vector<double>> ellipticity;
  // ellipticity_phase[i][j]: deviation (degrees) of the phase difference
  // between the two displacements from a quarter of a cycle
  // (Ellipticity::phase). Empty for an elastic medium, for which it is
  // zero, or if the ellipticity was not computed.
  std::vector<std::vector<double>> ellipticity_phase;
  bool viscoelastic = false;

  ElasticStats elastic_stats;
  ViscoelasticStats viscoelastic_stats;

  // Largest number of modes at a frequency.
  size_t max_modes() const;
};

// The frequencies must be in ascending order and not negative. At zero
// frequency, which is degenerate, the fundamental mode is extrapolated
// linearly from the next two frequencies. Throws std::invalid_argument if Q
// of the profile depends on the frequency and the reference frequency is not
// given or a positive frequency is not above Profile::lowest_frequency().
Curves
compute_curves(Profile const& profile,
               std::vector<double> const& frequencies,
               CurveOptions const& options = {});

} // namespace mora

#endif
