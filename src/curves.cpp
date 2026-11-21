#include "swd_delta/curves.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace swd {

size_t
Curves::max_modes() const
{
  size_t n = 0;
  for (auto const& row : phase_velocity) {
    n = std::max(n, row.size());
  }
  return n;
}

Curves
compute_curves(Profile const& profile,
               std::vector<double> const& frequencies,
               CurveOptions const& options)
{
  Curves curves;
  curves.frequency = frequencies;
  curves.viscoelastic =
    profile.has_attenuation && not options.ignore_attenuation;
  size_t const n = frequencies.size();
  curves.phase_velocity.resize(n);
  if (curves.viscoelastic) {
    curves.attenuation.resize(n);
  }

  // The first pass of the elastic search only provides initial guesses for
  // the viscoelastic search, which establishes the completeness itself.
  ElasticOptions guess_options = options.elastic;
  guess_options.verify = false;
  ElasticStats guess_stats;

  std::vector<std::complex<double>> previous;
  double omega_previous = 0.0;

  for (size_t i = 0; i < n; ++i) {
    double const omega = 2.0 * std::numbers::pi * frequencies[i];
    if (not(omega > 0.0)) {
      continue;
    }

    if (not curves.viscoelastic) {
      // Without attenuation the reference frequency has no effect.
      Medium<double> const medium = elastic_medium(profile, omega);
      curves.phase_velocity[i] = elastic_phase_velocities(
        omega, medium, options.elastic, &curves.elastic_stats);
      continue;
    }

    Medium<std::complex<double>> const medium =
      viscoelastic_medium(profile, omega, options.reference_frequency);

    std::vector<std::complex<double>> guesses;
    for (std::complex<double> const& k : previous) {
      guesses.push_back(k * (omega / omega_previous));
    }
    Medium<double> const elastic =
      elastic_medium(profile, omega, options.reference_frequency);
    for (double c :
         elastic_phase_velocities(omega, elastic, guess_options,
                                  &guess_stats)) {
      guesses.push_back({ omega / c, 0.0 });
    }

    std::vector<std::complex<double>> const roots = viscoelastic_wavenumbers(
      omega, medium, guesses, options.viscoelastic,
      &curves.viscoelastic_stats);
    for (std::complex<double> const& k : roots) {
      curves.phase_velocity[i].push_back(omega / k.real());
      curves.attenuation[i].push_back(std::max(-k.imag(), 0.0));
    }
    previous = roots;
    omega_previous = omega;
  }

  // Zero frequency: linear extrapolation of the fundamental mode.
  if (n > 0 && frequencies[0] == 0.0) {
    auto const extrapolate = [&](std::vector<std::vector<double>>& table,
                                 bool non_negative) {
      double value = std::nan("");
      if (n > 2 && not table[1].empty() && not table[2].empty() &&
          frequencies[2] > frequencies[1]) {
        double const slope = (table[2][0] - table[1][0]) /
                             (frequencies[2] - frequencies[1]);
        value = table[1][0] - slope * frequencies[1];
        if (non_negative) {
          value = std::max(value, 0.0);
        }
      }
      table[0].assign(1, value);
    };
    extrapolate(curves.phase_velocity, false);
    if (curves.viscoelastic) {
      extrapolate(curves.attenuation, true);
    }
  }

  return curves;
}

} // namespace swd
