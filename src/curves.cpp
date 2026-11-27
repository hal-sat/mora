#include "mora/curves.hpp"

#include "mora/response.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>

namespace mora {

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
  if (options.medium_response) {
    curves.medium_response.resize(n);
  }
  if (options.ellipticity) {
    curves.ellipticity.resize(n);
    if (curves.viscoelastic) {
      curves.ellipticity_phase.resize(n);
    }
  }

  if (curves.viscoelastic && profile.has_frequency_dependent_q()) {
    if (not options.reference_frequency) {
      throw std::invalid_argument(
        "the reference frequency is required because Q of the profile "
        "depends on the frequency");
    }
    double const lowest =
      profile.lowest_frequency(*options.reference_frequency);
    for (double f : frequencies) {
      if (f > 0.0 && not(f > lowest)) {
        throw std::invalid_argument(
          "the frequency " + std::to_string(f) + " Hz is not above " +
          std::to_string(lowest) +
          " Hz, where Q of a layer vanishes for the exponents of the "
          "profile and the reference frequency");
      }
    }
  }

  ElasticOptions elastic_options = options.elastic;
  elastic_options.max_modes = options.max_modes;
  ViscoelasticOptions viscoelastic_options = options.viscoelastic;
  viscoelastic_options.max_modes = options.max_modes;

  // The first pass of the elastic search only provides initial guesses for
  // the viscoelastic search, which establishes the completeness itself.
  ElasticOptions guess_options = options.elastic;
  guess_options.verify = false;
  guess_options.max_modes =
    options.max_modes > 0 ? options.max_modes + 2 : 0;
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
        omega, medium, elastic_options, &curves.elastic_stats);
      if (options.medium_response) {
        for (double c : curves.phase_velocity[i]) {
          curves.medium_response[i].push_back(
            std::abs(medium_response(omega, c, medium)));
        }
      }
      if (options.ellipticity) {
        for (double c : curves.phase_velocity[i]) {
          curves.ellipticity[i].push_back(ellipticity(omega, c, medium));
        }
      }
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
      omega, medium, guesses, viscoelastic_options,
      &curves.viscoelastic_stats);
    for (std::complex<double> const& k : roots) {
      curves.phase_velocity[i].push_back(omega / k.real());
      curves.attenuation[i].push_back(std::max(-k.imag(), 0.0));
      if (options.medium_response) {
        curves.medium_response[i].push_back(
          std::abs(medium_response(omega, k, medium)));
      }
      if (options.ellipticity) {
        Ellipticity const e =
          Ellipticity::from(ellipticity(omega, k, medium));
        curves.ellipticity[i].push_back(e.ratio);
        curves.ellipticity_phase[i].push_back(e.phase);
      }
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
    // The medium response and the ellipticity are not defined at zero
    // frequency.
    if (options.medium_response) {
      curves.medium_response[0].assign(1, std::nan(""));
    }
    if (options.ellipticity) {
      curves.ellipticity[0].assign(1, std::nan(""));
      if (curves.viscoelastic) {
        curves.ellipticity_phase[0].assign(1, std::nan(""));
      }
    }
  }

  return curves;
}

} // namespace mora
