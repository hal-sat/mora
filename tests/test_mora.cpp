// Tests of MoRa. Usage: test_mora <case>

#include "mora/curves.hpp"
#include "mora/delta_matrix.hpp"
#include "mora/response.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <numbers>
#include <stdexcept>
#include <string>

namespace {

using Complex = std::complex<double>;

int failures = 0;

void
check(bool condition, std::string const& message)
{
  if (not condition) {
    ++failures;
    std::cerr << "FAILED: " << message << "\n";
  }
}

void
check_close(double value, double expected, double tolerance,
            std::string const& name)
{
  if (not(std::abs(value - expected) <= tolerance)) {
    ++failures;
    std::cerr << "FAILED: " << name << " = " << value << ", expected "
              << expected << " +- " << tolerance << "\n";
  }
}

mora::Profile
make_profile(std::vector<mora::Layer> const& layers, bool has_attenuation)
{
  mora::Profile profile;
  profile.layers = layers;
  profile.has_attenuation = has_attenuation;
  return profile;
}

double const inf = std::numeric_limits<double>::infinity();

// One layer over a half-space (demo/OrgM1.profile).
std::vector<mora::Layer> const two_layers{ { 40.0, 800.0, 300.0, 1.5 },
                                          { inf, 1500.0, 700.0, 1.8 } };

// Model of Ikeda et al. (2012) with a low-velocity layer.
std::vector<mora::Layer> const with_lvl{ { 10.0, 1500.0, 180.0, 1.78 },
                                        { 10.0, 1700.0, 350.0, 1.84 },
                                        { 20.0, 1550.0, 250.0, 1.81 },
                                        { inf, 1950.0, 600.0, 1.93 } };

double
omega_of(double frequency)
{
  return 2.0 * std::numbers::pi * frequency;
}

void
half_space()
{
  // Rayleigh wave of a homogeneous half-space with a Poisson's ratio of
  // 0.25: c / beta = sqrt(2 - 2 / sqrt(3)).
  mora::Profile const profile =
    make_profile({ { inf, 1000.0 * std::sqrt(3.0), 1000.0, 2.0 } }, false);
  double const omega = omega_of(5.0);
  auto const c = mora::elastic_phase_velocities(
    omega, mora::elastic_medium(profile, omega));
  check(c.size() == 1, "one mode in a half-space");
  if (not c.empty()) {
    check_close(c[0], 1000.0 * std::sqrt(2.0 - 2.0 / std::sqrt(3.0)), 1e-8,
                "Rayleigh-wave velocity");
  }
}

void
two_layers_case()
{
  // Reference values: mode-kissing (Pan and Chen, 2025), commit c8a1d2c.
  mora::Profile const profile = make_profile(two_layers, false);
  double const omega = omega_of(10.0);
  mora::ElasticStats stats;
  auto const c = mora::elastic_phase_velocities(
    omega, mora::elastic_medium(profile, omega), {}, &stats);
  std::vector<double> const expected{ 284.0003074155, 378.7027656069,
                                      581.962173449, 695.9053650385 };
  check(c.size() == expected.size(), "number of modes at 10 Hz");
  for (size_t j = 0; j < std::min(c.size(), expected.size()); ++j) {
    check_close(c[j], expected[j], 1e-5, "phase velocity of mode " +
                                           std::to_string(j));
  }
  check(stats.unconfirmed == 0, "the number of modes is confirmed");
}

void
low_velocity_layer()
{
  mora::Profile const profile = make_profile(with_lvl, false);
  double const omega = omega_of(20.0);
  mora::Medium<double> const medium = mora::elastic_medium(profile, omega);
  mora::ElasticStats stats;
  auto const c = mora::elastic_phase_velocities(omega, medium, {}, &stats);
  std::vector<double> const expected{ 172.983560152, 262.5725967972,
                                      266.5407080504, 311.8976636431,
                                      347.6508308194, 456.395364789,
                                      538.7407762005 };
  check(c.size() == expected.size(), "number of modes at 20 Hz");
  for (size_t j = 0; j < std::min(c.size(), expected.size()); ++j) {
    check_close(c[j], expected[j], 1e-5, "phase velocity of mode " +
                                           std::to_string(j));
  }
  check(stats.unconfirmed == 0, "the number of modes is confirmed");

  // The count agrees with the number of roots in a part of the range.
  check(mora::count_elastic_roots(omega, medium, 200.0, 300.0) == 2,
        "two roots between 200 and 300 m/s");
  check(mora::count_elastic_roots(omega, medium, 270.0, 300.0) == 0,
        "no root between 270 and 300 m/s");
}

void
close_pair()
{
  // High impedance contrast: at 13.8 Hz two modes are 10 m/s apart
  // (482.657 and 492.453 m/s) and both lie between two samples of the
  // first pass; they are found only by counting.
  mora::Profile const profile = make_profile(
    { { 20.0, 300.0, 150.0, 1.7 }, { inf, 2000.0, 1000.0, 2.0 } }, false);
  double const omega = omega_of(13.8);
  mora::Medium<double> const medium = mora::elastic_medium(profile, omega);

  mora::ElasticOptions unverified;
  unverified.verify = false;
  auto const first_pass =
    mora::elastic_phase_velocities(omega, medium, unverified);
  mora::ElasticStats stats;
  auto const c = mora::elastic_phase_velocities(omega, medium, {}, &stats);
  check(c.size() == first_pass.size() + 2,
        "counting recovers the pair that the first pass misses");
  check(stats.unconfirmed == 0, "the number of modes is confirmed");
  bool found_low = false;
  bool found_high = false;
  for (double v : c) {
    found_low = found_low || std::abs(v - 482.657) < 1e-2;
    found_high = found_high || std::abs(v - 492.453) < 1e-2;
  }
  check(found_low && found_high, "both modes of the pair are found");
}

void
elastic_limit()
{
  // Q <= 0 in every layer: the roots are those of the elastic medium and
  // the attenuation vanishes.
  std::vector<mora::Layer> layers = with_lvl;
  mora::Profile const elastic = make_profile(layers, false);
  mora::Profile const lossless = make_profile(layers, true);
  std::vector<double> const frequency{ 5.0, 12.0, 20.0 };
  mora::Curves const a = mora::compute_curves(elastic, frequency);
  mora::Curves const b = mora::compute_curves(lossless, frequency);
  check(b.viscoelastic && not a.viscoelastic, "kind of medium");
  check(b.viscoelastic_stats.unconfirmed == 0, "count confirmed");
  for (size_t i = 0; i < frequency.size(); ++i) {
    check(a.phase_velocity[i].size() == b.phase_velocity[i].size(),
          "same number of modes");
    for (size_t j = 0;
         j < std::min(a.phase_velocity[i].size(), b.phase_velocity[i].size());
         ++j) {
      check_close(b.phase_velocity[i][j], a.phase_velocity[i][j], 1e-6,
                  "phase velocity");
      check_close(b.attenuation[i][j], 0.0, 1e-12, "attenuation");
    }
  }
}

void
viscoelastic()
{
  // demo/OrgM1_viscoelastic.profile at 10 Hz. Reference values of the
  // first three modes: surface_wave_dispersion_grtm (commit 582d8c3).
  std::vector<mora::Layer> const layers{ { 40.0, 800.0, 300.0, 1.5, 10.0,
                                          10.0 },
                                        { inf, 1500.0, 700.0, 1.8, 30.0,
                                          30.0 } };
  mora::Profile const profile = make_profile(layers, true);
  mora::Curves const curves = mora::compute_curves(profile, { 10.0 });
  check(curves.viscoelastic_stats.unconfirmed == 0, "count confirmed");
  std::vector<double> const c{ 283.9825297284245, 378.31884506591746,
                               585.7535469911544 };
  std::vector<double> const alpha{ 0.01116996022199967,
                                   0.014196607290881836,
                                   0.005344753700091953 };
  check(curves.phase_velocity[0].size() >= c.size(), "at least three modes");
  for (size_t j = 0; j < std::min(curves.phase_velocity[0].size(), c.size());
       ++j) {
    check_close(curves.phase_velocity[0][j], c[j], 1e-8 * c[j],
                "phase velocity of mode " + std::to_string(j));
    check_close(curves.attenuation[0][j], alpha[j], 1e-8 * alpha[j],
                "attenuation of mode " + std::to_string(j));
  }

  // Every returned wavenumber is a root of the secular function.
  double const omega = omega_of(10.0);
  auto const medium = mora::viscoelastic_medium(profile, omega);
  for (size_t j = 0; j < curves.phase_velocity[0].size(); ++j) {
    Complex const k{ omega / curves.phase_velocity[0][j],
                     -curves.attenuation[0][j] };
    double const h = 1e-7 * std::abs(k);
    Complex const derivative = (mora::secular_function(omega, k + h, medium) -
                                mora::secular_function(omega, k - h, medium)) /
                               (2.0 * h);
    double const distance =
      std::abs(mora::secular_function(omega, k, medium) / derivative) /
      std::abs(k);
    check(distance < 1e-10, "returned wavenumber is a root");
  }

  // With a reference frequency equal to the frequency itself, the
  // constant-Q model gives the same medium.
  mora::CurveOptions options;
  options.reference_frequency = 10.0;
  mora::Curves const same = mora::compute_curves(profile, { 10.0 }, options);
  check(same.phase_velocity[0].size() == curves.phase_velocity[0].size(),
        "same modes with the reference frequency");
  for (size_t j = 0; j < std::min(same.phase_velocity[0].size(),
                                  curves.phase_velocity[0].size());
       ++j) {
    check_close(same.phase_velocity[0][j], curves.phase_velocity[0][j],
                1e-9 * c[0], "phase velocity with the reference frequency");
  }
}

void
attenuated_crossing()
{
  // High impedance contrast with attenuation at 13.2 Hz: two modes that
  // only approach each other in the elastic medium cross, and there are two
  // roots (about 791 and 994 m/s) where the elastic medium has one
  // (816 m/s). The second one has no elastic counterpart.
  std::vector<mora::Layer> const layers{ { 20.0, 300.0, 150.0, 1.7, 30.0,
                                          30.0 },
                                        { inf, 2000.0, 1000.0, 2.0, 90.0,
                                          90.0 } };
  mora::Profile const profile = make_profile(layers, true);
  mora::CurveOptions options;
  options.viscoelastic.max_attenuation_ratio = 0.5;
  mora::Curves const curves = mora::compute_curves(profile, { 13.2 }, options);
  check(curves.viscoelastic_stats.unconfirmed == 0, "count confirmed");
  bool found_steep = false;
  bool found_flat = false;
  for (size_t j = 0; j < curves.phase_velocity[0].size(); ++j) {
    double const c = curves.phase_velocity[0][j];
    double const alpha = curves.attenuation[0][j];
    found_steep = found_steep || (std::abs(c - 790.783) < 0.01 &&
                                  std::abs(alpha - 0.04422) < 1e-4);
    found_flat = found_flat || (std::abs(c - 993.73) < 0.01 &&
                                std::abs(alpha - 0.003074) < 1e-5);
  }
  check(found_steep, "strongly attenuated root at 790.8 m/s");
  check(found_flat, "weakly attenuated root at 993.7 m/s");
}

void
medium_response_case()
{
  // demo/OrgM1.profile at 10 Hz. Reference values of the first three
  // modes: surface_wave_dispersion_grtm (commit 582d8c3), which evaluates
  // the residue by a contour integral.
  mora::Profile const profile = make_profile(two_layers, false);
  mora::Curves const curves = mora::compute_curves(profile, { 10.0 });
  std::vector<double> const expected{ 2.267449170425004e-07,
                                      9.214801984181208e-08,
                                      1.8223342281866102e-08 };
  check(curves.medium_response[0].size() == 4, "one value per mode");
  for (size_t j = 0;
       j < std::min(curves.medium_response[0].size(), expected.size()); ++j) {
    check_close(curves.medium_response[0][j], expected[j], 2e-6 * expected[j],
                "medium response of mode " + std::to_string(j));
  }

  // The medium response is k times the residue of Y_zz, here taken by a
  // contour integral around a complex root of a viscoelastic medium.
  std::vector<mora::Layer> const layers{ { 40.0, 800.0, 300.0, 1.5, 10.0,
                                          10.0 },
                                        { inf, 1500.0, 700.0, 1.8, 30.0,
                                          30.0 } };
  mora::Profile const lossy = make_profile(layers, true);
  double const omega = omega_of(10.0);
  auto const medium = mora::viscoelastic_medium(lossy, omega);
  mora::Curves const lossy_curves = mora::compute_curves(lossy, { 10.0 });
  check(lossy_curves.medium_response[0].size() ==
          lossy_curves.phase_velocity[0].size(),
        "one value per mode of the viscoelastic medium");
  for (size_t j = 0; j < lossy_curves.phase_velocity[0].size(); ++j) {
    Complex const k{ omega / lossy_curves.phase_velocity[0][j],
                     -lossy_curves.attenuation[0][j] };
    double const radius = 1e-5 * std::abs(k);
    Complex residue = 0.0;
    int const n_points = 32;
    for (int m = 0; m < n_points; ++m) {
      Complex const dk =
        std::polar(radius, 2.0 * std::numbers::pi * (m + 0.5) / n_points);
      residue += dk * mora::surface_response(omega, k + dk, medium).zz;
    }
    residue /= n_points;
    Complex const a = mora::medium_response(omega, k, medium);
    check(std::abs(a - k * residue) < 1e-8 * std::abs(a),
          "medium response equals k times the residue of Y_zz");
    check_close(lossy_curves.medium_response[0][j], std::abs(a),
                1e-12 * std::abs(a), "absolute value in the curves");
  }
}

void
max_modes()
{
  // The lowest modes of a limited search are those of the full search.
  std::vector<double> const frequency{ 6.0, 13.2, 20.0, 24.4 };
  for (bool lossy : { false, true }) {
    std::vector<mora::Layer> layers{ { 20.0, 300.0, 150.0, 1.7 },
                                    { inf, 2000.0, 1000.0, 2.0 } };
    if (lossy) {
      layers[0].qp = layers[0].qs = 30.0;
      layers[1].qp = layers[1].qs = 90.0;
    }
    mora::Profile const profile = make_profile(layers, lossy);
    mora::Curves const full = mora::compute_curves(profile, frequency);
    mora::CurveOptions options;
    options.max_modes = 3;
    mora::Curves const limited = mora::compute_curves(profile, frequency, options);
    for (size_t i = 0; i < frequency.size(); ++i) {
      size_t const n = std::min<size_t>(3, full.phase_velocity[i].size());
      check(limited.phase_velocity[i].size() == n, "number of modes");
      for (size_t j = 0; j < std::min(n, limited.phase_velocity[i].size());
           ++j) {
        check_close(limited.phase_velocity[i][j], full.phase_velocity[i][j],
                    1e-9 * full.phase_velocity[i][j], "phase velocity");
        check_close(limited.medium_response[i][j], full.medium_response[i][j],
                    1e-9 * full.medium_response[i][j], "medium response");
        if (lossy) {
          check_close(limited.attenuation[i][j], full.attenuation[i][j],
                      1e-9 * full.attenuation[i][j], "attenuation");
        }
      }
    }
  }
}

// Ellipticity of the Rayleigh wave of a homogeneous half-space in which the
// ratio of its velocity to that of S waves is x.
double
half_space_ellipticity(double x)
{
  return -2.0 * std::sqrt(1.0 - x * x) / (2.0 - x * x);
}

void
ellipticity_case()
{
  // Homogeneous half-space with a Poisson's ratio of 0.25: retrograde.
  {
    mora::Profile const profile =
      make_profile({ { inf, 1000.0 * std::sqrt(3.0), 1000.0, 2.0 } }, false);
    mora::Curves const curves = mora::compute_curves(profile, { 5.0 });
    double const x = std::sqrt(2.0 - 2.0 / std::sqrt(3.0));
    check(curves.ellipticity[0].size() == 1, "one mode in a half-space");
    check(curves.ellipticity_phase.empty(), "no phase for an elastic medium");
    if (not curves.ellipticity[0].empty()) {
      check_close(curves.ellipticity[0][0],
                  half_space_ellipticity(x), 1e-10,
                  "ellipticity of a half-space");
    }
  }

  // A layer on a much stiffer half-space. The fundamental mode tends to the
  // Rayleigh wave of the half-space at low and to that of the layer at high
  // frequencies, both retrograde, and is prograde between the frequency at
  // which the vertical displacement vanishes and that at which the
  // horizontal one does.
  std::vector<mora::Layer> const contrast{ { 20.0, 300.0, 150.0, 1.7 },
                                          { inf, 2000.0, 1000.0, 2.0 } };
  {
    mora::Profile const profile = make_profile(contrast, false);
    std::vector<double> frequency;
    for (int i = 0; i <= 400; ++i) {
      frequency.push_back(0.05 + 0.1 * i);
    }
    mora::Curves const curves = mora::compute_curves(profile, frequency);
    auto const fundamental = [&](size_t i) {
      return curves.ellipticity[i].empty() ? std::nan("")
                                           : curves.ellipticity[i][0];
    };
    // Root of the Rayleigh equation for Vp / Vs = 2, of both media.
    double const x = 0.9325259059;
    check_close(fundamental(0), half_space_ellipticity(x), 2e-2,
                "low-frequency limit");
    check_close(fundamental(400), half_space_ellipticity(x), 1e-5,
                "high-frequency limit");
    int sign_changes = 0;
    double largest = 0.0;
    double smallest = inf;
    bool prograde = false;
    for (size_t i = 1; i < frequency.size(); ++i) {
      if (std::signbit(fundamental(i)) != std::signbit(fundamental(i - 1))) {
        ++sign_changes;
      }
      largest = std::max(largest, std::abs(fundamental(i)));
      smallest = std::min(smallest, std::abs(fundamental(i)));
      prograde = prograde || fundamental(i) > 0.0;
    }
    check(sign_changes == 2 && prograde, "one prograde band");
    check(largest > 20.0, "peak where the vertical displacement vanishes");
    check(smallest < 0.25, "trough where the horizontal one vanishes");

    // The two forms of the ratio agree at a root.
    double const omega = omega_of(13.2);
    auto const medium = mora::elastic_medium(profile, omega);
    for (double c : mora::elastic_phase_velocities(omega, medium)) {
      double const k = omega / c;
      auto const e = mora::surface_minors(omega, k, medium);
      double const first = k * e[2] / e[1];
      double const second = -e[3] / (k * e[2]);
      check_close(first, second, 1e-6 * std::abs(first), "rank-one residue");
      check_close(mora::ellipticity(omega, c, medium), first,
                  1e-6 * std::abs(first), "ellipticity of an elastic mode");
    }
  }

  // Viscoelastic medium: ratio of the residues of Y_xz and Y_zz, taken by a
  // contour integral around the complex root.
  {
    std::vector<mora::Layer> layers = contrast;
    layers[0].qp = layers[0].qs = 10.0;
    layers[1].qp = layers[1].qs = 30.0;
    mora::Profile const profile = make_profile(layers, true);
    double const omega = omega_of(13.2);
    auto const medium = mora::viscoelastic_medium(profile, omega);
    mora::Curves const curves = mora::compute_curves(profile, { 13.2 });
    check(curves.phase_velocity[0].size() >= 3, "at least three modes");
    check(curves.ellipticity[0].size() == curves.phase_velocity[0].size() &&
            curves.ellipticity_phase[0].size() ==
              curves.phase_velocity[0].size(),
          "one value per mode of the viscoelastic medium");
    for (size_t j = 0; j < curves.ellipticity[0].size(); ++j) {
      Complex const k{ omega / curves.phase_velocity[0][j],
                       -curves.attenuation[0][j] };
      double const radius = 1e-5 * std::abs(k);
      Complex xz = 0.0;
      Complex zz = 0.0;
      int const n_points = 32;
      for (int m = 0; m < n_points; ++m) {
        Complex const dk =
          std::polar(radius, 2.0 * std::numbers::pi * (m + 0.5) / n_points);
        mora::SurfaceResponse const y =
          mora::surface_response(omega, k + dk, medium);
        xz += dk * y.xz;
        zz += dk * y.zz;
      }
      Complex const chi = mora::ellipticity(omega, k, medium);
      check(std::abs(chi - xz / zz) < 1e-7 * std::abs(chi),
            "ellipticity equals the ratio of the residues");
      // The two numbers of the curves give the complex value back.
      double const ratio = curves.ellipticity[0][j];
      double const phase = curves.ellipticity_phase[0][j];
      check(std::abs(phase) <= 90.0, "phase within a quarter of a cycle");
      check(std::signbit(ratio) == std::signbit(chi.real()),
            "sign is the sense of rotation");
      check(std::abs(std::polar(ratio, phase * std::numbers::pi / 180.0) -
                     chi) < 1e-12 * std::abs(chi),
            "ratio and phase represent the complex ellipticity");
    }
  }

  // With almost no attenuation, the elastic values are recovered.
  {
    std::vector<mora::Layer> layers = contrast;
    for (mora::Layer& layer : layers) {
      layer.qp = layer.qs = 1e9;
    }
    std::vector<double> const frequency{ 6.0, 13.2, 20.0 };
    mora::Curves const elastic =
      mora::compute_curves(make_profile(contrast, false), frequency);
    mora::Curves const lossy =
      mora::compute_curves(make_profile(layers, true), frequency);
    for (size_t i = 0; i < frequency.size(); ++i) {
      check(lossy.ellipticity[i].size() == elastic.ellipticity[i].size(),
            "number of modes in the elastic limit");
      for (size_t j = 0; j < std::min(lossy.ellipticity[i].size(),
                                      elastic.ellipticity[i].size());
           ++j) {
        check_close(lossy.ellipticity[i][j], elastic.ellipticity[i][j],
                    1e-6 * std::abs(elastic.ellipticity[i][j]),
                    "ellipticity in the elastic limit");
        check_close(lossy.ellipticity_phase[i][j], 0.0, 1e-4,
                    "phase in the elastic limit");
      }
    }
  }

  // The option switches it off.
  {
    mora::CurveOptions options;
    options.ellipticity = false;
    mora::Curves const curves =
      mora::compute_curves(make_profile(contrast, false), { 10.0 }, options);
    check(curves.ellipticity.empty() && curves.ellipticity_phase.empty(),
          "no ellipticity if it is switched off");
  }
}

template<typename Function>
bool
throws_invalid_argument(Function const& function)
{
  try {
    function();
  } catch (std::invalid_argument const&) {
    return true;
  }
  return false;
}

void
frequency_dependent_q()
{
  double const pi = std::numbers::pi;
  double const f_ref = 2.0;
  // Qp, Qs and their exponents in the last four values.
  std::vector<mora::Layer> const layers{
    { 10.0, 1500.0, 180.0, 1.78, 20.0, 10.0, 0.5, 0.7 },
    { inf, 1950.0, 600.0, 1.93, 100.0, 50.0, 0.2, 1.0 }
  };
  mora::Profile const profile = make_profile(layers, true);
  std::vector<mora::Layer> constant_layers = layers;
  for (mora::Layer& layer : constant_layers) {
    layer.q_exponent_p = layer.q_exponent_s = 0.0;
  }
  mora::Profile const constant = make_profile(constant_layers, true);
  check(profile.has_frequency_dependent_q(), "Q depends on the frequency");
  check(not constant.has_frequency_dependent_q(), "constant Q");

  struct Wave
  {
    Complex v;
    double phase_velocity;
    double c_0;
    double q_0;
    double exponent;
  };
  auto const waves = [&](mora::Profile const& model, double frequency) {
    double const omega = omega_of(frequency);
    auto const medium = mora::viscoelastic_medium(model, omega, f_ref);
    auto const elastic = mora::elastic_medium(model, omega, f_ref);
    std::vector<Wave> list;
    for (size_t i = 0; i < model.layers.size(); ++i) {
      mora::Layer const& layer = model.layers[i];
      list.push_back({ medium.vp[i], elastic.vp[i], layer.vp, layer.qp,
                       layer.q_exponent_p });
      list.push_back({ medium.vs[i], elastic.vs[i], layer.vs, layer.qs,
                       layer.q_exponent_s });
    }
    return list;
  };

  // At the reference frequency the medium is that of the constant-Q model:
  // the velocities and Q of the profile.
  {
    std::vector<Wave> const a = waves(profile, f_ref);
    std::vector<Wave> const b = waves(constant, f_ref);
    for (size_t i = 0; i < a.size(); ++i) {
      check_close(std::abs(a[i].v - b[i].v), 0.0, 1e-13 * a[i].c_0,
                  "velocity at the reference frequency");
      check_close(a[i].phase_velocity, a[i].c_0, 1e-13 * a[i].c_0,
                  "phase velocity at the reference frequency");
      Complex const modulus = a[i].v * a[i].v;
      check_close(modulus.real() / modulus.imag(), a[i].q_0,
                  1e-10 * a[i].q_0, "Q at the reference frequency");
    }
  }

  for (double frequency : { 0.2, 1.0, 2.0, 7.0, 40.0 }) {
    std::vector<Wave> const reference = waves(profile, f_ref);
    std::vector<Wave> const list = waves(profile, frequency);
    for (size_t i = 0; i < list.size(); ++i) {
      Wave const& w = list[i];
      double const theta_0 = std::atan(1.0 / w.q_0);
      double const x = std::pow(f_ref / frequency, w.exponent);
      Complex const modulus = w.v * w.v;
      double const q = modulus.real() / modulus.imag();

      // Q = cot(theta_0 x), close to the power law while Q >> 1.
      check_close(q, 1.0 / std::tan(theta_0 * x), 1e-10 * q, "Q");
      if (frequency >= f_ref) {
        double const power_law = w.q_0 / x;
        check_close(q, power_law, power_law / (w.q_0 * w.q_0),
                    "Q follows the power law");
      }

      // The modulus is an analytic function of i omega (hence causal):
      // M_inf exp{-(i omega / omega_c)^(-a) / sin(a pi / 2)} with
      // (omega_c / omega_0)^a = theta_0.
      double const f_c = f_ref * std::pow(theta_0, 1.0 / w.exponent);
      auto const analytic = [&](double f) {
        return std::exp(-std::pow(Complex{ 0.0, f / f_c }, -w.exponent) /
                        std::sin(0.5 * pi * w.exponent));
      };
      Complex const ratio = modulus / (reference[i].v * reference[i].v);
      check_close(std::abs(ratio - analytic(frequency) / analytic(f_ref)),
                  0.0, 1e-12 * std::abs(ratio), "analytic modulus");

      // The elastic medium has the phase velocities.
      check_close(w.phase_velocity, 1.0 / (1.0 / w.v).real(),
                  1e-13 * w.c_0, "phase velocity");

      // Eq. (17) of Mueller (1983), which has 1 / Q_0 for theta_0.
      if (frequency >= f_ref) {
        double const mueller =
          w.c_0 * std::exp((1.0 - x) / std::tan(0.5 * pi * w.exponent) /
                           (2.0 * w.q_0));
        check_close(w.phase_velocity, mueller,
                    mueller / (w.q_0 * w.q_0), "eq. (17) of Mueller");
      }
    }
  }

  // The constant-Q model is the limit of a vanishing exponent.
  {
    std::vector<mora::Layer> small_layers = layers;
    for (mora::Layer& layer : small_layers) {
      layer.q_exponent_p = layer.q_exponent_s = 1e-9;
    }
    mora::Profile const small = make_profile(small_layers, true);
    for (double frequency : { 0.1, 9.0 }) {
      std::vector<Wave> const a = waves(small, frequency);
      std::vector<Wave> const b = waves(constant, frequency);
      for (size_t i = 0; i < a.size(); ++i) {
        check_close(std::abs(a[i].v - b[i].v), 0.0, 1e-8 * a[i].c_0,
                    "limit of a vanishing exponent");
      }
    }
  }

  // Q vanishes at the lowest frequency: that of Qs of the first layer here.
  {
    double const lowest = profile.lowest_frequency(f_ref);
    check_close(lowest,
                f_ref * std::pow(2.0 * std::atan(0.1) / pi, 1.0 / 0.7),
                1e-12, "lowest frequency");
    check(constant.lowest_frequency(f_ref) == 0.0,
          "no lowest frequency for a constant Q");
    Complex const v =
      mora::viscoelastic_medium(profile, omega_of(1.0001 * lowest), f_ref)
        .vs[0];
    double const q = (v * v).real() / (v * v).imag();
    check(q > 0.0 && q < 1e-3, "Q is small just above the lowest frequency");
    check(throws_invalid_argument([&] {
            mora::viscoelastic_medium(profile, omega_of(0.9999 * lowest),
                                      f_ref);
          }),
          "no medium below the lowest frequency");
    mora::CurveOptions options;
    options.reference_frequency = f_ref;
    check(throws_invalid_argument([&] {
            mora::compute_curves(profile, { 0.5 * lowest, 1.0 }, options);
          }),
          "no curves below the lowest frequency");
  }

  // The reference frequency is required, but not if Q is ignored.
  check(throws_invalid_argument(
          [&] { mora::viscoelastic_medium(profile, omega_of(1.0)); }),
        "medium without the reference frequency");
  check(throws_invalid_argument(
          [&] { mora::compute_curves(profile, { 5.0 }); }),
        "curves without the reference frequency");
  {
    mora::CurveOptions options;
    options.ignore_attenuation = true;
    mora::Curves const a = mora::compute_curves(profile, { 5.0 }, options);
    mora::Curves const b = mora::compute_curves(constant, { 5.0 }, options);
    check(not a.phase_velocity[0].empty() &&
            a.phase_velocity[0] == b.phase_velocity[0],
          "the exponents are ignored with the attenuation");
  }

  // Exponents out of range, and an exponent of an elastic layer.
  for (double exponent : { -0.1, 1.5 }) {
    std::vector<mora::Layer> bad = layers;
    bad[0].q_exponent_s = exponent;
    check(throws_invalid_argument([&] {
            mora::viscoelastic_medium(make_profile(bad, true), omega_of(5.0),
                                      f_ref);
          }),
          "exponent out of range");
  }
  {
    std::vector<mora::Layer> const elastic{ { inf, 1500.0, 700.0, 1.8, 0.0,
                                             0.0, 0.5, 0.5 } };
    check(not make_profile(elastic, true).has_frequency_dependent_q(),
          "the exponent of an elastic layer has no effect");
  }

  // Curves: the same roots as the constant-Q model at the reference
  // frequency, and weaker attenuation above it.
  {
    std::vector<mora::Layer> const power{
      { 40.0, 800.0, 300.0, 1.5, 10.0, 10.0, 0.6, 0.6 },
      { inf, 1500.0, 700.0, 1.8, 30.0, 30.0, 0.3, 0.3 }
    };
    std::vector<mora::Layer> fixed = power;
    for (mora::Layer& layer : fixed) {
      layer.q_exponent_p = layer.q_exponent_s = 0.0;
    }
    mora::CurveOptions options;
    options.reference_frequency = 10.0;
    std::vector<double> const frequencies{ 10.0, 20.0 };
    mora::Curves const a = mora::compute_curves(make_profile(power, true),
                                                frequencies, options);
    mora::Curves const b = mora::compute_curves(make_profile(fixed, true),
                                                frequencies, options);
    check(a.viscoelastic_stats.unconfirmed == 0, "count confirmed");
    check(a.phase_velocity[0].size() == b.phase_velocity[0].size() &&
            not a.phase_velocity[0].empty(),
          "same modes at the reference frequency");
    for (size_t j = 0; j < std::min(a.phase_velocity[0].size(),
                                    b.phase_velocity[0].size());
         ++j) {
      check_close(a.phase_velocity[0][j], b.phase_velocity[0][j],
                  1e-9 * b.phase_velocity[0][j],
                  "phase velocity at the reference frequency");
      check_close(a.attenuation[0][j], b.attenuation[0][j],
                  1e-9 * b.attenuation[0][j],
                  "attenuation at the reference frequency");
    }
    check(not a.attenuation[1].empty() && not b.attenuation[1].empty() &&
            a.attenuation[1][0] < 0.8 * b.attenuation[1][0],
          "weaker attenuation above the reference frequency");

    double const omega = omega_of(20.0);
    auto const medium =
      mora::viscoelastic_medium(make_profile(power, true), omega, 10.0);
    for (size_t j = 0; j < a.phase_velocity[1].size(); ++j) {
      Complex const k{ omega / a.phase_velocity[1][j],
                       -a.attenuation[1][j] };
      double const h = 1e-7 * std::abs(k);
      Complex const derivative =
        (mora::secular_function(omega, k + h, medium) -
         mora::secular_function(omega, k - h, medium)) /
        (2.0 * h);
      double const distance =
        std::abs(mora::secular_function(omega, k, medium) / derivative) /
        std::abs(k);
      check(distance < 1e-10, "returned wavenumber is a root");
    }
  }

  // Profiles with 8 values per layer.
  {
    std::string const path = "test_frequency_dependent_q.profile";
    auto const write = [&](std::string const& text) {
      std::ofstream out{ path };
      out << text;
    };
    write("# thickness, Vp, Vs, rho, Qp, Qs, alpha_Qp, alpha_Qs\n"
          "10.0, 1500.0, 180.0, 1.78, 20.0, 10.0, 0.5, 0.7\n"
          "infty, 1950.0, 600.0, 1.93, 100.0, 50.0, 0.0, 1.0\n");
    mora::Profile const read = mora::Profile::read(path);
    check(read.has_attenuation && read.layers.size() == 2 &&
            read.layers[0].q_exponent_p == 0.5 &&
            read.layers[0].q_exponent_s == 0.7 &&
            read.layers[1].q_exponent_p == 0.0 &&
            read.layers[1].q_exponent_s == 1.0 && read.layers[1].qs == 50.0,
          "profile with exponents");

    auto const cannot_read = [&](std::string const& text) {
      write(text);
      try {
        mora::Profile::read(path);
      } catch (std::runtime_error const&) {
        return true;
      }
      return false;
    };
    check(cannot_read("infty, 1950.0, 600.0, 1.93, 100.0, 50.0, 0.5\n"),
          "7 values");
    check(cannot_read("infty, 1950.0, 600.0, 1.93, 100.0, 50.0, 0.5, 1.2\n"),
          "exponent above 1");
    check(cannot_read("infty, 1950.0, 600.0, 1.93, 100.0, 50.0, -0.5, 0.2\n"),
          "negative exponent");
    check(cannot_read("10.0, 1500.0, 180.0, 1.78, 20.0, 10.0\n"
                      "infty, 1950.0, 600.0, 1.93, 100.0, 50.0, 0.5, 0.2\n"),
          "different numbers of values");
    std::remove(path.c_str());
  }
}

} // namespace

int
main(int argc, char** argv)
{
  std::map<std::string, std::function<void()>> const cases{
    { "half_space", half_space },
    { "two_layers", two_layers_case },
    { "low_velocity_layer", low_velocity_layer },
    { "close_pair", close_pair },
    { "elastic_limit", elastic_limit },
    { "viscoelastic", viscoelastic },
    { "attenuated_crossing", attenuated_crossing },
    { "medium_response", medium_response_case },
    { "max_modes", max_modes },
    { "ellipticity", ellipticity_case },
    { "frequency_dependent_q", frequency_dependent_q },
  };
  if (argc != 2 || cases.find(argv[1]) == cases.end()) {
    std::cerr << "usage: test_mora <case>\n";
    return 2;
  }
  cases.at(argv[1])();
  if (failures == 0) {
    std::cout << argv[1] << ": passed\n";
  }
  return failures == 0 ? 0 : 1;
}
