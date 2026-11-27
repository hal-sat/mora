#include "mora/model.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace mora {

namespace {

std::string
trim(std::string const& str)
{
  size_t const first = str.find_first_not_of(" \t\r\n");
  if (first == std::string::npos) {
    return {};
  }
  size_t const last = str.find_last_not_of(" \t\r\n");
  return str.substr(first, last - first + 1);
}

// Exponent of the power law of the constant-Q model.
double
kjartansson_exponent(double q)
{
  return q > 0.0 ? std::atan(1.0 / q) / std::numbers::pi : 0.0;
}

// (omega / omega_0)^gamma, or 1 without the reference frequency.
double
frequency_scale(double q, double omega, std::optional<double> f_ref)
{
  if (not f_ref || not(omega > 0.0)) {
    return 1.0;
  }
  return std::pow(omega / (2.0 * std::numbers::pi * *f_ref),
                  kjartansson_exponent(q));
}

// Complex velocity over the phase velocity at the reference frequency:
// cos(pi gamma / 2) exp(i pi gamma / 2) = (1 + s + i / Q) / (2 s) with
// s = sqrt(1 + Q^-2).
std::complex<double>
complex_factor(double q)
{
  if (not(q > 0.0)) {
    return { 1.0, 0.0 };
  }
  double const s = std::sqrt(1.0 + 1.0 / (q * q));
  return std::complex<double>{ 1.0 + s, 1.0 / q } / (2.0 * s);
}

void
check_exponent(double exponent)
{
  if (not(exponent >= 0.0 && exponent <= 1.0)) {
    throw std::invalid_argument(
      "the exponent of Q must be between 0 and 1: " +
      std::to_string(exponent));
  }
}

// Whether the power law is used for a wave type of a layer.
bool
is_power_law(double q, double exponent)
{
  return q > 0.0 && exponent != 0.0;
}

// Frequency at which Q of the power law vanishes.
double
frequency_of_zero_q(double q, double exponent, double f_ref)
{
  return f_ref * std::pow(2.0 * std::atan(1.0 / q) / std::numbers::pi,
                          1.0 / exponent);
}

// Complex velocity of the power law over the phase velocity at the
// reference frequency, as its absolute value and its phase. With
// theta_0 = arctan(1 / Q_0) and x = (omega_0 / omega)^a, it is
//   cos(theta_0 / 2) exp{theta_0 cot(a pi / 2) (1 - x) / 2}
//   exp(i theta_0 x / 2).
struct Polar
{
  double magnitude;
  double phase;
};

Polar
power_law(double q, double exponent, double omega, std::optional<double> f_ref)
{
  check_exponent(exponent);
  if (not f_ref) {
    throw std::invalid_argument(
      "the reference frequency is required because Q depends on the "
      "frequency");
  }
  double const theta_0 = std::atan(1.0 / q);
  // 1 - x, without cancellation for a small exponent.
  double const one_minus_x =
    omega > 0.0
      ? -std::expm1(-exponent *
                    std::log(omega / (2.0 * std::numbers::pi * *f_ref)))
      : -std::numeric_limits<double>::infinity();
  double const theta = theta_0 * (1.0 - one_minus_x);
  if (not(theta < 0.5 * std::numbers::pi)) {
    throw std::invalid_argument(
      "the frequency " + std::to_string(omega / (2.0 * std::numbers::pi)) +
      " Hz is not above " +
      std::to_string(frequency_of_zero_q(q, exponent, *f_ref)) +
      " Hz, where Q of the power law vanishes");
  }
  return { std::cos(0.5 * theta_0) *
             std::exp(0.5 * theta_0 * one_minus_x /
                      std::tan(0.5 * std::numbers::pi * exponent)),
           0.5 * theta };
}

std::complex<double>
complex_velocity(double c_0,
                 double q,
                 double exponent,
                 double omega,
                 std::optional<double> f_ref)
{
  if (not is_power_law(q, exponent)) {
    return c_0 * complex_factor(q) * frequency_scale(q, omega, f_ref);
  }
  Polar const v = power_law(q, exponent, omega, f_ref);
  return std::polar(c_0 * v.magnitude, v.phase);
}

// Phase velocity 1 / Re(1 / v) of complex_velocity(); the velocity of the
// profile without the reference frequency.
double
phase_velocity(double c_0,
               double q,
               double exponent,
               double omega,
               std::optional<double> f_ref)
{
  if (not f_ref || not is_power_law(q, exponent)) {
    return c_0 * frequency_scale(q, omega, f_ref);
  }
  Polar const v = power_law(q, exponent, omega, f_ref);
  return c_0 * v.magnitude / std::cos(v.phase);
}

} // namespace

Profile
Profile::read(std::string const& path)
{
  std::ifstream in{ path };
  if (not in) {
    throw std::runtime_error("cannot open " + path);
  }

  Profile profile;
  size_t n_columns = 0;
  std::string line;
  while (std::getline(in, line)) {
    line = trim(line);
    if (line.empty() || line[0] == '#') {
      continue;
    }

    std::vector<std::string> fields;
    std::stringstream ss{ line };
    std::string field;
    while (std::getline(ss, field, ',')) {
      fields.push_back(trim(field));
    }
    if (fields.size() != 4 && fields.size() != 6 && fields.size() != 8) {
      throw std::runtime_error(
        "a layer must be given by 4 values (thickness, Vp, Vs, rho), 6 "
        "values (thickness, Vp, Vs, rho, Qp, Qs) or 8 values (thickness, "
        "Vp, Vs, rho, Qp, Qs, alpha_Qp, alpha_Qs): " +
        line);
    }
    if (n_columns == 0) {
      n_columns = fields.size();
    } else if (n_columns != fields.size()) {
      throw std::runtime_error(
        "all the layers must have the same number of values");
    }

    Layer layer;
    try {
      layer.thickness = fields[0] == "infty"
                          ? std::numeric_limits<double>::infinity()
                          : std::stod(fields[0]);
      layer.vp = std::stod(fields[1]);
      layer.vs = std::stod(fields[2]);
      layer.rho = std::stod(fields[3]);
      if (fields.size() >= 6) {
        layer.qp = std::stod(fields[4]);
        layer.qs = std::stod(fields[5]);
      }
      if (fields.size() == 8) {
        layer.q_exponent_p = std::stod(fields[6]);
        layer.q_exponent_s = std::stod(fields[7]);
      }
    } catch (std::exception const&) {
      throw std::runtime_error("cannot read the values of a layer: " + line);
    }
    if (not(layer.thickness > 0.0 && layer.vs > 0.0 && layer.vp > layer.vs &&
            layer.rho > 0.0)) {
      throw std::runtime_error(
        "thickness, Vs and rho must be positive and Vp must be larger than "
        "Vs: " +
        line);
    }
    for (double exponent : { layer.q_exponent_p, layer.q_exponent_s }) {
      if (not(exponent >= 0.0 && exponent <= 1.0)) {
        throw std::runtime_error(
          "alpha_Qp and alpha_Qs must be between 0 and 1: " + line);
      }
    }
    profile.layers.push_back(layer);
  }

  if (profile.layers.empty()) {
    throw std::runtime_error("no layer was found in " + path);
  }
  for (size_t i = 0; i < profile.layers.size(); ++i) {
    bool const is_last = (i + 1 == profile.layers.size());
    if (std::isinf(profile.layers[i].thickness) != is_last) {
      throw std::runtime_error(
        "the last layer, and only the last layer, must have the thickness "
        "\"infty\"");
    }
  }
  profile.has_attenuation = (n_columns >= 6);
  return profile;
}

bool
Profile::has_frequency_dependent_q() const
{
  for (Layer const& layer : layers) {
    if (is_power_law(layer.qp, layer.q_exponent_p) ||
        is_power_law(layer.qs, layer.q_exponent_s)) {
      return true;
    }
  }
  return false;
}

double
Profile::lowest_frequency(double reference_frequency) const
{
  double lowest = 0.0;
  auto const update = [&](double q, double exponent) {
    check_exponent(exponent);
    if (is_power_law(q, exponent)) {
      lowest = std::max(
        lowest, frequency_of_zero_q(q, exponent, reference_frequency));
    }
  };
  for (Layer const& layer : layers) {
    update(layer.qp, layer.q_exponent_p);
    update(layer.qs, layer.q_exponent_s);
  }
  return lowest;
}

Medium<double>
elastic_medium(Profile const& profile,
               double omega,
               std::optional<double> reference_frequency)
{
  Medium<double> medium;
  for (Layer const& layer : profile.layers) {
    medium.vp.push_back(phase_velocity(layer.vp, layer.qp, layer.q_exponent_p,
                                       omega, reference_frequency));
    medium.vs.push_back(phase_velocity(layer.vs, layer.qs, layer.q_exponent_s,
                                       omega, reference_frequency));
    medium.rho.push_back(layer.rho);
    medium.thickness.push_back(layer.thickness);
  }
  return medium;
}

Medium<std::complex<double>>
viscoelastic_medium(Profile const& profile,
                    double omega,
                    std::optional<double> reference_frequency)
{
  Medium<std::complex<double>> medium;
  for (Layer const& layer : profile.layers) {
    medium.vp.push_back(complex_velocity(
      layer.vp, layer.qp, layer.q_exponent_p, omega, reference_frequency));
    medium.vs.push_back(complex_velocity(
      layer.vs, layer.qs, layer.q_exponent_s, omega, reference_frequency));
    medium.rho.push_back(layer.rho);
    medium.thickness.push_back(layer.thickness);
  }
  return medium;
}

} // namespace mora
