#include "swd_delta/model.hpp"

#include <cmath>
#include <fstream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>

namespace swd {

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
    if (fields.size() != 4 && fields.size() != 6) {
      throw std::runtime_error(
        "a layer must be given by 4 values (thickness, Vp, Vs, rho) or 6 "
        "values (thickness, Vp, Vs, rho, Qp, Qs): " +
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
      if (fields.size() == 6) {
        layer.qp = std::stod(fields[4]);
        layer.qs = std::stod(fields[5]);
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
  profile.has_attenuation = (n_columns == 6);
  return profile;
}

Medium<double>
elastic_medium(Profile const& profile,
               double omega,
               std::optional<double> reference_frequency)
{
  Medium<double> medium;
  for (Layer const& layer : profile.layers) {
    medium.vp.push_back(
      layer.vp * frequency_scale(layer.qp, omega, reference_frequency));
    medium.vs.push_back(
      layer.vs * frequency_scale(layer.qs, omega, reference_frequency));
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
    medium.vp.push_back(
      layer.vp * complex_factor(layer.qp) *
      frequency_scale(layer.qp, omega, reference_frequency));
    medium.vs.push_back(
      layer.vs * complex_factor(layer.qs) *
      frequency_scale(layer.qs, omega, reference_frequency));
    medium.rho.push_back(layer.rho);
    medium.thickness.push_back(layer.thickness);
  }
  return medium;
}

} // namespace swd
