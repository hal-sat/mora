// Layered half-space models for swd_delta.

#ifndef SWD_DELTA_MODEL_HPP
#define SWD_DELTA_MODEL_HPP

#include <complex>
#include <optional>
#include <string>
#include <vector>

namespace swd {

// One line of a profile. The last layer is the half-space (its thickness is
// infinite). Q <= 0 means that the layer is elastic.
struct Layer
{
  double thickness;
  double vp;
  double vs;
  double rho;
  double qp = 0.0;
  double qs = 0.0;
};

struct Profile
{
  std::vector<Layer> layers;
  // Whether Qp and Qs are given (6 values per layer).
  bool has_attenuation = false;

  // Reads "thickness, Vp, Vs, rho[, Qp, Qs]" per line; "infty" is the
  // thickness of the half-space and lines starting with # are comments.
  // Throws std::runtime_error if the file is not valid.
  static Profile read(std::string const& path);
};

// Velocities of every layer at a frequency: real for an elastic medium and
// complex for a viscoelastic one.
template<typename Scalar>
struct Medium
{
  std::vector<Scalar> vp;
  std::vector<Scalar> vs;
  std::vector<double> rho;
  std::vector<double> thickness;

  size_t size() const { return vs.size(); }
};

// Elastic medium at the angular frequency omega. If the reference frequency
// (Hz) is given, the velocities of the profile are the phase velocities at
// that frequency and they follow the constant-Q model of Kjartansson (1979),
// c(omega) = c_0 (omega / omega_0)^gamma with gamma = arctan(1 / Q) / pi;
// otherwise they do not depend on the frequency.
Medium<double>
elastic_medium(Profile const& profile,
               double omega,
               std::optional<double> reference_frequency = std::nullopt);

// Viscoelastic medium at the angular frequency omega: the complex velocity
// is c_0 cos(pi gamma / 2) exp(i pi gamma / 2) at the reference frequency
// (time dependence exp(+i omega t)), scaled by (omega / omega_0)^gamma if the
// reference frequency is given.
Medium<std::complex<double>>
viscoelastic_medium(Profile const& profile,
                    double omega,
                    std::optional<double> reference_frequency = std::nullopt);

} // namespace swd

#endif
