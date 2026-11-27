// Layered half-space models for mora.

#ifndef MORA_MODEL_HPP
#define MORA_MODEL_HPP

#include <complex>
#include <optional>
#include <string>
#include <vector>

namespace mora {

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
  // Exponents of the frequency dependence of Qp and Qs (alpha_Qp and
  // alpha_Qs of a profile): Q is nearly Q_0 (f / f_0)^exponent, where Q_0
  // is the value above and f_0 the reference frequency; see
  // viscoelastic_medium(). 0 is the constant-Q model.
  double q_exponent_p = 0.0;
  double q_exponent_s = 0.0;
};

struct Profile
{
  std::vector<Layer> layers;
  // Whether Qp and Qs are given (6 or 8 values per layer).
  bool has_attenuation = false;

  // Reads "thickness, Vp, Vs, rho[, Qp, Qs[, alpha_Qp, alpha_Qs]]" per
  // line; "infty" is the thickness of the half-space and lines starting
  // with # are comments. Throws std::runtime_error if the file is not valid.
  static Profile read(std::string const& path);

  // Whether Q of a layer depends on the frequency (a non-zero exponent in a
  // layer with Q > 0). The reference frequency is then required.
  bool has_frequency_dependent_q() const;

  // Frequency (Hz) above which the medium is defined for the reference
  // frequency (Hz): with a positive exponent Q decreases toward low
  // frequencies and vanishes at
  //   f_0 (2 arctan(1 / Q_0) / pi)^(1 / exponent).
  // The largest of these over the layers; 0 if Q does not depend on the
  // frequency. Throws std::invalid_argument if an exponent is not in [0, 1].
  double lowest_frequency(double reference_frequency) const;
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

// Viscoelastic medium at the angular frequency omega (time dependence
// exp(+i omega t)). The velocities c_0 and the quality factors Q_0 of the
// profile are the phase velocities and the quality factors at the reference
// frequency (Hz), where the complex velocity is
//   c_0 cos(theta_0 / 2) exp(i theta_0 / 2),  theta_0 = arctan(1 / Q_0),
// so that the modulus rho v^2 has the phase theta_0.
//
// Exponent 0: the constant-Q model of Kjartansson (1979). The velocity
// above is scaled by (omega / omega_0)^(theta_0 / pi) if the reference
// frequency is given; without it the velocity does not depend on the
// frequency.
//
// Exponent a in (0, 1]: the power law of Mueller (1983, eqs. 11 and 12),
//   M(omega) = M(omega_0) exp{theta_0 [cot(a pi / 2) - i] (1 - x)},
//   x = (omega_0 / omega)^a,
// for the modulus M = rho v^2. Its phase is theta_0 x, so that
//   Q(omega) = cot(theta_0 x),
// which is Q_0 at the reference frequency and close to Q_0 (omega /
// omega_0)^a while Q >> 1. M is an analytic function of i omega,
//   M_inf exp{-(i omega / omega_c)^(-a) / sin(a pi / 2)},
// hence causal, and tends to the constant-Q model as a -> 0. (Mueller has
// 1 / Q_0 for theta_0; the arctangent makes Q exact at the reference
// frequency and the limit a -> 0 exact.) The reference frequency is
// required, and Q vanishes at Profile::lowest_frequency().
//
// Throws std::invalid_argument if an exponent is not zero and the reference
// frequency is not given, if an exponent is not in [0, 1], or if omega is
// not above the lowest frequency.
Medium<std::complex<double>>
viscoelastic_medium(Profile const& profile,
                    double omega,
                    std::optional<double> reference_frequency = std::nullopt);

// Elastic medium at the angular frequency omega. Without the reference
// frequency, the velocities of the profile; with it, the phase velocities of
// viscoelastic_medium() at omega.
Medium<double>
elastic_medium(Profile const& profile,
               double omega,
               std::optional<double> reference_frequency = std::nullopt);

} // namespace mora

#endif
