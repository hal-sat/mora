#include "swd_delta/viscoelastic.hpp"

#include "swd_delta/delta_matrix.hpp"
#include "swd_delta/elastic.hpp"
#include "swd_delta/winding.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <numbers>

namespace swd {

namespace {

using Complex = std::complex<double>;

// A rectangle in the coordinates u = Re(k) and v = alpha / Re(k), i.e.
// k = u (1 - i v). Its sides are straight in the wavenumber plane.
struct Rectangle
{
  double u0, u1, v0, v1;

  bool contains(Complex k) const
  {
    double const u = k.real();
    double const v = -k.imag() / u;
    return u > u0 && u < u1 && v > v0 && v < v1;
  }
};

Complex
wavenumber(double u, double v)
{
  return { u, -u * v };
}

class Search
{
public:
  Search(double omega,
         Medium<Complex> const& medium,
         ViscoelasticOptions const& options,
         ViscoelasticStats& stats)
    : omega_(omega)
    , medium_(medium)
    , options_(options)
    , stats_(stats)
  {
    for (size_t i = 0; i < medium.size(); ++i) {
      real_medium_.vp.push_back(medium.vp[i].real());
      real_medium_.vs.push_back(medium.vs[i].real());
    }
    real_medium_.rho = medium.rho;
    real_medium_.thickness = medium.thickness;
  }

  Complex f(Complex k)
  {
    ++stats_.evaluations;
    return secular_function(omega_, k, medium_);
  }

  // Newton iteration from k. The secular function is analytic, so that the
  // derivative is taken along the real axis.
  bool newton(Complex& k)
  {
    for (int itr = 0; itr < 60; ++itr) {
      double const h = 1e-7 * std::abs(k);
      Complex const f0 = f(k);
      Complex const derivative = (f(k + h) - f0) / h;
      Complex dk = -f0 / derivative;
      if (not(std::isfinite(dk.real()) && std::isfinite(dk.imag()))) {
        return false;
      }
      double const limit = 0.02 * std::abs(k);
      if (std::abs(dk) > limit) {
        dk *= limit / std::abs(dk);
      }
      k += dk;
      if (std::abs(dk) < options_.tolerance * std::abs(k)) {
        return true;
      }
    }
    return false;
  }

  // Adds the root to which the Newton iteration from k converges, if it is
  // new. Returns true if a root was added.
  bool try_guess(Complex k)
  {
    if (not newton(k)) {
      return false;
    }
    for (Complex const& r : roots_) {
      if (std::abs(r - k) < 1e-9 * std::abs(k)) {
        return false;
      }
    }
    roots_.push_back(k);
    return true;
  }

  int known_inside(Rectangle const& r) const
  {
    int n = 0;
    for (Complex const& k : roots_) {
      if (r.contains(k)) {
        ++n;
      }
    }
    return n;
  }

  // Number of roots inside the rectangle by the argument principle, or -1
  // if the boundary passes too close to a root.
  int count(Rectangle const& r)
  {
    double const c_low = omega_ / r.u1;
    double const c_high = omega_ / r.u0;
    double const predicted =
      predicted_mode_count(omega_, c_high, real_medium_) -
      predicted_mode_count(omega_, c_low, real_medium_);
    // Pieces of an eighth of the mean distance between the predicted modes
    // along Re(k), and of the same length on the other two sides.
    int const n_u = 8 * static_cast<int>(std::ceil(std::max(predicted, 1.0)));
    double const piece = (r.u1 - r.u0) / n_u;
    auto const pieces_v = [&](double u) {
      return std::max(
        4, static_cast<int>(std::ceil(u * (r.v1 - r.v0) / piece)));
    };

    // Counterclockwise in the wavenumber plane (a larger v is a more
    // negative imaginary part).
    std::vector<Complex> nodes;
    auto const add_side = [&](double ua, double va, double ub, double vb,
                              int n) {
      for (int j = 0; j < n; ++j) {
        double const t = static_cast<double>(j) / n;
        nodes.push_back(
          wavenumber(ua + (ub - ua) * t, va + (vb - va) * t));
      }
    };
    add_side(r.u0, r.v1, r.u1, r.v1, n_u);
    add_side(r.u1, r.v1, r.u1, r.v0, pieces_v(r.u1));
    add_side(r.u1, r.v0, r.u0, r.v0, n_u);
    add_side(r.u0, r.v0, r.u0, r.v1, pieces_v(r.u0));
    nodes.push_back(nodes.front());

    auto g = [this](Complex k) { return f(k); };
    WindingOptions const winding_options;
    WindingStatus status;
    double const number = argument_change(g, nodes, winding_options, status) /
                          (2.0 * std::numbers::pi);
    int const rounded = static_cast<int>(std::lround(number));
    if (not status.resolved || std::abs(number - rounded) > 0.05 ||
        rounded < 0) {
      return -1;
    }
    return rounded;
  }

  // Finds the roots inside the rectangle that are not known yet, given that
  // it contains n_total roots. Returns false if some could not be found.
  bool divide(Rectangle const& r, int n_total, int depth)
  {
    if (known_inside(r) >= n_total) {
      return true;
    }

    // Newton iterations from a few points inside.
    for (auto const& [tu, tv] :
         { std::pair{ 0.5, 0.5 }, std::pair{ 0.25, 0.25 },
           std::pair{ 0.75, 0.25 }, std::pair{ 0.25, 0.75 },
           std::pair{ 0.75, 0.75 } }) {
      Complex const k = wavenumber(r.u0 + (r.u1 - r.u0) * tu,
                                   r.v0 + (r.v1 - r.v0) * tv);
      if (try_guess(k)) {
        if (r.contains(roots_.back())) {
          ++stats_.found_by_division;
        }
        if (known_inside(r) >= n_total) {
          return true;
        }
      }
    }

    double const length_u = r.u1 - r.u0;
    double const length_v = 0.5 * (r.u0 + r.u1) * (r.v1 - r.v0);
    if (depth > 50 || std::max(length_u, length_v) < 1e-11 * r.u1) {
      return false;
    }

    // Divide the longer side; the line must not pass through a root.
    bool const split_u = length_u >= length_v;
    for (double fraction : { 0.5, 0.44, 0.56, 0.38, 0.62 }) {
      Rectangle a = r;
      Rectangle b = r;
      if (split_u) {
        a.u1 = b.u0 = r.u0 + (r.u1 - r.u0) * fraction;
      } else {
        a.v1 = b.v0 = r.v0 + (r.v1 - r.v0) * fraction;
      }
      int const n_a = count(a);
      if (n_a < 0 || n_a > n_total) {
        continue;
      }
      bool const ok_a = divide(a, n_a, depth + 1);
      bool const ok_b = divide(b, n_total - n_a, depth + 1);
      return ok_a && ok_b;
    }
    return false;
  }

  std::vector<Complex> const& roots() const { return roots_; }
  Medium<double> const& real_medium() const { return real_medium_; }

private:
  double omega_;
  Medium<Complex> const& medium_;
  Medium<double> real_medium_;
  ViscoelasticOptions const& options_;
  ViscoelasticStats& stats_;
  std::vector<Complex> roots_;
};

} // namespace

std::vector<std::complex<double>>
viscoelastic_wavenumbers(double omega,
                         Medium<std::complex<double>> const& medium,
                         std::vector<std::complex<double>> const& guesses,
                         ViscoelasticOptions const& options,
                         ViscoelasticStats* stats)
{
  ViscoelasticStats local;
  ViscoelasticStats& st = stats ? *stats : local;
  Search search{ omega, medium, options, st };

  double vs_min = medium.vs[0].real();
  for (Complex const& v : medium.vs) {
    vs_min = std::min(vs_min, v.real());
  }
  // The branch cuts of the half-space lie at Re(k) <= Re(omega / beta_N).
  Rectangle region;
  region.u0 = (omega / medium.vs.back()).real() * (1.0 + 1e-9);
  region.u1 = omega / (0.8 * vs_min);
  region.v0 = options.min_attenuation_ratio;
  region.v1 = options.max_attenuation_ratio;

  for (Complex const& k : guesses) {
    search.try_guess(k);
  }

  // The boundary must not pass through a root: move it a little if the
  // count fails.
  auto const count_region = [&](Rectangle& r) {
    for (double shift : { 0.0, 0.013, -0.011, 0.029, -0.023 }) {
      Rectangle moved = r;
      moved.v0 = r.v0 * (1.0 + shift);
      moved.v1 = r.v1 * (1.0 + shift);
      moved.u1 = r.u1 * (1.0 + shift);
      if (r.u0 > region.u0) {
        moved.u0 = r.u0 * (1.0 - shift);
      }
      int const n = search.count(moved);
      if (n >= 0) {
        r = moved;
        return n;
      }
    }
    return -1;
  };

  size_t const max_modes = static_cast<size_t>(std::max(options.max_modes, 0));
  int n_total = -1;
  if (max_modes > 0) {
    // The modes with the lowest phase velocities have the largest Re(k):
    // search only the part of the region to the right of a line that leaves
    // at least max_modes roots there, starting just beyond the known roots
    // and moving the line to the left until there are enough.
    std::vector<double> known;
    for (Complex const& k : search.roots()) {
      if (region.contains(k)) {
        known.push_back(k.real());
      }
    }
    std::sort(known.begin(), known.end(), std::greater<double>());
    double u_cut =
      known.size() >= max_modes ? 0.98 * known[max_modes - 1] : region.u0;
    for (;;) {
      Rectangle part = region;
      part.u0 = std::max(u_cut, region.u0);
      n_total = count_region(part);
      if (n_total < 0 || n_total >= static_cast<int>(max_modes) ||
          part.u0 <= region.u0) {
        region = part;
        break;
      }
      u_cut = part.u0 - (region.u1 - part.u0);
    }
  } else {
    n_total = count_region(region);
  }

  bool const complete = n_total >= 0 && search.divide(region, n_total, 0);
  if (not complete) {
    ++st.unconfirmed;
  }

  std::vector<Complex> ans;
  for (Complex const& k : search.roots()) {
    if (not region.contains(k)) {
      continue;
    }
    // A root on the real axis (no attenuation) may come out with an
    // imaginary part of either sign because of rounding.
    if (k.imag() > 1e-10 * k.real()) {
      ++st.negative_attenuation;
      continue;
    }
    ans.push_back(k);
  }
  std::sort(ans.begin(), ans.end(), [](Complex const& a, Complex const& b) {
    return a.real() > b.real();
  });
  if (max_modes > 0 && ans.size() > max_modes) {
    ans.resize(max_modes);
  }
  return ans;
}

} // namespace swd
