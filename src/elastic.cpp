#include "swd_delta/elastic.hpp"

#include "swd_delta/delta_matrix.hpp"
#include "swd_delta/winding.hpp"

#include <boost/math/tools/minima.hpp>
#include <boost/math/tools/toms748_solve.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

namespace swd {

namespace {

using Complex = std::complex<double>;

Medium<Complex>
to_complex(Medium<double> const& medium)
{
  Medium<Complex> ans;
  ans.vp.assign(medium.vp.begin(), medium.vp.end());
  ans.vs.assign(medium.vs.begin(), medium.vs.end());
  ans.rho = medium.rho;
  ans.thickness = medium.thickness;
  return ans;
}

// The search for the roots at one frequency.
class Search
{
public:
  Search(double omega,
         Medium<double> const& medium,
         ElasticOptions const& options,
         ElasticStats& stats)
    : omega_(omega)
    , medium_(medium)
    , complex_medium_(to_complex(medium))
    , options_(options)
    , stats_(stats)
  {
    winding_options_.direct_step = options.direct_step;
    double vs_min = medium.vs[0];
    for (double v : medium.vs) {
      vs_min = std::min(vs_min, v);
    }
    c_min_ = 0.8 * vs_min;
    // Just below the S-wave velocity of the half-space, where the secular
    // function has a branch point.
    c_max_ = medium.vs.back() * (1.0 - 1e-12);
    full_range_height_ =
      0.25 * (omega / c_min_ - omega / c_max_) /
      std::max(predicted_mode_count(omega, c_max_, medium), 1.0);
  }

  double c_min() const { return c_min_; }
  WindingOptions& winding_options() { return winding_options_; }
  double c_max() const { return c_max_; }

  double f(double c)
  {
    ++stats_.real_evaluations;
    return secular_function(omega_, omega_ / c, medium_);
  }

  // Root between a and b, at which the signs differ.
  double solve(double a, double b, double fa, double fb)
  {
    auto const tol = [this](double lo, double hi) {
      return hi - lo <= options_.tolerance * hi;
    };
    boost::uintmax_t max_iter = 200;
    auto const bracket = boost::math::tools::toms748_solve(
      [this](double c) { return f(c); }, a, b, fa, fb, tol, max_iter);
    return 0.5 * (bracket.first + bracket.second);
  }

  // Phase velocities from c_low to c_high (both included) that are placed
  // so that the predicted number of modes increases by at most
  // 1 / samples_per_mode from one to the next.
  std::vector<double> samples(double c_low, double c_high)
  {
    double const step_in_count = 1.0 / options_.samples_per_mode;
    double const n_low = predicted_mode_count(omega_, c_low, medium_);
    double const n_high = predicted_mode_count(omega_, c_high, medium_);
    double const dc_max =
      (c_high - c_low) / (std::floor(n_high - n_low) + 1.0) * step_in_count;

    std::vector<double> cs{ c_low };
    double c0 = c_low;
    double n0 = n_low;
    while (c0 < c_high) {
      double c1 = std::min(c0 + dc_max, c_high);
      double n1 = predicted_mode_count(omega_, c1, medium_);
      while (n1 - n0 > step_in_count && c1 - c0 > 1e-12 * c0) {
        c1 = c0 + 0.5 * (c1 - c0);
        n1 = predicted_mode_count(omega_, c1, medium_);
      }
      cs.push_back(c1);
      c0 = c1;
      n0 = n1;
    }
    return cs;
  }

  // Number of roots between c_low and c_high, or -1.
  int count(double c_low, double c_high)
  {
    int n = count_once(c_low, c_high, winding_options_, 1);
    if (n < 0) {
      // The change of the argument was not a multiple of pi: follow the
      // path again with every piece checked at its middle and twice as many
      // pieces.
      WindingOptions strict = winding_options_;
      strict.direct_step = 0.0;
      n = count_once(c_low, c_high, strict, 2);
    }
    return n;
  }

  int count_once(double c_low,
                 double c_high,
                 WindingOptions const& winding_options,
                 int refinement)
  {
    // By the argument principle, the number of the zeros inside a closed
    // path is the change of the argument along it over 2 pi. The secular
    // function of an elastic medium takes conjugate values at conjugate
    // wavenumbers and is real on the real axis, so that the lower half of a
    // path that is symmetric about the real axis contributes as much as the
    // upper half: the number is the change along the upper half over pi.
    //
    // The upper half runs at a constant height of a quarter of the mean
    // distance between the predicted modes: low enough to keep the complex
    // roots of the elastic medium, which are not modes, outside, and high
    // enough for the argument to change slowly along it. Its pieces are half
    // as long as the height, so that the argument changes by less than
    // 0.5 rad per root below a piece; it would take more than ten roots
    // below a single piece for a turn of 2 pi to go unnoticed.
    double const k_low = omega_ / c_high;
    double const k_high = omega_ / c_low;
    double const predicted = predicted_mode_count(omega_, c_high, medium_) -
                             predicted_mode_count(omega_, c_low, medium_);
    // A part of the range (a division of an interval, or the range of the
    // lowest modes only) uses the height of the whole range if that is
    // lower, since a higher path would take in complex roots.
    double const height =
      std::min(0.25 * (k_high - k_low) / std::max(predicted, 1.0),
               full_range_height_);
    int const n_pieces =
      refinement *
      std::max(8, static_cast<int>(std::ceil(2.0 * (k_high - k_low) / height)));

    std::vector<Complex> nodes;
    nodes.reserve(n_pieces + 5);
    nodes.push_back(Complex{ k_high, 0.0 });
    nodes.push_back(Complex{ k_high, 0.5 * height });
    for (int j = 0; j <= n_pieces; ++j) {
      double const k =
        k_high + (k_low - k_high) * (static_cast<double>(j) / n_pieces);
      nodes.push_back(Complex{ k, height });
    }
    nodes.push_back(Complex{ k_low, 0.5 * height });
    nodes.push_back(Complex{ k_low, 0.0 });

    auto g = [this](Complex k) {
      ++stats_.complex_evaluations;
      return secular_function(omega_, k, complex_medium_);
    };
    WindingStatus status;
    double const change =
      argument_change(g, nodes, winding_options, status);
    double const number = change / std::numbers::pi;
    int const rounded = static_cast<int>(std::lround(number));
    if (not status.resolved || std::abs(number - rounded) > 0.05 ||
        rounded < 0) {
      return -1;
    }
    return rounded;
  }

  // Finds the roots in (a, b) that are not in found (sorted), given that
  // there are n_total roots in the interval. fa and fb are the values at
  // the ends. Returns false if the interval could not be resolved.
  bool recover(double a,
               double b,
               double fa,
               double fb,
               int n_total,
               std::vector<double>& found,
               int depth)
  {
    auto const first = std::lower_bound(found.begin(), found.end(), a);
    auto const last = std::upper_bound(found.begin(), found.end(), b);
    int const n_found = static_cast<int>(last - first);
    if (n_total == n_found) {
      return true;
    }
    if (n_total < n_found || depth > 60) {
      return false;
    }

    if (n_found == 0 && n_total == 1) {
      if (fa * fb < 0.0) {
        insert(found, solve(a, b, fa, fb));
        return true;
      }
      return false;
    }

    if (n_found == 0 && n_total == 2 && fa * fb > 0.0) {
      // Two roots close to each other: between them the function has an
      // extremum on the other side of zero. The minimization may end up at
      // another extremum if the interval is wide; the interval is then
      // divided further below.
      double const sign = fa > 0.0 ? 1.0 : -1.0;
      boost::uintmax_t max_iter = 100;
      auto const minimum = boost::math::tools::brent_find_minima(
        [this, sign](double c) { return sign * f(c); }, a, b, 40, max_iter);
      if (minimum.second < 0.0) {
        double const fm = sign * minimum.second;
        insert(found, solve(a, minimum.first, fa, fm));
        insert(found, solve(minimum.first, b, fm, fb));
        return true;
      }
    }

    if (b - a < 1e-10 * b) {
      // Roots that cannot be separated on the real axis: a pair of complex
      // roots next to the real axis, which are not modes.
      return n_found == 0 && n_total == 2;
    }

    // Divide the interval at a point that is not a root.
    double m = 0.5 * (a + b);
    double fm = f(m);
    for (int i = 0; i < 8 && not(std::abs(fm) > 0.0); ++i) {
      m = a + (b - a) * (0.5 + 0.03 * (i + 1));
      fm = f(m);
    }
    int n_left = count(a, m);
    for (int i = 0; i < 4 && (n_left < 0 || n_left > n_total); ++i) {
      // The point of division may be too close to a root; move it.
      m = a + (b - a) * (0.37 + 0.07 * i);
      fm = f(m);
      n_left = count(a, m);
    }
    if (n_left < 0 || n_left > n_total) {
      return false;
    }
    bool const ok_left = recover(a, m, fa, fm, n_left, found, depth + 1);
    bool const ok_right =
      recover(m, b, fm, fb, n_total - n_left, found, depth + 1);
    return ok_left && ok_right;
  }

  void insert(std::vector<double>& found, double c)
  {
    found.insert(std::upper_bound(found.begin(), found.end(), c), c);
    ++stats_.recovered;
  }

private:
  double omega_;
  Medium<double> const& medium_;
  Medium<Complex> complex_medium_;
  ElasticOptions const& options_;
  ElasticStats& stats_;
  WindingOptions winding_options_;
  double c_min_;
  double c_max_;
  double full_range_height_;
};

} // namespace

double
predicted_mode_count(double omega, double c, Medium<double> const& medium)
{
  double sum = 0.0;
  for (size_t i = 0; i + 1 < medium.size(); ++i) {
    for (double v : { medium.vp[i], medium.vs[i] }) {
      if (c > v) {
        sum += std::sqrt(1.0 / (v * v) - 1.0 / (c * c)) * medium.thickness[i];
      }
    }
  }
  return sum * omega / std::numbers::pi;
}

int
count_elastic_roots(double omega,
                    Medium<double> const& medium,
                    double c_low,
                    double c_high,
                    ElasticStats* stats)
{
  ElasticStats local;
  ElasticOptions const options;
  Search search{ omega, medium, options, stats ? *stats : local };
  return search.count(c_low, c_high);
}

std::vector<double>
elastic_phase_velocities(double omega,
                         Medium<double> const& medium,
                         ElasticOptions const& options,
                         ElasticStats* stats)
{
  ElasticStats local;
  ElasticStats& st = stats ? *stats : local;
  Search search{ omega, medium, options, st };
  double const c_min = search.c_min();
  double const c_max = search.c_max();

  // First pass: sign changes between the samples.
  std::vector<double> const cs = search.samples(c_min, c_max);
  std::vector<double> roots;
  double c0 = cs[0];
  double f0 = search.f(c0);
  double const f_min = f0;
  size_t const max_modes = static_cast<size_t>(std::max(options.max_modes, 0));
  for (size_t j = 1; j < cs.size(); ++j) {
    double const c1 = cs[j];
    double const f1 = search.f(c1);
    if (f0 * f1 < 0.0) {
      roots.push_back(search.solve(c0, c1, f0, f1));
    } else if (f1 == 0.0) {
      roots.push_back(c1);
    }
    c0 = c1;
    f0 = f1;
    // Enough modes: the search, and the count below, end at this sample.
    if (max_modes > 0 && roots.size() >= max_modes && f1 != 0.0) {
      break;
    }
  }
  double const c_end = c0;
  double const f_max = f0;

  if (options.verify) {
    int const n = search.count(c_min, c_end);
    bool ok = n >= 0;
    if (ok && n != static_cast<int>(roots.size())) {
      ok = search.recover(c_min, c_end, f_min, f_max, n, roots, 0);
    }
    if (not ok) {
      ++st.unconfirmed;
    }
  }

  if (max_modes > 0 && roots.size() > max_modes) {
    roots.resize(max_modes);
  }
  return roots;
}

} // namespace swd
