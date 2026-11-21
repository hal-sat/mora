// Number of zeros of an analytic function inside a closed polygon, by the
// argument principle.

#ifndef SWD_DELTA_WINDING_HPP
#define SWD_DELTA_WINDING_HPP

#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

namespace swd {

struct WindingOptions
{
  // The change of the argument between two neighbouring points of the path
  // is kept below this value (rad).
  double max_step = std::numbers::pi / 4.0;
  // The change between two given nodes of a path is accepted without a
  // further point if it is below this value (rad).
  double direct_step = 0.0;
  // A segment is divided at most this many times. Reaching the limit means
  // that the path passes (almost) through a zero.
  int max_depth = 40;
};

struct WindingStatus
{
  // False if a segment could not be resolved (a zero on the path).
  bool resolved = true;
};

namespace detail {

template<typename Function>
double
argument_change_recursive(Function& f,
                          std::complex<double> a,
                          std::complex<double> b,
                          std::complex<double> fa,
                          std::complex<double> fb,
                          int depth,
                          WindingOptions const& options,
                          WindingStatus& status)
{
  std::complex<double> const m = 0.5 * (a + b);
  std::complex<double> const fm = f(m);
  double const d1 = std::arg(fm / fa);
  double const d2 = std::arg(fb / fm);
  if (std::abs(d1) < options.max_step && std::abs(d2) < options.max_step) {
    return d1 + d2;
  }
  if (depth >= options.max_depth || not std::isfinite(d1 + d2)) {
    status.resolved = false;
    return d1 + d2;
  }
  return argument_change_recursive(f, a, m, fa, fm, depth + 1, options,
                                   status) +
         argument_change_recursive(f, m, b, fm, fb, depth + 1, options,
                                   status);
}

} // namespace detail

// Change of the argument of f (rad) along the polygonal path through the
// given nodes. The nodes must be close enough to each other for the argument
// to change by much less than 2 pi from one node to the next; a piece along
// which it changes by more than direct_step is divided adaptively.
template<typename Function>
double
argument_change(Function& f,
                std::vector<std::complex<double>> const& nodes,
                WindingOptions const& options,
                WindingStatus& status)
{
  double total = 0.0;
  std::complex<double> z0 = nodes[0];
  std::complex<double> f0 = f(z0);
  for (size_t i = 1; i < nodes.size(); ++i) {
    std::complex<double> const z1 = nodes[i];
    std::complex<double> const f1 = f(z1);
    double const d = std::arg(f1 / f0);
    if (std::abs(d) < options.direct_step) {
      total += d;
    } else {
      total += detail::argument_change_recursive(f, z0, z1, f0, f1, 0,
                                                 options, status);
    }
    z0 = z1;
    f0 = f1;
  }
  return total;
}

} // namespace swd

#endif
