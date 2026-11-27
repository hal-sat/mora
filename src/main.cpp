// Command-line interface of MoRa.

#include "mora/curves.hpp"

#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

namespace fs = std::filesystem;

char const* const usage = R"(Usage: mora -if <profile> [options]

MoRa: programs for finding Modes of Rayleigh waves.

Phase velocities, medium responses and ellipticities of Rayleigh waves in a
layered half-space, and their attenuation coefficients if the profile has Qp
and Qs.

  -if,  --input-file <path>            profile: one line per layer,
                                       "thickness, Vp, Vs, rho[, Qp, Qs[,
                                       alpha_Qp, alpha_Qs]]"; the last line
                                       is the half-space (thickness "infty").
                                       With the exponents alpha_Qp and
                                       alpha_Qs, Q is nearly
                                       Q (f / f0)^alpha (Mueller, 1983)
  -od,  --output-directory <path>      default: <profile>_results_mora/
  -nfp, --num-frequency-points <n>     number of frequency intervals; the
                                       frequencies are fmin + (fmax - fmin)
                                       / n * i for i = 0 to n (default 250)
  -lbf, --lower-bound-frequency <Hz>   fmin (default 0)
  -ubf, --upper-bound-frequency <Hz>   fmax (default 25)
  -mm,  --max-modes <n>                only the n modes with the lowest
                                       phase velocities (default: all)
  -nmr, --no-medium-response           do not compute the medium responses
  -ne,  --no-ellipticity               do not compute the ellipticities
  -el,  --elastic                      ignore Qp, Qs and their exponents
  -f0,  --reference-frequency <Hz>     frequency at which Vp, Vs, Qp and Qs
                                       of the profile are defined
                                       (viscoelastic medium only). Vp and Vs
                                       then depend on the frequency: the
                                       constant-Q model of Kjartansson (1979)
                                       where the exponent is 0. Required if
                                       an exponent is not 0
  -mar, --max-attenuation-ratio <x>    modes with alpha / Re(k) up to x are
                                       searched for (default 0.3;
                                       viscoelastic medium only)
        --no-verify                    do not count the roots of an elastic
                                       medium (faster, may miss modes)
  -h,   --help
)";

struct Arguments
{
  std::string input_file;
  std::string output_directory;
  int nf = 250;
  double fmin = 0.0;
  double fmax = 25.0;
  mora::CurveOptions options;
};

Arguments
parse(int argc, char** argv)
{
  Arguments args;
  auto const value = [&](int& i) -> std::string {
    if (i + 1 >= argc) {
      throw std::runtime_error(std::string{ argv[i] } + " needs a value");
    }
    return argv[++i];
  };
  auto const number = [&](int& i) {
    std::string const name = argv[i];
    std::string const v = value(i);
    try {
      size_t pos = 0;
      double const x = std::stod(v, &pos);
      if (pos != v.size()) {
        throw std::invalid_argument(v);
      }
      return x;
    } catch (std::exception const&) {
      throw std::runtime_error(name + ": " + v + " is not a number");
    }
  };

  for (int i = 1; i < argc; ++i) {
    std::string const a = argv[i];
    if (a == "-h" || a == "--help") {
      std::cout << usage;
      std::exit(0);
    } else if (a == "-if" || a == "--input-file") {
      args.input_file = value(i);
    } else if (a == "-od" || a == "--output-directory") {
      args.output_directory = value(i);
    } else if (a == "-nfp" || a == "--num-frequency-points") {
      double const x = number(i);
      if (x != std::floor(x)) {
        throw std::runtime_error(a + " must be an integer");
      }
      args.nf = static_cast<int>(x);
    } else if (a == "-lbf" || a == "--lower-bound-frequency") {
      args.fmin = number(i);
    } else if (a == "-ubf" || a == "--upper-bound-frequency" ||
               a == "--upper-bound_frequency") {
      args.fmax = number(i);
    } else if (a == "-mm" || a == "--max-modes") {
      double const x = number(i);
      if (x != std::floor(x) || x < 1.0) {
        throw std::runtime_error(a + " must be a positive integer");
      }
      args.options.max_modes = static_cast<int>(x);
    } else if (a == "-nmr" || a == "--no-medium-response") {
      args.options.medium_response = false;
    } else if (a == "-ne" || a == "--no-ellipticity") {
      args.options.ellipticity = false;
    } else if (a == "-el" || a == "--elastic") {
      args.options.ignore_attenuation = true;
    } else if (a == "-f0" || a == "--reference-frequency") {
      args.options.reference_frequency = number(i);
    } else if (a == "-mar" || a == "--max-attenuation-ratio") {
      args.options.viscoelastic.max_attenuation_ratio = number(i);
    } else if (a == "--no-verify") {
      args.options.elastic.verify = false;
    } else {
      throw std::runtime_error("unknown option " + a);
    }
  }

  if (args.input_file.empty()) {
    throw std::runtime_error("-if (--input-file) is required");
  }
  if (args.nf < 1) {
    throw std::runtime_error("--num-frequency-points must be positive");
  }
  if (args.fmin < 0.0 || not(args.fmax > args.fmin)) {
    throw std::runtime_error("0 <= fmin < fmax must hold");
  }
  if (args.options.reference_frequency &&
      not(*args.options.reference_frequency > 0.0)) {
    throw std::runtime_error("--reference-frequency must be positive");
  }
  if (not(args.options.viscoelastic.max_attenuation_ratio > 0.0)) {
    throw std::runtime_error("--max-attenuation-ratio must be positive");
  }
  return args;
}

// Frequency followed by the value of every mode; nan where a mode does not
// exist.
void
write_table(fs::path const& path,
            std::vector<double> const& frequency,
            std::vector<std::vector<double>> const& table,
            size_t n_modes)
{
  std::ofstream out{ path };
  if (not out) {
    throw std::runtime_error("cannot write " + path.string());
  }
  out << std::setprecision(18) << std::scientific;
  for (size_t i = 0; i < table.size(); ++i) {
    out << frequency[i];
    for (size_t j = 0; j < n_modes; ++j) {
      out << ", ";
      if (j < table[i].size() && not std::isnan(table[i][j])) {
        out << table[i][j];
      } else {
        out << "nan";
      }
    }
    out << "\n";
  }
}

int
run(int argc, char** argv)
{
  Arguments const args = parse(argc, argv);

  fs::path const input = fs::absolute(args.input_file);
  mora::Profile const profile = mora::Profile::read(input.string());
  bool const viscoelastic =
    profile.has_attenuation && not args.options.ignore_attenuation;
  if (args.options.reference_frequency && not viscoelastic) {
    throw std::runtime_error(
      "--reference-frequency requires a profile with Qp and Qs, and cannot "
      "be used with --elastic");
  }

  bool const power_law = viscoelastic && profile.has_frequency_dependent_q();
  if (power_law && not args.options.reference_frequency) {
    throw std::runtime_error(
      "-f0 (--reference-frequency) is required because alpha_Qp or alpha_Qs "
      "of the profile is not zero");
  }

  fs::path output = args.output_directory.empty()
                      ? input.parent_path() /
                          (input.stem().string() + "_results_mora")
                      : fs::absolute(args.output_directory);
  fs::create_directories(output);

  std::vector<double> frequency(args.nf + 1);
  for (int i = 0; i <= args.nf; ++i) {
    frequency[i] = args.fmin + (args.fmax - args.fmin) / args.nf * i;
  }

  auto const start = std::chrono::steady_clock::now();
  mora::Curves const curves =
    mora::compute_curves(profile, frequency, args.options);
  double const seconds = std::chrono::duration<double>(
                           std::chrono::steady_clock::now() - start)
                           .count();

  size_t const n_modes = std::max<size_t>(curves.max_modes(), 1);
  write_table(output / "Rayl_phvs.csv", frequency, curves.phase_velocity,
              n_modes);
  if (args.options.medium_response) {
    write_table(output / "Rayl_medium_responses.csv", frequency,
                curves.medium_response, n_modes);
  } else {
    fs::remove(output / "Rayl_medium_responses.csv");
  }
  if (args.options.ellipticity) {
    write_table(output / "Rayl_ellipticities.csv", frequency,
                curves.ellipticity, n_modes);
  } else {
    fs::remove(output / "Rayl_ellipticities.csv");
  }
  if (args.options.ellipticity && viscoelastic) {
    write_table(output / "Rayl_ellipticity_phases.csv", frequency,
                curves.ellipticity_phase, n_modes);
  } else {
    fs::remove(output / "Rayl_ellipticity_phases.csv");
  }
  // Remove the output of an earlier run with the other kind of medium.
  if (viscoelastic) {
    write_table(output / "Rayl_attens.csv", frequency, curves.attenuation,
                n_modes);
  } else {
    fs::remove(output / "Rayl_attens.csv");
  }

  {
    std::ofstream out{ output / "employed_params.txt" };
    out << "nf = " << args.nf << " intervals\n";
    out << "fmin = " << args.fmin << " Hz\n";
    out << "fmax = " << args.fmax << " Hz\n";
    out << "df = " << (args.fmax - args.fmin) / args.nf << " Hz\n";
    out << "max_modes = "
        << (args.options.max_modes > 0
              ? std::to_string(args.options.max_modes)
              : std::string{ "all" })
        << "\n";
    if (viscoelastic) {
      out << "medium = viscoelastic\n";
      if (args.options.reference_frequency) {
        out << "velocity_model = "
            << (power_law ? "Mueller (1983) where the exponent of Q is not "
                            "zero, Kjartansson (1979) elsewhere"
                          : "Kjartansson (1979)")
            << "\n";
        out << "reference_frequency = " << *args.options.reference_frequency
            << " Hz\n";
        if (power_law) {
          out << "lowest_frequency = "
              << profile.lowest_frequency(*args.options.reference_frequency)
              << " Hz\n";
        }
      } else {
        out << "velocity_model = frequency independent\n";
        out << "reference_frequency = None\n";
      }
      out << "max_attenuation_ratio = "
          << args.options.viscoelastic.max_attenuation_ratio << "\n";
    } else {
      out << "medium = elastic"
          << (profile.has_attenuation
                ? " (Qp and Qs of the profile were ignored)"
                : "")
          << "\n";
      out << "verify = " << (args.options.elastic.verify ? "yes" : "no")
          << "\n";
    }
  }

  size_t n_roots = 0;
  for (size_t i = 0; i < curves.phase_velocity.size(); ++i) {
    if (frequency[i] > 0.0) {
      n_roots += curves.phase_velocity[i].size();
    }
  }
  std::cout << (viscoelastic ? "viscoelastic" : "elastic") << " medium, "
            << profile.layers.size() << " layers, " << frequency.size()
            << " frequencies, up to " << curves.max_modes() << " modes, "
            << n_roots << " roots in " << std::setprecision(3) << seconds
            << " s\n";
  std::cout << "results: " << output.string() << "\n";

  long unconfirmed = 0;
  if (viscoelastic) {
    unconfirmed = curves.viscoelastic_stats.unconfirmed;
    if (curves.viscoelastic_stats.negative_attenuation > 0) {
      std::cerr << "note: "
                << curves.viscoelastic_stats.negative_attenuation
                << " root(s) with a negative attenuation coefficient were "
                   "found and not written.\n";
    }
  } else if (args.options.elastic.verify) {
    unconfirmed = curves.elastic_stats.unconfirmed;
  }
  if (unconfirmed > 0) {
    std::cerr << "warning: the number of modes could not be confirmed at "
              << unconfirmed << " frequency point(s); modes may be missing "
                                "there.\n";
  }
  return 0;
}

} // namespace

int
main(int argc, char** argv)
{
  try {
    return run(argc, argv);
  } catch (std::exception const& e) {
    std::cerr << "mora: error: " << e.what() << "\n";
    return 1;
  }
}
