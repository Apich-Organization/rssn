// A tour of the C++ client: build it against the rssn shared library.
//
//   cmake -S bindings/cpp -B build/cpp -DRSSN_ROOT=<repo>
//   cmake --build build/cpp
//   ./build/cpp/rssn_smoke
//
// Or by hand, with the header directory and the C library on the command line:
//
//   g++ -std=c++17 -I bindings/cpp/include -I . tests/smoke.cpp -L<dir> -lrssn
//   -o smoke

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <string>
#include <vector>

#include "rssn/client.hpp"
#include "rssn/constants.hpp"
#include "rssn/ops.hpp"
#include "rssn/scenarios.hpp"
#include "rssn/units.hpp"
#include "rssn/value.hpp"

namespace {

int failures = 0;

void expect(bool condition, const char *what) {
  if (!condition) {
    std::printf("FAIL %s\n", what);
    ++failures;
  } else {
    std::printf("ok   %s\n", what);
  }
}

} // namespace

int main() {
  using namespace rssn::client;

  std::printf("rssn %s\n", Session::version());

  Session session;
  const std::string with_nul("x\0y", 3);
  const auto rejects_nul = [](auto operation) {
    try {
      operation();
      return false;
    } catch (const Error &error) {
      return error.status() == Status::InvalidArgument;
    }
  };
  expect(rejects_nul([&] { session.sym(with_nul); }), "NUL in symbol");
  expect(rejects_nul([&] { session.parse(with_nul); }), "NUL in expression");
  expect(rejects_nul([&] { (void)Term(with_nul); }), "NUL in implicit term");
  expect(rejects_nul([&] { session.value(with_nul); }), "NUL in text value");
  const Term x = session.sym("x");

  const Term mixed_units = session.parse("quantity(3, m) + quantity(4, s)");
  const Term length = session.parse("quantity(2, m)");
  const Answer mixed_units_single = session.compute(mixed_units);
  const auto unit_batch = session.compute_all({mixed_units, length});
  expect(!mixed_units_single.diagnostic_codes.empty(),
         "single answer reports the mismatch");
  expect(unit_batch[0].dimension == mixed_units_single.dimension &&
             unit_batch[0].diagnostic_codes ==
                 mixed_units_single.diagnostic_codes &&
             unit_batch[1].dimension == "Length" &&
             unit_batch[1].diagnostic_codes.empty(),
         "batch dimensions and diagnostics stay with their requests");

  // A symbolic request, reduced to a closed form.
  const Answer derivative = session.compute(diff(sin(x) * cos(x), x));
  std::printf("d/dx sin(x)cos(x) = %s\n", derivative.text.c_str());
  expect(derivative.text == "cos(2*x)", "derivative is cos(2*x)");
  expect(!derivative.latex().empty(), "latex is non-empty");

  // The same request, evaluated.
  Config numeric;
  numeric.numeric(1e-12).bind("x", 0.0);
  const Answer at_zero = session.compute(diff(sin(x) * cos(x), x), &numeric);
  expect(at_zero.value.has_value() && std::abs(*at_zero.value - 1.0) < 1e-12,
         "derivative at x = 0 is 1");

  // Text is parsed as infix; numbers become exact literals.
  const Answer factored = session.compute(session.parse("factorint(360)"));
  std::printf("factorint(360) = %s\n", factored.text.c_str());

  // A matrix comes back as a flat row-major array with its shape.
  const Term matrix = session.parse(
      "matmul(list(list(1, 2), list(3, 4)), list(list(0, 1), list(1, 0)))");
  std::vector<std::size_t> shape;
  const std::vector<double> entries =
      session.compute(matrix).term.tensor(&shape);
  std::printf("matrix %zux%zu:", shape.empty() ? 0 : shape[0],
              shape.size() < 2 ? 0 : shape[1]);
  for (double entry : entries) {
    std::printf(" %g", entry);
  }
  std::printf("\n");
  expect(shape.size() == 2 && shape[0] == 2 && shape[1] == 2, "matrix is 2x2");

  // Arithmetic operators build requests.
  const Term polynomial = x * x + x * 2.0 + 1.0;
  std::printf("x^2 + 2x + 1 = %s\n", session.compute(polynomial).text.c_str());

  // The sugar: subtraction, division and negation are `add`/`mul`/`pow`
  // built the way the engine builds them.
  expect((x - 1).text() == "x - 1", "x - 1 is a subtraction");
  expect((1 - x).text() == "1 - x", "1 - x is a subtraction");
  expect((-x).text() == "-x", "negation is a product with -1");
  expect((x / 2).text() == "x/2", "x / 2 is a quotient");
  expect((2 / x).text() == "2/x", "2 / x is a quotient");
  expect(session.compute((x * x - 1) / (x - 1)).text == "x + 1",
         "ratio simplifies");

  // Batch computation.
  const std::vector<Term> requests = {
      session.parse("diff(x^3, x)"),
      session.parse("integral(x^2, x)"),
      session.parse("solve(x^2 - 4, x)"),
  };
  const std::vector<Answer> answers = session.compute_all(requests);
  for (const Answer &answer : answers) {
    std::printf("  batch: %s\n", answer.text.c_str());
  }
  expect(answers.size() == 3, "three batch answers");
  Session other;
  const Term foreign = other.sym("foreign");
  bool foreign_single_rejected = false;
  try {
    (void)session.compute(foreign);
  } catch (const Error &error) {
    foreign_single_rejected = error.status() == Status::InvalidArgument;
  }
  expect(foreign_single_rejected,
         "a single computation rejects term handles from other sessions");
  bool foreign_batch_rejected = false;
  try {
    (void)session.compute_all({x, foreign});
  } catch (const Error &error) {
    foreign_batch_rejected = error.status() == Status::InvalidArgument;
  }
  expect(foreign_batch_rejected,
         "a batch rejects term handles from other sessions");

  // #349: compute_json, compute_bincode, dimension, eval reject foreign terms.
  const auto rejects_invalid_arg = [](auto operation) {
    try {
      operation();
      return false;
    } catch (const Error &error) {
      return error.status() == Status::InvalidArgument;
    }
  };
  expect(rejects_invalid_arg([&] { (void)session.compute_json(foreign); }),
         "compute_json rejects term from another session");
  expect(rejects_invalid_arg([&] { (void)session.compute_bincode(foreign); }),
         "compute_bincode rejects term from another session");
  expect(rejects_invalid_arg([&] { (void)session.dimension(foreign); }),
         "dimension rejects term from another session");
  expect(rejects_invalid_arg([&] { (void)session.eval(foreign); }),
         "eval rejects term from another session");

  // #346 & #350: leading numeric literal and list(0, 0) in non-default session.
  expect((2 * x).session() == session.raw(),
         "2 * x prefers the non-default session");
  expect(session.compute(pow(2, x)).text == "2^x",
         "session.compute(pow(2, x)) succeeds");
  {
    const Term y = session.sym("y");
    const Answer taylor =
        session.compute(mtaylor(sin(x + y), list(x, y), list(0, 0), 3));
    expect(!taylor.text.empty(),
           "mtaylor with list(0, 0) in explicit session succeeds");
  }

  // #412: unsigned integers above INT64_MAX throw InvalidArgument instead of
  // wrapping.
  expect(Term(std::uint64_t{42}).text() == "42",
         "Term(uint64_t) within int64 range succeeds");
  expect(rejects_invalid_arg([] {
           (void)Term(static_cast<std::uint64_t>(
                          std::numeric_limits<std::int64_t>::max()) +
                      1ULL);
         }),
         "Term(uint64_t) above INT64_MAX throws InvalidArgument");

  // Failures carry a status code.
  bool raised = false;
  try {
    (void)session.parse("sin(");
  } catch (const Error &error) {
    raised = true;
    std::printf("parse error: %s: %s\n", status_name(error.status()),
                error.what());
    expect(error.status() == Status::Parse, "parse error has the Parse status");
  }
  expect(raised, "a bad parse raises");

  // The value ABI: operators whose arguments are native objects.
  {
    // #353: C reachability includes operators that require native cells.
    expect(requires_native_value("num_backend_current") &&
               requires_native_value("num_native_device_gpu_probe") &&
               requires_native_value("num_native_root_system_new") &&
               requires_native_value("num_homology_filtration") &&
               !requires_native_value("diff") &&
               !requires_native_value(nullptr),
           "native calls have a separate capability query");
    expect(rejects_invalid_arg(
               [&] { (void)session.apply("num_backend_current", {}); }),
           "a native backend cannot be constructed by term application");
    expect(num_backend_current().kind() == "opaque",
           "the generated native wrapper returns a value");
    const Value backend = session.call_value("num_backend_current");
    expect(backend.kind() == "opaque", "a backend handle is an opaque value");
    const Value name = session.call_value("num_backend_name", backend);
    expect(name.text() == session.current_backend(), "the active backend name");
    bool raised = false;
    try {
      (void)backend.to_term();
    } catch (const Error &) {
      raised = true;
    }
    expect(raised, "a native handle has no term form");

    // #354: cloning an opaque handle is rejected; cloning value payloads works.
    expect(rejects_invalid_arg([&] { (void)backend.clone(); }),
           "cloning an opaque handle throws InvalidArgument");
    expect(std::abs(session.value(1.5).clone().as_f64() - 1.5) < 1e-12,
           "cloning a float value preserves its value");

    // #407: free value_* constructors track session liveness.
    Value kept;
    {
      Session temp;
      kept = value_numbers(temp.raw(), {1.0, 2.0});
      expect(kept.valid() && kept.liveness() != nullptr,
             "value_numbers carries session liveness");
    }
    expect(!kept.valid(), "value_numbers becomes invalid after session ends");
    kept.close();

    const Value tape = session.call_value("num_ad_tape_new", 16LL);
    const Value x0 = session.call_value("num_ad_tape_var", tape, 1.5);
    const Value product = session.call_value(
        "num_ad_var_mul", session.call_value("num_ad_var_sin", x0), x0);
    const Value number = session.call_value("num_ad_var_value", product);
    expect(std::abs(number.as_f64() - std::sin(1.5) * 1.5) < 1e-12,
           "the AD tape evaluates sin(x)*x");
  }

  // Read record fields by name and retain positional access.
  {
    const Value moments =
        session.call_value("num_timeseries_rolling_moments",
                           std::vector<double>{1.0, 3.0, 5.0}, 2, 0);
    expect(moments.field_name(0) == "mean" &&
               moments.field_name(1) == "variance",
           "rolling record exposes its field names");
    expect(moments.field("mean").tensor() == std::vector<double>{2.0, 4.0} &&
               moments.field("variance").tensor() == moments.at(1).tensor(),
           "named record access reads the requested tensor");

    bool missing = false;
    try {
      (void)moments.field("missing");
    } catch (const Error &error) {
      missing = error.status() == Status::InvalidArgument;
    }
    expect(missing, "named record access rejects an unknown field");
  }

  // The manifest is readable.
  expect(Session::manifest_hash() != 0, "manifest hash is non-zero");
  expect(!Session::manifest_json().empty(), "manifest JSON is non-empty");

  // Units and constants travel with the manifest.
  expect(lookup_unit("m") != nullptr, "metre is in the unit table");
  expect(std::string(lookup_unit("metre")->name) == "m", "metre resolves to m");
  expect(lookup_constant("c") != nullptr, "the speed of light is in the table");
  expect(std::abs(constant_value(*lookup_constant("c")) - 299792458.0) < 1e-6,
         "the speed of light is exact");

  // The operator table answers a lookup by name.
  const OpSpec *spec = op_spec("diff");
  expect(spec != nullptr && spec->min_arity == 2 && spec->max_arity == 2,
         "diff takes two arguments");
  expect(op_spec("definitely_not_an_operator") == nullptr,
         "an unknown name is not registered");

  // #348: all 17 operator aliases resolve via op_spec().
  const char *aliases[] = {
      "airy_ai",   "airy_ai_prime", "airy_bi",     "airy_bi_prime",
      "anger_j",   "bessel_i",      "bessel_j",    "bessel_k",
      "bessel_y",  "chebyshev_t",   "chebyshev_u", "erfc_inv",
      "fresnel_c", "fresnel_s",     "lambert_w",   "lambert_w_m1",
      "weber_e",
  };
  bool all_aliases_found = true;
  for (const char *alias : aliases) {
    if (op_spec(alias) == nullptr) {
      all_aliases_found = false;
      break;
    }
  }
  expect(all_aliases_found, "all 17 operator aliases resolve in op_spec");

  // #351: nullptr guards on lookup and array overloads.
  expect(op_spec(nullptr) == nullptr, "op_spec(nullptr) returns nullptr");
  expect(find_unit(nullptr) == nullptr, "find_unit(nullptr) returns nullptr");
  expect(lookup_unit(nullptr) == nullptr,
         "lookup_unit(nullptr) returns nullptr");
  expect(lookup_constant(nullptr) == nullptr,
         "lookup_constant(nullptr) returns nullptr");
  expect(lookup_scenario(nullptr) == nullptr,
         "lookup_scenario(nullptr) returns nullptr");
  const auto rejects_null_arg = [](auto operation) {
    try {
      operation();
      return false;
    } catch (const Error &error) {
      return error.status() == Status::NullArgument;
    }
  };
  expect(rejects_null_arg([&] { (void)session.apply("add", nullptr, 2); }),
         "Session::apply rejects null array with count > 0");
  expect(rejects_null_arg([] { (void)apply("add", nullptr, 2); }),
         "free apply rejects null array with count > 0");
  expect(
      rejects_null_arg([&] { (void)session.call_values("add", nullptr, 2); }),
      "Session::call_values rejects null array with count > 0");

  // A simulation, and its catalog.
  expect(lookup_scenario("ising") != nullptr,
         "ising is in the scenario catalog");
  const std::string simulation = Session::run_scenario(
      "poisson_multigrid", R"({"dim": 2, "n": 9, "tol": 1e-8})");
  expect(simulation.find("converged") != std::string::npos,
         "the multigrid run converged");
  bool simulation_raised = false;
  try {
    (void)Session::run_scenario("no_such_scenario");
  } catch (const Error &error) {
    simulation_raised = error.status() == Status::Simulation;
  }
  expect(simulation_raised, "an unknown scenario is a Simulation error");

  std::printf("%s\n", failures == 0 ? "all checks passed" : "FAILURES");
  return failures == 0 ? 0 : 1;
}
