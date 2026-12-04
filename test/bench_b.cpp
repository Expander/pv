#include "alt.hpp"
#include "bench.hpp"
#include "pv.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

/*
 * Benchmark of the B0 implementations.
 *
 * All functions are called with the same points.  The measurement is
 * repeated, where the functions are run alternately, so that slow
 * changes of the CPU frequency or the system load affect all functions
 * equally.  External disturbances only increase the run-time, so the
 * minimum is the most robust quantity to compare.
 *
 * The run-times depend strongly on the input, so they should only be
 * compared within the same input set.
 *
 * The implementations b0_degrassi and b0_neg are not included, because
 * they are imprecise near thresholds.
 *
 * On CPUs with different types of cores the benchmark should be pinned
 * to one core, e.g. with: taskset -c 0 ./bench_b
 */

namespace {

using Point = std::array<double, 4>; // s, x, y, q
using Points = std::vector<Point>;

struct Function {
   std::string name;
   double (*fn)(double, double, double, double);
};

const int N_points = 200000;   // number of points per input set
const int N_repetitions = 20;  // number of measurements per function

/// returns run-time per function call in ns
double time_per_call(const Function& f, const Points& points)
{
   const auto fn = f.fn;

   const auto time = pv::bench::time_in_seconds([&] {
      for (const auto& p: points) {
         pv::bench::do_not_optimize(fn(p[0], p[1], p[2], p[3]));
      }
   });

   return 1e9*time/points.size();
}

void bench(const std::string& title, const std::vector<Function>& functions,
           const Points& points)
{
   const std::size_t N = functions.size();
   std::vector<std::vector<double>> times(N);

   // warm-up
   for (const auto& f: functions) {
      time_per_call(f, points);
   }

   for (int n = 0; n < N_repetitions; ++n) {
      for (std::size_t i = 0; i < N; ++i) {
         const std::size_t k = (i + n) % N; // vary the order
         times[k].push_back(time_per_call(functions[k], points));
      }
   }

   std::printf("%s\n%s\n", std::string(38, '-').c_str(), title.c_str());
   std::printf("%-12s %12s %12s\n", "", "min [ns]", "median [ns]");

   for (std::size_t i = 0; i < N; ++i) {
      std::printf("%-12s %12.1f %12.1f\n", functions[i].name.c_str(),
                  pv::bench::minimum(times[i]), pv::bench::median(times[i]));
   }
}

std::vector<double> uniform(double min, double max)
{
   return pv::bench::generate_random_scalars<double>(N_points, min, max);
}

/// random numbers 10^z with uniformly distributed z
std::vector<double> log_uniform(double min_exponent, double max_exponent)
{
   auto v = uniform(min_exponent, max_exponent);
   std::transform(v.begin(), v.end(), v.begin(),
                  [] (double z) { return std::pow(10.0, z); });
   return v;
}

Points make_points(const std::vector<double>& s, const std::vector<double>& x,
                   const std::vector<double>& y)
{
   const auto q = uniform(0, 4);
   Points points(N_points);

   for (int i = 0; i < N_points; ++i) {
      points[i] = {s[i], x[i], y[i], q[i]};
   }

   return points;
}

/// x ~ y with relative difference 10^-10 ... 10^-2
Points make_nearly_equal_masses()
{
   const auto s = uniform(0, 4);
   const auto y = uniform(0, 4);
   const auto delta = log_uniform(-10, -2);
   auto x = y;

   for (int i = 0; i < N_points; ++i) {
      x[i] *= 1 - delta[i];
   }

   return make_points(s, x, y);
}

/// s ~ (sqrt(x) + sqrt(y))^2 with relative difference 10^-15 ... 10^-2,
/// above and below the threshold
Points make_threshold()
{
   const auto x = uniform(0, 4);
   const auto y = uniform(0, 4);
   const auto delta = log_uniform(-15, -2);
   const auto sign = uniform(-1, 1);
   std::vector<double> s(N_points);

   for (int i = 0; i < N_points; ++i) {
      const double sum = std::sqrt(x[i]) + std::sqrt(y[i]);
      s[i] = sum*sum*(1 + std::copysign(delta[i], sign[i]));
   }

   return make_points(s, x, y);
}

} // anonymous namespace

int main()
{
   const Function b0       = {"B0"      , [] (double s, double x, double y, double q) { return pv::reb0(s, x, y, q); }};
   const Function gpt      = {"ChatGPT" , [] (double s, double x, double y, double q) { return pv::b0_gpt_astra(s, x, y, q); }};
   const Function softsusy = {"SOFTSUSY", [] (double s, double x, double y, double q) { return pv::b0_softsusy(s, x, y, q); }};

   const std::vector<Function> all = {b0, gpt, softsusy};

   std::printf("B0: run-time per call, %d points, %d repetitions\n",
               N_points, N_repetitions);

   bench("s, x, y uniform in [0, 4]", all,
         make_points(uniform(0, 4), uniform(0, 4), uniform(0, 4)));
   bench("s, x, y log-uniform in [1e-6, 1e6]", all,
         make_points(log_uniform(-6, 6), log_uniform(-6, 6), log_uniform(-6, 6)));
   bench("nearly equal masses", all, make_nearly_equal_masses());
   bench("close to threshold", all, make_threshold());
   // of the functions above only B0 supports negative s, x, y
   bench("s, x, y uniform in [-4, 4]", {b0},
         make_points(uniform(-4, 4), uniform(-4, 4), uniform(-4, 4)));

   return 0;
}
