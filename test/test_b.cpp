#include "alt.hpp"
#include "pv.hpp"
#include "read_data.hpp"
#include "test.hpp"
#include <cmath>


TEST_CASE("B0 grid")
{
   const std::string filename =
      std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "B0.txt";
   const auto data = read_from_file(filename);

   for (const auto& v: data) {
      if (v.size() < 6) {
         continue;
      }

      const double s = v.at(0);
      const double x = v.at(1);
      const double y = v.at(2);
      const double q = v.at(3);
      const double b = v.at(4);
      // const double im = v.at(5);

      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);

      // At the threshold s = (sqrt(x) + sqrt(y))^2 B0 depends on the
      // square root of the distance to the threshold. The reference
      // values are for decimal arguments, so rounding the arguments to
      // double (relative error ~1e-16) changes B0 by ~1e-8.
      const double sth = std::pow(std::sqrt(x) + std::sqrt(y), 2);
      const bool at_threshold = x > 0 && y > 0 && std::abs(s - sth) < 1e-14*s;

      CHECK_CLOSE(pv::reb0(s, x, y, q), b, (at_threshold ? 1e-8 : 3e-11));
      CHECK_CLOSE(b0_degrassi(s, x, y, q), b, 3e-11);
      CHECK_CLOSE(pv::b0_neg(s, x, y, q), b, 1e-07);
      CHECK_CLOSE(pv::b0_gpt_astra(s, x, y, q), b, 5e-08);
      CHECK_CLOSE(pv::b0_softsusy(s, x, y, q), b, 1e-05);
   }
}


TEST_CASE("B0 special cases")
{
   const double s = 91*91;
   const double q = 100*100;

   // test special cases
   CHECK_CLOSE(pv::reb0(2, 3, 4, 1), -1.14772143349266490, 3e-11);
   CHECK_CLOSE(pv::reb0(1, 1, 2, 1), -0.263943507355163, 3e-11);
   CHECK_EQUAL(pv::reb0(0, 0, 0, q), 0.0); // IR divergent case
   CHECK_CLOSE(pv::reb0(s, 0, 0, q), 2 - log(s/q), 3e-11);
   CHECK_CLOSE(pv::reb0(0, s, 0, q), 1 - log(s/q), 3e-11);
   CHECK_CLOSE(pv::reb0(s, s, 0, q), 2 - log(s/q), 3e-11);
   CHECK_CLOSE(pv::reb0(0, s, s, q), -std::log(s/q), 3e-11);

   // symmetries
   CHECK_EQUAL(pv::reb0(0, 0, s, q), pv::reb0(0, s, 0, q));
   CHECK_EQUAL(pv::reb0(s, 0, s, q), pv::reb0(s, s, 0, q));

   // renormalization scale <= 0
   if (std::numeric_limits<double>::has_infinity) {
      CHECK(std::isinf(pv::reb0(0, 0, 0, 0)));
      CHECK(std::isinf(pv::reb0(1, 2, 3, 0)));
      CHECK(std::isinf(pv::reb0(1, 2, 3, -1)));
   }

   // IR divergence
   CHECK(pv::reb0(0, 0, 0, 1) == 0);

   // small input
   {
      constexpr double min = std::numeric_limits<double>::min();
      constexpr double pi = 3.1415926535897932;
      constexpr double q = 1;
      CHECK(pv::reb0(min, min, min, q) == 2 - pi/std::sqrt(3) - std::log(min/q));
   }
}


// B0 is invariant if all arguments are multiplied by the same factor
TEST_CASE("B0 very small and very large arguments")
{
   const double data[][4] = {
      {1, 1, 2, 1}, {10, 1, 2, 3}, {0.1, 1, 2, 3}, {9, 1, 4, 1}, {8.999, 1, 4, 1},
      {1e-5, 1, 1, 2}, {1, 0, 1, 2}, {-1, 1, 2, 1}, {1, -1, 2, 1}, {-1, 0, 0, 2}
   };

   for (const auto& v: data) {
      const double b = pv::reb0(v[0], v[1], v[2], v[3]);

      for (const int n: {-1000, -900, -400, 400, 900, 1000}) {
         const double k = std::ldexp(1.0, n);
         INFO("b0(s = " << v[0] << ", x = " << v[1] << ", y = " << v[2] << ", q = " << v[3] << ") = " << b << ", n = " << n);
         CHECK_CLOSE(pv::reb0(k*v[0], k*v[1], k*v[2], k*v[3]), b, 1e-14);
      }
   }
}


TEST_CASE("B0 limits")
{
   const std::string filename =
      std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "B0_limits.txt";
   const auto data = read_from_file(filename);

   for (const auto& v: data) {
      if (v.size() < 5) {
         continue;
      }

      const double s = v.at(0);
      const double x = v.at(1);
      const double y = v.at(2);
      const double q = v.at(3);
      const double b = v.at(4);

      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);
      CHECK_CLOSE(pv::reb0(s, x, y, q), b, 1e-11);
      CHECK_CLOSE(pv::b0_gpt_astra(s, x, y, q), b, 1e-12);
   }
}


// x << y and s below the pseudo-threshold (sqrt(y) - sqrt(x))^2
TEST_CASE("B0 small mass below pseudo-threshold")
{
   const double q = 1;
   const double data[][4] = {
      // s, x, y, Re[B0(s,x,y,1)]
      {1.0004993582, 1.0834e-15, 2, 0.61389856649698823},
      {1.0005, 1e-13, 2, 0.61389881449074492},
      {1.0005, 1e-11, 2, 0.61389881424416294},
      {1.0005, 1e-8, 2, 0.61389863406769147},
      {3, 4e-15, 3.5, 0.42291867332849694},
      {2.5, 1e-14, 4, 0.025208087072859824},
   };

   for (const auto& v: data) {
      const double s = v[0], x = v[1], y = v[2], b = v[3];

      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);
      CHECK_CLOSE(pv::reb0(s, x, y, q), b, 1e-13);
      CHECK_CLOSE(pv::reb0(s, y, x, q), b, 1e-13);
      CHECK_CLOSE(pv::reb0(-s, -x, -y, q), b, 1e-13);
   }
}


// s close to the threshold (sqrt(x) + sqrt(y))^2
TEST_CASE("B0 close to threshold")
{
   const double q = 1;
   // reference values are for the arguments rounded to double
   const double data[][4] = {
      // s, x, y, Re[B0(s,x,y,1)]
      {8.999999999999991, 1, 4, 1.0758036662063887},
      {8.9999999999, 1, 4, 1.0757938861994569},
      {9.000000000000009, 1, 4, 1.0758037592534045},
      // x == y
      {7.999999999999991, 2, 2, 1.3068527147621602},
      // x and y differ by 1 ulp
      {3.9999999999999987, 1.0000000000000002, 1, 1.999999933795886},
      // x/y < epsilon
      {0.9999999999999998, 2.1384851723954217e-16, 1, 1.9999999540587305},
      {1.0000000185191678, 1.7557862835627327e-16, 1, 2.0000002914790121},
   };

   for (const auto& v: data) {
      const double s = v[0], x = v[1], y = v[2], b = v[3];

      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);
      CHECK_CLOSE(pv::reb0(s, x, y, q), b, 1e-14);
      CHECK_CLOSE(pv::reb0(s, y, x, q), b, 1e-14);
      CHECK_CLOSE(pv::reb0(-s, -x, -y, q), b, 1e-14);
   }
}


// small s and x ~ y with s > (sqrt(y) - sqrt(x))^2
TEST_CASE("B0 small momentum and nearly equal masses")
{
   const double q = 1;
   // reference values are for the arguments rounded to double
   const double data[][4] = {
      // s, x, y, Re[B0(s,x,y,1)]
      {1.8784523937740702e-05, 0.992362867968327, 1, 0.0038314670411923567},
      {1.1e-05, 0.995, 1, 0.0025060150471773365},
      {1.1e-05, 1.999, 2, -0.69289622198645235},
      {0.0001, 0.985, 1, 0.0075545767790770255},
      {0.001, 1.9, 2, -0.6676342882114594},
      {0.01, 2.5, 3, -1.0096127854292006},
   };

   for (const auto& v: data) {
      const double s = v[0], x = v[1], y = v[2], b = v[3];

      // absolute error, because B0 may be close to zero
      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);
      CHECK(std::abs(pv::reb0(s, x, y, q) - b) < 1e-14);
      CHECK(std::abs(pv::reb0(s, y, x, q) - b) < 1e-14);
      CHECK(std::abs(pv::reb0(-s, -x, -y, q) - b) < 1e-14);
   }
}


TEST_CASE("B0 equal masses")
{
   const std::string filename =
      std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "B0_xx.txt";
   const auto data = read_from_file(filename);

   for (const auto& v: data) {
      if (v.size() < 5) {
         continue;
      }

      const double s = v.at(0);
      const double x = v.at(1);
      const double y = v.at(2);
      const double q = v.at(3);
      const double b = v.at(4);

      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);
      CHECK_CLOSE(pv::reb0(s, x, y, q), b, 1e-13);
      CHECK_CLOSE(pv::b0_gpt_astra(s, x, y, q), b, 1e-14);
   }
}


TEST_CASE("B0 negative")
{
   const std::string filename =
      std::string(TEST_DATA_DIR) + PATH_SEPARATOR + "B0_negative.txt";
   const auto data = read_from_file(filename);

   for (const auto& v: data) {
      if (v.size() < 5) {
         continue;
      }

      const double s = v.at(0);
      const double x = v.at(1);
      const double y = v.at(2);
      const double q = v.at(3);
      const double b = v.at(4);

      INFO("b0(s = " << s << ", x = " << x << ", y = " << y << ", q = " << q << ") = " << b);

      if (b == 0) {
         CHECK_EQUAL(pv::reb0(s, x, y, q), 0.0);
         CHECK_EQUAL(pv::b0_neg(s, x, y, q), 0.0);
         continue;
      }

      CHECK_CLOSE(pv::reb0(s, x, y, q), b, 1e-13);

      // b0_neg is numerically unstable in the limiting cases, so test
      // it only for (half-)integer arguments of O(1)
      const auto is_regular = [] (double v) {
         return std::abs(v) < 10 && 2*v == std::round(2*v);
      };

      if (is_regular(s) && is_regular(x) && is_regular(y)) {
         CHECK_CLOSE(pv::b0_neg(s, x, y, q), b, 1e-11);
      }
   }
}
