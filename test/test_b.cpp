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
      CHECK_CLOSE(pv::reb0(s, x, y, q), b, 3e-11);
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

      // reb0 loses precision directly below the threshold
      // |s| = (sqrt(|x|) + sqrt(|y|))^2 = 9
      const bool below_threshold = s < 0 && x == -1 && y == -4
         && s > -9 && s + 9 < 1e-12;

      CHECK_CLOSE(pv::reb0(s, x, y, q), b, (below_threshold ? 2e-8 : 1e-13));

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
