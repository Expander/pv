#include <algorithm>
#include <cmath>
#include <limits>

namespace {

constexpr double EPS = std::numeric_limits<double>::epsilon();

/// returns log(a/b) for a, b > 0, avoiding over- and underflow of a/b
double log_ratio(double a, double b) noexcept
{
   const double r = a/b;

   if (r >= std::numeric_limits<double>::min() && std::isfinite(r)) {
      return std::log(r);
   }

   return std::log(a) - std::log(b);
}

/// returns r*log(|r|)/(1 - r) with r = a/b, continued to r = 0 and r = 1
double xlogx_ratio(double a, double b) noexcept
{
   if (a == 0) {
      return 0;
   }

   const double r = a/b;

   return r == 1 ? -1 : r*std::log(std::abs(r))/(1 - r);
}

/**
 * Returns p^2 - 4*x*y with p = x + y - s, taking into account the
 * rounding errors.  This is necessary at the threshold, where B0
 * depends on the square root of this quantity.
 *
 * @param p rounded value of x + (y - s)
 */
double lambda(double s, double x, double y, double p) noexcept
{
   // u + du = y - s (exact)
   const double u = y - s;
   const double v = y - u;
   const double du = (y - (u + v)) + (v - s);

   // p + dp = x + u + du
   const double w = p - u;
   const double dp = (u - (p - w)) + (x - w) + du;

   // p^2 - 4*x*y with Kahan's algorithm
   const double b = 4*x*y;
   const double db = std::fma(-4*x, y, b);

   return std::fma(p, p, -b) + db + 2*p*dp;
}

/**
 * Returns -Integrate[log(1 - u(z)), {z,0,1}], u(z) = (1 - z)*(h + z*t),
 * for |h|, |t| <= 0.01, i.e. B0 for s -> 0, x -> y = q, with high relative
 * precision.
 *
 * Uses the series of the logarithm and 5-point Gauss-Legendre quadrature.
 *
 * @param h (y - x)/y
 * @param t s/y
 */
double reb0_small(double h, double t) noexcept
{
   const double z[] = {
      0.046910077030668004, 0.23076534494715845, 0.5,
      0.76923465505284155, 0.953089922969332
   };
   const double w[] = {
      0.11846344252809454, 0.23931433524968323, 0.28444444444444444,
      0.23931433524968323, 0.11846344252809454
   };

   double sum = 0;

   for (int i = 0; i < 5; ++i) {
      const double u = (1 - z[i])*(h + z[i]*t);
      sum += w[i]*u*(1 + u*(1./2 + u*(1./3 + u*(1./4 + u*(1./5
         + u*(1./6 + u*(1./7 + u*(1./8))))))));
   }

   return sum;
}

/**
 * Re[B0(s,x,x,q)] for x >= 0, see reb0_sorted for the general case.
 *
 * For equal masses the discriminant is s*(s - 4*x), which is precise
 * at the threshold s = 4*x.
 */
double reb0_equal(double s, double x, double q) noexcept
{
   if (std::abs(s) <= 1e-2*x) {
      const double t = s/x;
      return t*(1./6 + t*(1./60 + t*(1./420 + t*(1./2520
         + t*(1./13860 + t*(1./72072 + t*(1./360360))))))) - log_ratio(x, q);
   }

   const double p = 2*x - s;
   const double l = s*(s - 4*x);

   if (l < 0) {
      const double w = std::sqrt(-l);
      return 2 - log_ratio(x, q) - w*std::atan2(w, p)/s;
   }

   const double e = 0.5*(p + std::copysign(std::sqrt(l), p));

   return 2 - log_ratio(std::abs(e), q) + 2*xlogx_ratio(x, e);
}

/// Re[B0(s,0,y,q)] for y >= 0, see reb0_sorted for the general case
double reb0_massless(double s, double y, double q) noexcept
{
   const double e = y - s;
   const double ae = std::abs(e);

   return ae < y ? 2 - log_ratio(y, q) + xlogx_ratio(e, y)
                 : 2 - log_ratio(ae, q) + xlogx_ratio(y, e);
}

/**
 * Re[B0(s,x,y,q)] for |s| <= 1e-5*y and y - x > 1e-2*y, expanded up to
 * (including) O(s^2).
 */
double reb0_small_s(double s, double x, double y, double q) noexcept
{
   const double r = x/y;
   const double t = s/y;
   const double u = r*std::log(std::abs(r));
   const double ih = 1/(1 - r);
   const double ih2 = ih*ih;
   const double f0 = 1 + u*ih;
   const double f1 = (0.5*(1 + r) + u*ih)*ih2;
   const double f2 = (1./6*(1 + r*(9 - r*(9 + r))) + (1 + r)*u)*ih2*ih2*ih;

   return f0 + t*(f1 + t*f2) - log_ratio(y, q);
}

/**
 * Re[B0(s,x,y,q)] = -Integrate[log|D(z)/q|, {z,0,1}] with
 *
 *    D(z) = (1 - z)*x + z*y - z*(1 - z)*s
 *
 * for y >= 0 and |x| <= y.
 *
 * The discriminant of D(z) is l = p^2 - 4*x*y with p = x + y - s.
 */
double reb0_sorted(double s, double x, double y, double q) noexcept
{
   if (x == 0) {
      return reb0_massless(s, y, q);
   }

   if (x == y) {
      return reb0_equal(s, x, q);
   }

   if (std::abs(s) <= 1e-2*y) {
      if (y - x <= 1e-2*y) {
         return reb0_small((y - x)/y, s/y) - log_ratio(y, q);
      } else if (std::abs(s) <= 1e-5*y) {
         return reb0_small_s(s, x, y, q);
      }
   }

   const double p = x + (y - s);
   double l = p*p - 4*x*y;

   // l may be negative, if rounding errors are taken into account
   if (l < 4*EPS*p*p) {
      l = lambda(s, x, y, p);
   }

   // D(z) has no real zeros, (sqrt(y) - sqrt(x))^2 < s < (sqrt(y) + sqrt(x))^2
   if (l < 0) {
      const double w = std::sqrt(-l);

      // log(x/y), corrected for the rounding error of x/y
      const double r = x/y;
      const double lr = std::log(r) + std::fma(-r, y, x)/x;

      // c = s + x - y, where u + du = s - y (exact)
      const double u = s - y;
      const double v = s - u;
      const double du = (s - (u + v)) + (v - y);
      const double c = (x + u) + du;

      return 2 - log_ratio(y, q) - (0.5*c*lr + w*std::atan2(w, p))/s;
   }

   // D(z) = (x + (e - x)*z)*(e + (y - e)*z)/e  with  e + x*y/e = p,
   // where e is the solution with the larger magnitude
   const double e = 0.5*(p + std::copysign(std::sqrt(l), p));
   const double ae = std::abs(e);

   return 2 - log_ratio(std::max(ae, y), q) + xlogx_ratio(x, e)
      + (ae < y ? xlogx_ratio(e, y) : xlogx_ratio(y, e));
}

} // anonymous namespace

namespace pv {

/*
 * Real part of B0 1-loop function.
 *
 * The squared momentum and the squared masses may be negative.
 *
 * @param s squared momentum
 * @param x squared mass
 * @param y squared mass
 * @param q squared renormalization scale, q > 0
 * @return Re[B0(s, x, y, q)]
 */
double reb0(double s, double x, double y, double q) noexcept
{
   if (q <= 0) {
      return -std::numeric_limits<double>::infinity();
   }

   // protect against infrared divergence
   if (s == 0 && x == 0 && y == 0) {
      return 0;
   }

   // symmetry Re[B0(s,x,y,q)] == Re[B0(s,y,x,q)]
   if (std::abs(x) > std::abs(y)) {
      std::swap(x, y);
   }

   // symmetry Re[B0(-s,-x,-y,q)] == Re[B0(s,x,y,q)]
   if (y < 0) {
      s = -s;
      x = -x;
      y = -y;
   }

   // x is negligible, avoids underflow of x*y
   if (std::abs(x) < 1e-40*y) {
      x = 0;
   }

   const double m = std::max(std::abs(s), y);

   // rescale arguments by a power of 2 to avoid over- and underflow
   if (m < 1e-100 || m > 1e100) {
      if (std::isinf(m)) {
         return -std::numeric_limits<double>::infinity();
      }
      const int n = std::ilogb(m);
      return reb0_sorted(std::scalbn(s, -n), std::scalbn(x, -n), std::scalbn(y, -n), 1)
         - log_ratio(std::scalbn(1.0, n), q);
   }

   return reb0_sorted(s, x, y, q);
}

} // namespace pv
