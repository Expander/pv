#include <algorithm>
#include <cmath>
#include <limits>

namespace {

constexpr double EPS = std::numeric_limits<double>::epsilon(); ///< underflow accuracy

/*
 * Degrassi and Sirlin, Phys. Rev. D46 (1992) 3104,
 * Appendix A, Eq.(A3) for c >= 0
 */
double omega(double c, double r) noexcept
{
   if (c > 0) {
      const double w = std::sqrt(c);
      return w*std::atan2(w, r);
   }
   return 0;
}

/*
 * H(x) = x*log(x) + (1-x)*log(1-x).
 * H(z) == H(1 - z).
 */
double H(double x) noexcept
{
   if (x == 0 || x == 1) {
      return 0;
   }
   if (x > 0.5) {
      x = 1 - x;
   }
   return x*std::log(x) + (1 - x)*std::log1p(-x);
}

double log_ratio(double a, double b) noexcept
{
   const double r = a/b;

   if (r >= std::numeric_limits<double>::min() && std::isfinite(r)) {
      return std::log(r);
   }

   return std::log(a) - std::log(b);
}

/**
 * Re(B0(s,x,x,q)), Eq.(2.4) from [hep-ph/0701051]
 *
 * @param s squared momentum
 * @param x squared mass
 * @param q squared renormalization scale
 *
 * @return Re(B0(s,x,x,q))
 */
double reb0xx(double s, double x, double q) noexcept
{
   if (s == 0 && x == 0) {
      return 0; // IR divergence
   } else if (s < 5e-3*x) {
      const double d = s/x;
      return -std::log(x/q)
         + d*(1./6
         + d*(1./60
         + d*(1./420
         + d*(1./2520
         + d*(1./13860
         + d*(1./72072
         + d*1./360360))))));
   } else if (s == x) {
      const double c = 0.18620063576578216; // 2 - Pi/Sqrt[3]
      return c - std::log(x/q);
   } else if (s <= 4*x) {
      const double xs = 4*x/s;
      return 2 - std::log(x/q) -
             2*std::sqrt((4*x - s)/s)*std::asin(std::sqrt(1/xs));
   } else if (s < 1e2*x) {
      const double xs = 4*x/s;
      const double sq = std::sqrt(1 - xs);
      return 2 - std::log(x/q) - sq*std::log((1 + sq)/(1 - sq));
   } else if (s*EPS < x) {
      const double d = x/s;
      const double logd = std::log(d);
      return 2 - std::log(s/q)
         + d*(2*(1 - logd)
         + d*(-1 - 2*logd
         + d*(-10./3 - 4*logd
         + d*(-59./6 - 10*logd
         + d*(-449./15 - 28*logd
         + d*(-1417./15 - 84*logd
         + d*(-32254./105 - 264*logd
         + d*(-429697./420 - 858*logd))))))));
   } else {
      return 2 - std::log(s/q);
   }
}

/// returns x*log(x)
double xlogx(double x) noexcept
{
   return x == 0 ? 0 : x*std::log(x);
}

/**
 * Returns (4*x*y - (s - x - y)^2)/(4*s^2) for s > 0, avoiding the
 * cancellation at the threshold s = (sqrt(x) + sqrt(y))^2.
 *
 * The rounding errors of the differences and products are calculated
 * exactly and are taken into account.
 */
double c_threshold(double s, double x, double y) noexcept
{
   // scale by a power of 2 (exact) to avoid over- and underflow
   int n = 0;
   s = std::frexp(s, &n);
   x = std::ldexp(x, -n);
   y = std::ldexp(y, -n);

   // u + du = s - y
   const double u = s - y;
   const double yu = s - u;
   const double du = (s - (u + yu)) + (yu - y);

   // v + dv = u - x
   const double v = u - x;
   const double xv = u - v;
   const double dv = (u - (v + xv)) + (xv - x);

   // p + dp = 4*x*y
   const double p = 4*x*y;
   const double dp = std::fma(4*x, y, -p);

   // m + dm = v*v
   const double m = v*v;
   const double dm = std::fma(v, v, -m);

   return ((p - m) + (dp - dm - 2*v*(du + dv)))/(4*s*s);
}

/// returns x*log(|x|)/(1-x), continued to x = 0 and x = 1
double xlogabsx_ratio(double x) noexcept
{
   if (x == 0) {
      return 0;
   } else if (x == 1) {
      return -1;
   }
   return x*std::log(std::abs(x))/(1 - x);
}

/**
 * Re(B0(s,x,y,q)) for y > 0, |x| <= y and
 * (x < 0 or s <= (sqrt(y) - sqrt(x))^2), which includes all s < 0.
 *
 * With r = x/y and t = s/y the real part of B0 is
 *
 *    -log(y/q) - Integrate[log|r + (1-r-t)*z + t*z^2|, {z,0,1}]
 *
 * In the considered region the polynomial factorizes over the reals as
 *
 *    (r + (e-r)*z)*(1 + (1/e-1)*z),  where  e + r/e = 1 + r - t,
 *
 * and the integral over the logarithm of each factor is elementary.
 * There is no division by s, so the limit s -> 0 is regular.
 */
double reb0_factorized(double s, double x, double y, double q) noexcept
{
   const double t = s/y;

   // x, y << |s|, avoids overflow
   if (std::abs(t) > 1e20) {
      return 2 - log_ratio(std::abs(s), q);
   }

   const double r = x/y;
   const double p = (x + (y - s))/y; // 1 + r - t, precise for s ~ y
   double d; // sqrt(p^2 - 4*r)

   if (r < 0) {
      d = std::hypot(p, 2*std::sqrt(-r));
   } else { // t <= (1 - sqrt(r))^2, p >= 2*sqrt(r)
      const double sr = std::sqrt(r);
      d = std::sqrt(std::max(0.0, (1 - sr)*(1 - sr) - t))*std::sqrt(p + 2*sr);
   }

   // solution with larger magnitude, |e| >= sqrt(|r|) >= |r|
   const double e = 0.5*(p + std::copysign(d, p));

   if (e == 0) { // s == y, x -> 0
      return 2 - log_ratio(y, q);
   }

   const double f = 2 - log_ratio(y, q) + xlogabsx_ratio(r/e);

   if (std::abs(e) < 1) {
      return f + xlogabsx_ratio(e);
   }

   return f - std::log(std::abs(e)) + xlogabsx_ratio(1/e);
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
   if (y < 0 || (y == 0 && s < 0)) {
      s = -s;
      x = -x;
      y = -y;
   }

   // from here on: y >= 0 and |x| <= y

   if (s < 0 || x < 0) {
      return reb0_factorized(s, x, y, q);
   }

   // x == y, or x ~ y away from the threshold s = 4*x, where the
   // difference between x and y is relevant
   if (x == y || (x*(1 + EPS) >= y && std::abs(s - 4*x) > 0.1*x)) {
      return reb0xx(s, x, q);
   }

   if (s >= 0 && y > 0) {
      const double r = x/y;
      const double t = s/y;

      // in this region A*A - 4*t > 0 and beta < ~0.52.
      if (r <= 1e-2 && t <= 0.5) {
         const double A = 1 - r + t;
         const double beta = 2*t/(A + std::sqrt(A*A - 4*t));
         const double delta = r/(1 - beta);

         double fbeta = 0;
         double power = beta;
         for (int n = 1; n < 128; ++n) {
            const double next = fbeta + power/(n*(n + 1.0));
            if (next == fbeta) break;
            fbeta = next;
            power *= beta;
         }

         const double mass_correction =
            delta == 0 ? 0 : delta*std::log(delta)/(1 - delta);

         return 1 - std::log(y/q) + mass_correction + fbeta;
      } else if (t <= 1e-5) { // s << y
         const double h = 1 - r;
         double f0, f1, f2;

         if (h < 0.1) {
            f0 = f1 = f2 = 0;
            double p = 1;
            for (int k = 0; k < 16; ++k) {
               f1 += p/((k + 2.0)*(k + 3.0));
               f2 += p*(k + 1.0)/((k + 3.0)*(k + 4.0)*(k + 5.0));
               p *= h;
            }
            p = h;
            for (int n = 1; n <= 16; ++n) {
               f0 += p/(n*(n + 1.0));
               p *= h;
            }
         } else {
            const double u = xlogx(r);
            const double ih = 1/h;
            const double ih2 = ih*ih;
            const double ih3 = ih*ih2;
            f0 = 1 + u*ih;
            f1 = 0.5*(1 + r)*ih2 + u*ih3;
            f2 = 1./6*(1 + r*(9 - r*(9 + r)) + 6*(1 + r)*u)*ih3*ih2;
         }

         return -std::log(y/q) + f0 + t*(f1 + t*f2);
      } else if (t > 1e4) { // x <= y << s
         const double a = x/s;
         const double b = 1/t;
         const double k = 1 - a - b;
         const double d = std::sqrt(k*k - 4*a*b);
         const double A = 1 + b - a;
         const double z_small = 2*b/(A + d);
         const double one_minus_z_large = 2*a/(1 - b + a + d);
         return 2 - log_ratio(s, q) - H(z_small) - H(one_minus_z_large);
      } else if (x <= EPS*std::abs(y - s) || r < 1e-34) { // x << |y - s|
         if (s == y) {
            return 2 - std::log(y/q);
         } else if (s < y) {
            const double b = 1/t;
            return 2 - std::log(y/q) + (b - 1)*std::log1p(-1/b);
         } else { // s > y
            const double b = 1/t;
            return 2 - std::log(y/q) + (b - 1)*std::log(1/b - 1);
         }
      }
   }

   const double a = x/s;
   const double b = y/s;
   const double d = (x - y)/s; // Delta = a - b, precise for x ~ y
   const bool s_approx_y = s > 0 && a >= 0 && a < 1e-2
      && std::abs(b - 1) < 0.1;
   const double r = s_approx_y
      ? 0.5*((x - (s - y))/s)
      : 0.5*(a + b - 1); // A - 1/2
   double c = s_approx_y
      ? a*b - r*r
      : 0.5*(a + b) - 0.25*d*d - 0.25;

   // close to the threshold s = (sqrt(x) + sqrt(y))^2, where c -> 0
   if (r < 0 && std::abs(c) < 1e-2) {
      c = c_threshold(s, x, y);
   }

   if (c < 0 && r < 0) { // above threshold
      const double w = std::sqrt(-c);
      return 2 - std::log(s/q)
         + (w - 0.5*(1 + d))*std::log(a)
         + (w - 0.5*(1 - d))*std::log(b)
         - 2*w*std::log(w - r);
   } else if (c < 0) { // below pseudo-threshold, s < (sqrt(y) - sqrt(x))^2
      return reb0_factorized(s, x, y, q);
   }

   // For x ~ y and small s the terms d*log(a) and d*log(b) below are
   // large and nearly cancel, so combine all logarithms to log(y/q) and
   // log(x/y).
   if (x > 0.5*y) {
      return 2 - std::log(y/q)
         - 0.5*(1 + d)*std::log1p((x - y)/y)
         - 2*omega(c, r);
   }

   return 2 - std::log(s/q)
      - 0.5*(1 + d)*std::log(a)
      - 0.5*(1 - d)*std::log(b)
      - 2*omega(c, r);
}

} // namespace pv
