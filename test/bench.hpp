#pragma once

#include "stopwatch.hpp"
#include <algorithm>
#include <complex>
#include <random>
#include <vector>

namespace pv {
namespace bench {

template <class T>
std::vector<T> generate_random_scalars(int n, T start, T stop)
{
   static std::minstd_rand gen;
   std::uniform_real_distribution<T> dist(start, stop);

   std::vector<T> v(n);
   std::generate(begin(v), end(v),
                 [&dist](){ return dist(gen); });

   return v;
}

template <class T>
std::vector<std::complex<T>> generate_random_complexes(
   int n, T start, T stop)
{
   const auto reals = generate_random_scalars<T>(n, start, stop);
   const auto imags = generate_random_scalars<T>(n, start, stop);

   std::vector<std::complex<T>> v(n);

   for (int i = 0; i < n; i++) {
      v[i] = std::complex<T>(reals[i], imags[i]);
   }

   return v;
}

template <class T>
inline void do_not_optimize(const T& value)
{
   asm volatile("" : : "r,m"(value) : "memory");
}

template <class F>
double time_in_seconds(F&& f)
{
   polylogarithm::Stopwatch sw;
   sw.start();
   f();
   sw.stop();
   return sw.get_time_in_seconds();
}

/// returns minimum of non-empty vector
template <class T>
T minimum(const std::vector<T>& v)
{
   return *std::min_element(v.begin(), v.end());
}

/// returns median of non-empty vector
template <class T>
T median(std::vector<T> v)
{
   std::sort(v.begin(), v.end());
   const auto n = v.size();
   return n % 2 == 1 ? v[n/2] : (v[n/2 - 1] + v[n/2])/2;
}

} // namespace bench
} // namespace pv
