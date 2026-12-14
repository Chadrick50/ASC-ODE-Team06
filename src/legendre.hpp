#ifndef LEGENDRE_HPP
#define LEGENDRE_HPP

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "autodiff.hpp"

namespace ASC_ode {

  // Legendre polynomials P_0, ..., P_n at x computed with the three-term recursion
  //   k P_k = (2k-1) x P_{k-1} - (k-1) P_{k-2}
  // works for T = double and T = AutoDiff (then P[k].deriv() is P_k'(x))
  template <typename T>
  void LegendrePolynomials(int n, T x, std::vector<T>& P)
  {
    P.resize(n + 1);
    P[0] = T(1);
    if (n == 0)
      return;
    P[1] = x;
    for (int k = 2; k <= n; ++k)
      P[k] = (T(2*k - 1) * x * P[k-1] - T(k - 1) * P[k-2]) / T(k);
  }


  // for 19.5: calculate Gauss-Legendre nodes on [0,1] as roots of P_s,
  // Newton's method with P_s and P_s' from AutoDiff
  struct GaussPointsResult
  {
    std::vector<double> nodes;      // ascending, in [0,1]
    std::vector<int> iterations;    // Newton iterations per node
  };

  inline GaussPointsResult GaussPointsNewton(int s, double tol = 1e-14, int maxit = 50)
  {
    GaussPointsResult res;
    for (int j = 0; j < s; j++)
    {
      // initial guess on [-1,1], j = 0 gives the largest root
      double x = std::cos(std::numbers::pi * (j + 0.75) / (s + 0.5));
      int it = 0;
      for ( ; it < maxit; it++)
      {
        AutoDiff<1> xad{Variable<0, double>(x)};
        std::vector<AutoDiff<1>> P;
        LegendrePolynomials(s, xad, P);
        double dx = P[s].value() / P[s].deriv()[0];  
        x -= dx;
        if (std::abs(dx) < tol)
          break;
      }
      if (it == maxit)
        throw std::runtime_error("GaussPointsNewton: Newton did not converge");

      res.nodes.push_back(0.5 * (1.0 - x));   // map [-1,1] -> [0,1], ascending order
      res.iterations.push_back(it + 1);
    }
    return res;
  }
}

#endif // LEGENDRE_HPP