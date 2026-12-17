// chapter 21: largest stable time step of Stoermer-Verlet for a chain compared with the largest eigenvalue of the linearized system
// Chain of N masses between two fixes, pre-stretched springs, no gravity

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <random>

#include "mass_spring.hpp"

const int N = 10;
const double m = 1, k = 100, L = 1, spacing = 1.1;   // springs pre-stretched by 10%

// straight chain (equilibrium), each coordinate perturbed by up to +-perturb
MassSpringSystem<2> makeChain (double perturb, unsigned seed)
{
  std::mt19937 gen(seed);
  std::uniform_real_distribution<double> dist(-1, 1);
  MassSpringSystem<2> mss;
  auto prev = mss.addFix ({{0, 0}});
  for (int i = 1; i <= N; i++)
    {
      auto c = mss.addMass ({m, {i*spacing + perturb*dist(gen), perturb*dist(gen)}});
      mss.addSpring ({L, k, {prev, c}});
      prev = c;
    }
  auto right = mss.addFix ({{(N+1)*spacing, 0}});
  mss.addSpring ({L, k, {prev, right}});
  return mss;
}

// largest eigenvalue omega_max^2 of -J at the equilibrium, by the power method
double largestEigenvalue ()
{
  auto mss = makeChain (0, 0);
  MSS_Function<2> func(mss);
  size_t n = func.dimX();
  Vector<> x(n), dx(n), ddx(n);
  mss.getState (x, dx, ddx);
  Matrix<> J(n, n);
  func.evaluateDeriv (x, J);

  std::mt19937 gen(1);
  std::uniform_real_distribution<double> dist(-1, 1);
  Vector<> v(n), w(n);
  double nv = 0;
  for (size_t i = 0; i < n; i++) { v(i) = dist(gen); nv += v(i)*v(i); }
  for (size_t i = 0; i < n; i++) v(i) /= std::sqrt(nv);

  double lam = 0;
  for (int it = 0; it < 20000; it++)
    {
      for (size_t i = 0; i < n; i++)          // w = -J v
        {
          double s = 0;
          for (size_t j = 0; j < n; j++) s -= J(i,j) * v(j);
          w(i) = s;
        }
      double vw = 0, nw = 0;
      for (size_t i = 0; i < n; i++) { vw += v(i)*w(i); nw += w(i)*w(i); }
      lam = vw;                               // Rayleigh quotient with normalized v
      for (size_t i = 0; i < n; i++) v(i) = w(i) / std::sqrt(nw);
    }
  return lam;
}

// maximal deviation from the equilibrium after 'steps' steps of size tau
double maxDeviation (double tau, int steps)
{
  auto mss = makeChain (1e-3, 42);
  double maxdev = 0;
  bool blowup = false;
  SimulateMSS_Verlet (mss, tau*steps, steps, [&](double t, VectorView<double> x)
  {
    for (int i = 0; i < N; i++)
      {
        double dev = std::hypot (x(2*i) - (i+1)*spacing, x(2*i+1));
        if (!(dev < 1e10)) blowup = true;     // also catch inf and nan
        else maxdev = std::max (maxdev, dev);
      }
  });
  return blowup ? 1e10 : maxdev;
}

int main()
{
  const int steps = 5000;
  double omega_analytic = 2 * std::sqrt(k/m) * std::sin(N*std::numbers::pi / (2*(N+1)));
  double omega_numeric = std::sqrt (largestEigenvalue());
  double tau_pred = 2 / omega_numeric;

  // bisection: lo stable, hi unstable (unstable = deviation grows above 1)
  double lo = 0.5*tau_pred, hi = 1.5*tau_pred;
  for (int it = 0; it < 40; it++)
    {
      double mid = 0.5*(lo + hi);
      if (maxDeviation (mid, steps) < 1) lo = mid; else hi = mid;
    }

  std::cout << std::setprecision(8);
  std::cout << "omega_max, analytic formula: " << omega_analytic << std::endl;
  std::cout << "omega_max, power method:     " << omega_numeric << std::endl;
  std::cout << "tau_max = 2/omega_max:       " << tau_pred << std::endl;
  std::cout << "tau_max, bisection:          " << lo << std::endl;

  // scan around the predicted critical time step, for the plot
  std::ofstream out ("chain_verlet_scan.txt");
  out << "# tau/tau_pred  max deviation\n";
  for (double r = 0.90; r <= 1.10 + 1e-12; r += 0.0025)
    out << r << " " << maxDeviation (r*tau_pred, steps) << "\n";
  std::cout << "wrote chain_verlet_scan.txt" << std::endl;
}
