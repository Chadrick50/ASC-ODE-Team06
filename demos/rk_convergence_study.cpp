// Convergence study for RK-methods:
// compare gauss-legender and radau IIA with differing stages s=1,2,3 on mass spring system
// initial values as in chapter 17
// we write N, tau and errors of all six methods to rk_convergence.txt

#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>

#include "testODEs.hpp"
#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;

Vector<> gaussNodes(int s) { Vector<> c(s), w(s); GaussLegendre(c, w); return c; }
Vector<> radauNodes(int s) { Vector<> c(s), w(s); GaussRadau(c, w); return c; }

double errorRK(const Vector<> &c, int steps)
{
  auto [a, b] = computeABfromC(c);
  double tend = 2 * std::numbers::pi;
  double tau = tend / steps;

  Vector<> y = { 1, 0 };
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  ImplicitRungeKutta stepper(rhs, a, b, c);

  for (int i = 0; i < steps; i++)
    stepper.doStep(tau, y);

  return std::hypot(y(0) - 1.0, y(1) - 0.0);
}

int main()
{
  std::ofstream out("rk_convergence.txt");
  out << "# N tau GL1 GL2 GL3 Radau1 Radau2 Radau3\n";

  for (int k = 3; k <= 12; k++)
  {
    int N = 1 << k;   // N = 2^k
    out << N << " " << 2 * std::numbers::pi / N;
    for (int s = 1; s <= 3; s++)
      out << " " << errorRK(gaussNodes(s), N);
    for (int s = 1; s <= 3; s++)
      out << " " << errorRK(radauNodes(s), N);
    out << "\n";
    std::cout << "N = " << N << " done" << std::endl;
  }
  std::cout << "wrote rk_convergence.txt" << std::endl;
}