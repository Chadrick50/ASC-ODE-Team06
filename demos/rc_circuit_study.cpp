// RC circuit study for Exercise 17.4.1:
// U_C' = (cos(omega t) - U_C) / (RC), U_C(0) = 0, omega = 100 pi
// three methods | two parameter sets | several step counts
// we write one file per run: rc_<set>_<method>_N<steps>.txt (columns: t, U_C)

#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>
#include <string>

#include "testODEs.hpp"
#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

template <typename TStepper>
void runRC(double R, double C, int steps, const std::string &filename)
{
  double omega = 100 * std::numbers::pi;
  double tend = 2 * (2 * std::numbers::pi / omega);   // two periods
  double tau = tend / steps;

  Vector<> y = { 0, 0 };   // (U_C, t)
  auto rhs = std::make_shared<RCCircuit>(R, C, 1.0, omega);
  TStepper stepper(rhs);

  std::ofstream out(filename);
  out << 0.0 << " " << y(0) << "\n";
  double maxU = 0;
  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);
    out << y(1) << " " << y(0) << "\n";
    maxU = std::max(maxU, std::abs(y(0)));
  }
  std::cout << filename << ": tau = " << tau
            << ", max |U_C| = " << maxU << std::endl;
}

int main()
{
  struct ParamSet { std::string name; double R, C; };
  ParamSet sets[] = { { "set1", 1.0, 1.0 }, { "set2", 100.0, 1e-6 } };
  int stepCounts[] = { 50, 100, 200, 1000 };

  for (auto &s : sets)
    for (int N : stepCounts)
    {
      std::string suffix = "_N" + std::to_string(N) + ".txt";
      runRC<ExplicitEuler>(s.R, s.C, N, "rc_" + s.name + "_explicitEuler" + suffix);
      runRC<ImplicitEuler>(s.R, s.C, N, "rc_" + s.name + "_implicitEuler" + suffix);
      runRC<CrankNicolson>(s.R, s.C, N, "rc_" + s.name + "_crankNicolson" + suffix);
    }
}