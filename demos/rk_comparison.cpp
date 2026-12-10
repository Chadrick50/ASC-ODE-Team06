// first part of 19.5:
// part1: mass-spring system conserves energy E, so we compare the energy different solvers provide
// part2: we check stability for the RC-ciruit with an explicit solver of higher order
// write one file per run, columns are: t, y(0), y(1)

#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>
#include <string>

#include "testODEs.hpp"
#include <nonlinfunc.hpp>
#include <timestepper.hpp>
#include <implicitRK.hpp>
#include <explicitRK.hpp>

using namespace ASC_ode;

Vector<> radauNodes(int s) { Vector<> c(s), w(s); GaussRadau(c, w); return c; }

// run any time-stepper, use the common base class TimeStepper
void simulate(TimeStepper &stepper, Vector<> y, double tend, int steps,
              const std::string &filename)
{
  double tau = tend / steps;
  std::ofstream out(filename);
  out << 0.0 << " " << y(0) << " " << y(1) << "\n";
  for (int i = 0; i < steps; i++)
  {
    stepper.doStep(tau, y);
    out << (i + 1) * tau << " " << y(0) << " " << y(1) << "\n";
  }
  std::cout << "wrote " << filename << std::endl;
}

// run RK4, Gauss-Legendre 2 and Radau IIA 3 for one right-hand side
void compareMethods(std::shared_ptr<NonlinearFunction> rhs, Vector<> y0,
                    double tend, int steps, const std::string &prefix)
{
  ExplicitRungeKutta rk4(rhs, RK4a, RK4b, RK4c);
  simulate(rk4, y0, tend, steps, prefix + "_RK4.txt");

  auto [g2a, g2b] = computeABfromC(Gauss2c);
  ImplicitRungeKutta gl2(rhs, g2a, g2b, Gauss2c);
  simulate(gl2, y0, tend, steps, prefix + "_GL2.txt");

  Vector<> rc3 = radauNodes(3);
  auto [r3a, r3b] = computeABfromC(rc3);
  ImplicitRungeKutta radau3(rhs, r3a, r3b, rc3);
  simulate(radau3, y0, tend, steps, prefix + "_Radau3.txt");
}

int main()
{
  // part1: mass-spring, 50 periods, tau = 0.5
  double tendMS = 50 * 2 * std::numbers::pi;
  int stepsMS = int(tendMS / 0.5);
  compareMethods(std::make_shared<MassSpring>(1.0, 1.0), Vector<>{1, 0},
                 tendMS, stepsMS, "cmp_ms");

  // part2: stiff RC circuit, two periods of the source
  double omega = 100 * std::numbers::pi;
  double tendRC = 2 * (2 * std::numbers::pi / omega);
  for (int N : {50, 100, 200})
    compareMethods(std::make_shared<RCCircuit>(100.0, 1e-6, 1.0, omega),
                   Vector<>{0, 0}, tendRC, N, "cmp_rc_N" + std::to_string(N));
}