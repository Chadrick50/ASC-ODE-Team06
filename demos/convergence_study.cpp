// do a convergence study for Ex. 17.4.1 (4):
// mass-spring system m = k = 1, y(0) = (1,0), T = 2*pi, exact y(T) = (1,0).
// we wrrite N, tau and the error ||y_N - y(T)|| of all four methods to convergence.txt

#include <cmath>
#include <fstream>
#include <iostream>
#include <numbers>

#include "testODEs.hpp"
#include <nonlinfunc.hpp>
#include <timestepper.hpp>

using namespace ASC_ode;

template <typename TStepper>
double errorMassSpring(int steps)
{
  double tend = 2 * std::numbers::pi;
  double tau = tend / steps;

  Vector<> y = { 1, 0 };
  auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
  TStepper stepper(rhs);

  for (int i = 0; i < steps; i++)
    stepper.doStep(tau, y);

  return std::hypot(y(0) - 1.0, y(1) - 0.0);
}

int main()
{
  std::ofstream out("convergence.txt");
  out << "# N tau explicitEuler improvedEuler implicitEuler crankNicolson\n";

  for (int k = 4; k <= 12; k++)
  {
    int N = 1 << k;   // N = 2^k
    double tau = 2 * std::numbers::pi / N;
    out << N << " " << tau << " "
        << errorMassSpring<ExplicitEuler>(N) << " "
        << errorMassSpring<ImprovedEuler>(N) << " "
        << errorMassSpring<ImplicitEuler>(N) << " "
        << errorMassSpring<CrankNicolson>(N) << "\n";
  }

  std::cout << "wrote convergence.txt" << std::endl;
}