// for chapter 21: pendulum as DAE with generalized alpha, rho_inf = 1 and 0.8.
// use same pendulum as in pendulum_constraint (released horizontally from (1,0), l = 1).
// writes pendulum_dae_<name>.txt with columns t, c(x) = |x|^2 - l^2, lambda

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <stdexcept>

#include "mass_spring.hpp"

void run(double rhoinf, const std::string &name, double tend, int steps)
{
  MassSpringSystem<2> mss;
  mss.setGravity ({0, -9.81});
  auto f = mss.addFix ({{0, 0}});
  auto m = mss.addMass ({1, {1, 0}});
  mss.addDistanceConstraint ({1, {f, m}});

  std::ofstream out ("pendulum_dae_" + name + ".txt");
  out << std::setprecision(16);
  out << "# t c(x) lambda\n";
  double maxc = 0, tlast = 0;

  try
    {
      // one continuous run; the callback is called after every time step
      SimulateMSS (mss, tend, steps, rhoinf, [&](double t, VectorView<double> x)
      {
        double c = x(0)*x(0) + x(1)*x(1) - 1.0;     // constraint |x - x_fix|^2 - l^2
        maxc = std::max (maxc, std::abs(c));
        tlast = t;
        out << t << " " << c << " " << x(2) << "\n";
      });
      std::cout << "rho_inf = " << rhoinf << ": finished, max |c(x)| = " << maxc << std::endl;
    }
  catch (std::exception & e)
    {
      std::cout << "rho_inf = " << rhoinf << ": stopped at t = " << tlast
                << " (" << e.what() << "), max |c(x)| until then = " << maxc << std::endl;
    }
}

int main()
{
  double tend = 10;
  int steps = 1000;            // tau = 0.01
  run (1.0, "rho1",  tend, steps);
  run (0.8, "rho08", tend, steps);
}