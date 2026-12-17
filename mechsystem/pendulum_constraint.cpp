// chapter 21: pendulum with a stiff spring vs. a distance constraint
// release horizontally from (1,0); writes t, length (spring), length (constraint) and rod force 2*lambda*l (constraint) to pendulum_constraint.txt

#include <cmath>
#include <fstream>
#include <iostream>
#include <vector>
#include <iomanip>

#include "mass_spring.hpp"

int main()
{
  double tend = 5;
  int steps = 500;
  double g = 9.81;

  // pendulum with a stiff spring
  MassSpringSystem<2> spr;
  spr.setGravity ({0, -g});
  auto fs = spr.addFix ({{0, 0}});
  auto ms = spr.addMass ({1, {1, 0}});
  spr.addSpring ({1, 1000, {fs, ms}});

  // pendulum with a distance constraint
  MassSpringSystem<2> con;
  con.setGravity ({0, -g});
  auto fc = con.addFix ({{0, 0}});
  auto mc = con.addMass ({1, {1, 0}});
  con.addDistanceConstraint ({1, {fc, mc}});

  std::vector<double> ts, lenSpring, lenConstraint, rodForce;
  SimulateMSS (spr, tend, steps, 0.8, [&](double t, VectorView<double> x)
  {
    ts.push_back (t);
    lenSpring.push_back (std::hypot(x(0), x(1)));
  });
  SimulateMSS (con, tend, steps, 0.8, [&](double t, VectorView<double> x)
  {
    lenConstraint.push_back (std::hypot(x(0), x(1)));
    rodForce.push_back (-2 * x(2) * 1.0);     // force on th emass is 2*lambda*(p_fix - p_mass), note that pulling rod has lambda < 0
  });

  std::ofstream out ("pendulum_constraint.txt");
  out << std::setprecision(16);
  out << "# t length_spring length_constraint rod_force_constraint\n";
  double maxDevSpring = 0, maxDevConstraint = 0, maxForce = 0;
  for (size_t i = 0; i < ts.size(); i++)
    {
      out << ts[i] << " " << lenSpring[i] << " " << lenConstraint[i] << " " << rodForce[i] << "\n";
      maxDevSpring = std::max (maxDevSpring, std::abs(lenSpring[i] - 1));
      maxDevConstraint = std::max (maxDevConstraint, std::abs(lenConstraint[i] - 1));
      maxForce = std::max (maxForce, rodForce[i]);
    }

  std::cout << "max |length - 1|, spring:     " << maxDevSpring << std::endl;
  std::cout << "max |length - 1|, constraint: " << maxDevConstraint << std::endl;
  std::cout << "max rod force (constraint):   " << maxForce
            << "   (expected 3mg = " << 3*g << " at the lowest point)" << std::endl;
  std::cout << "wrote pendulum_constraint.txt" << std::endl;
}