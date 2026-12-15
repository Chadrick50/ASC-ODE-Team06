// test for chapter 21: distance constraint keeps length of pendulum constant

#include <cmath>
#include <catch2/catch_test_macros.hpp>
#include "../mechsystem/mass_spring.hpp"

TEST_CASE("pendulum with distance constraint keeps its length", "[constraint]") {
  MassSpringSystem<2> mss;
  mss.setGravity ({0, -9.81});
  auto f = mss.addFix ({{0, 0}});
  auto m = mss.addMass ({1, {1, 0}});
  mss.addDistanceConstraint ({1, {f, m}});

  double maxDev = 0;
  SimulateMSS (mss, 2, 200, 0.8, [&](double t, VectorView<double> x)
  {
    maxDev = std::max (maxDev, std::abs(std::hypot(x(0), x(1)) - 1));
  });
  INFO("max |length - 1| = " << maxDev);
  REQUIRE(maxDev < 1e-6);

  // the pendulum has really moved (it did not just stay at its initial position)
  REQUIRE(mss.masses()[0].pos(1) < -0.1);
}

TEST_CASE("system without constraints is unchanged", "[constraint]") {
  // with no constraints the state has exactly D*#masses entries, as before
  MassSpringSystem<2> mss;
  auto f = mss.addFix ({{0, 0}});
  auto m = mss.addMass ({1, {1, 0}});
  mss.addSpring ({1, 10, {f, m}});
  MSS_Function<2> func(mss);
  REQUIRE(func.dimX() == 2);
  REQUIRE(func.dimF() == 2);
}