// tests for chapter 21

#include <cmath>
#include <catch2/catch_test_macros.hpp>
#include "../mechsystem/mass_spring.hpp"
#include <vector>
#include <algorithm>

// test: distance constraint keeps length of pendulum constant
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

// test numerical vs. exact derivative
template <int D>
void checkDerivative (MassSpringSystem<D> & mss, std::vector<double> lambdas)
{
  MSS_Function<D> func(mss);
  size_t dim = func.dimX();
  size_t ndofs = D*mss.masses().size();

  Vector<> x(dim), dx(dim), ddx(dim);
  x = 0.0; dx = 0.0; ddx = 0.0;
  mss.getState (x.range(0, ndofs), dx.range(0, ndofs), ddx.range(0, ndofs));
  for (size_t k = 0; k < lambdas.size(); k++)
    x(ndofs + k) = lambdas[k];

  Matrix<> exact(dim, dim), numeric(dim, dim);
  func.evaluateDeriv (x, exact);
  func.evaluateDerivNumeric (x, numeric);

  double maxDiff = 0;
  for (size_t i = 0; i < dim; i++)
    for (size_t j = 0; j < dim; j++)
      maxDiff = std::max (maxDiff, std::abs(exact(i,j) - numeric(i,j)));
  INFO("D = " << D << ", max |exact - numeric| = " << maxDiff);
  REQUIRE(maxDiff < 1e-5);
}

TEST_CASE("exact derivative of MSS_Function, 2D", "[derivative]") {
  MassSpringSystem<2> mss;
  mss.setGravity ({0, -9.81});
  auto f  = mss.addFix  ({{0, 0}});
  auto m1 = mss.addMass ({1.0, {1.0, 0.2}});
  auto m2 = mss.addMass ({2.0, {2.1, -0.3}});
  auto m3 = mss.addMass ({1.5, {1.4, 1.1}});
  mss.addSpring ({1.0, 10, {f, m1}});
  mss.addSpring ({1.2, 20, {m1, m2}});
  mss.addDistanceConstraint ({1.3, {m2, m3}});
  mss.addDistanceConstraint ({1.8, {f, m3}});
  checkDerivative (mss, {-0.7, 0.4});
}

TEST_CASE("exact derivative of MSS_Function, 3D", "[derivative]") {
  MassSpringSystem<3> mss;
  mss.setGravity ({0, 0, -9.81});
  auto f  = mss.addFix  ({{0, 0, 0}});
  auto m1 = mss.addMass ({1.0, {1.0, 0.2, 0.1}});
  auto m2 = mss.addMass ({2.0, {2.1, -0.3, 0.5}});
  mss.addSpring ({1.1, 15, {f, m1}});
  mss.addDistanceConstraint ({1.4, {m1, m2}});
  checkDerivative (mss, {0.9});
}