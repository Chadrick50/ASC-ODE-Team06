// chapter 19.5: calculate gauss points with Newtons method with autodiff
// compare with GaussLegendre from numerical recipes

#include <cmath>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <implicitRK.hpp>
#include <legendre.hpp>

using namespace ASC_ode;

TEST_CASE("Legendre derivative by AutoDiff", "[gaussPoints]") {
  // P_3(x) = (5x^3 - 3x)/2,  P_3'(x) = (15x^2 - 3)/2
  double x0 = 0.3;
  AutoDiff<1> x{Variable<0, double>(x0)};
  std::vector<AutoDiff<1>> P;
  LegendrePolynomials(3, x, P);
  REQUIRE(std::abs(P[3].value()    - (5*x0*x0*x0 - 3*x0) / 2) < 1e-14);
  REQUIRE(std::abs(P[3].deriv()[0] - (15*x0*x0 - 3) / 2)      < 1e-14);
}

TEST_CASE("Gauss points by Newton with AutoDiff", "[gaussPoints]") {
  for (int s = 1; s <= 10; s++) {
    auto res = GaussPointsNewton(s);
    Vector<> c(s), w(s);
    GaussLegendre(c, w);
    for (int j = 0; j < s; j++) {
      INFO("s = " << s << ", j = " << j << ": Newton " << res.nodes[j]
           << ", GaussLegendre " << c(j) << ", iterations " << res.iterations[j]);
      REQUIRE(std::abs(res.nodes[j] - c(j)) < 1e-12);
    }
  }
}