// check if computeABfromC recovers correct coeffs for butcher tableau of Gaus-Legendre and Radau IIA form nodes c

#include <cmath>
#include <catch2/catch_test_macros.hpp>
#include <implicitRK.hpp>

using namespace ASC_ode;

// compare a and b computed from c with the tabulated values
// use tolerance 1e-12
void checkTableau(const Vector<> &c, const Matrix<> &aExpected, const Vector<> &bExpected)
{
  auto [a, b] = computeABfromC(c);
  int s = c.size();
  for (int i = 0; i < s; i++)
  {
    INFO("b(" << i << ")");
    REQUIRE(std::abs(b(i) - bExpected(i)) < 1e-12);
    for (int j = 0; j < s; j++)
    {
      INFO("a(" << i << "," << j << ")");
      REQUIRE(std::abs(a(i,j) - aExpected(i,j)) < 1e-12);
    }
  }
}

TEST_CASE("Butcher tableau Gauss-Legendre 2", "[butcher]") {
  checkTableau(Gauss2c, Gauss2a, Gauss2b);
}

TEST_CASE("Butcher tableau Radau IIA 2", "[butcher]") {
  Vector<> c { 1.0/3, 1.0 };
  Matrix<double> a { { 5.0/12, -1.0/12 },
                     { 3.0/4,   1.0/4 } };
  Vector<> b { 3.0/4, 1.0/4 };
  checkTableau(c, a, b);
}

TEST_CASE("Butcher tableau Gaus-Legendre 3", "[butcher]") {
  double r = std::sqrt(15.0);
  Matrix<double> a { { 5.0/36,          2.0/9 - r/15, 5.0/36 - r/30 },
                     { 5.0/36 + r/24,   2.0/9,        5.0/36 - r/24 },
                     { 5.0/36 + r/30,   2.0/9 + r/15, 5.0/36 } };
  Vector<> b { 5.0/18, 4.0/9, 5.0/18 };
  checkTableau(Gauss3c, a, b);
}

TEST_CASE("Butcher tableau Radau IIA 3", "[butcher]") {
  double r = std::sqrt(6.0);
  Vector<> c { (4 - r)/10, (4 + r)/10, 1.0 };
  Matrix<double> a { { (88 - 7*r)/360,     (296 - 169*r)/1800, (-2 + 3*r)/225 },
                     { (296 + 169*r)/1800, (88 + 7*r)/360,     (-2 - 3*r)/225 },
                     { (16 - r)/36,        (16 + r)/36,        1.0/9 } };
  Vector<> b { (16 - r)/36, (16 + r)/36, 1.0/9 };
  checkTableau(c, a, b);
}

TEST_CASE("Radau nodes from GaussRadau", "[butcher]") {
  // GaussRadau should give the same nodes as the tabulated ones
  double r = std::sqrt(6.0);
  Vector<> c(3), w(3);
  GaussRadau(c, w);
  REQUIRE(std::abs(c(0) - (4 - r)/10) < 1e-12);
  REQUIRE(std::abs(c(1) - (4 + r)/10) < 1e-12);
  REQUIRE(std::abs(c(2) - 1.0) < 1e-12);
}