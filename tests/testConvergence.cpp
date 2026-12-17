#include "vector.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>
#include <catch2/catch_test_macros.hpp>
#include <cstdlib>
#include <sstream>
#include <string>

#include <implicitRK.hpp>
#include <explicitRK.hpp>
#include <timestepper.hpp>
#include <testODEs.hpp>
#include <fstream>
#include <verlet.hpp>


template<typename TimeStepper>
std::array<double, 3> solveMassSpring(int steps, std::string out_file_path="") {
    double tend = 2*std::numbers::pi;
    double tau = tend/steps;

    Vector<> y = { 1, 0 };  // initializer list
    auto rhs = std::make_shared<MassSpring>(1.0, 1.0);

    TimeStepper stepper(rhs);

    std::stringstream outstream;
    outstream << 0.0 << "  " << y(0) << " " << y(1) << std::endl;


    for (int i = 0; i < steps; i++)
    {
       stepper.doStep(tau, y);
       outstream << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
    }

    if (out_file_path != ""){
        std::ofstream outfile (out_file_path);
        outfile << outstream.rdbuf();
    }

    return {y(0), y(1), tau};
}

// same as inn solveMassSpring only that the stepper is created by a function
// need this because RK methods lead to more constructor arguments for steppers
template<typename MakeStepper>
std::array<double, 3> solveMassSpringWith(int steps, MakeStepper makeStepper) {
    double tend = 2*std::numbers::pi;
    double tau = tend/steps;

    Vector<> y = { 1, 0 };
    auto rhs = std::make_shared<MassSpring>(1.0, 1.0);
    auto stepper = makeStepper(rhs);

    for (int i = 0; i < steps; i++)
       stepper.doStep(tau, y);

    return {y(0), y(1), tau};
}

// prints the median of the measured orders (shown even when all tests pass)
void printMedianOrder(const char* method, std::vector<double> orders) {
    std::sort(orders.begin(), orders.end());
    size_t n = orders.size();
    double median = n % 2 ? orders[n/2] : (orders[n/2 - 1] + orders[n/2]) / 2;
    std::cout << method << ": median order = " << median << std::endl;
}

TEST_CASE( "bla-tests", "[vector size test]" ) {
  Vector<double> x(5);
  Vector<double> y = x;
  REQUIRE(y.size() == 5);
}

TEST_CASE("convergenceSpring explicitEuler", "[explicitEuler]") {
    double expectedOrder = 1;
    std::array<double, 2> expectedSolution = {1, 0};
    // coarser N (<= 64) not yet in the asymptotic range:
    // the amplitude grow like exp(pi*tau), measured order is 1.11 at N=64
    std::vector<int> steps = {128, 256, 512, 1024, 2048, 4096};
    std::vector<std::array<double, 3>> results;
    std::vector<double> orders;
    for (int step_n: steps) {
        std::array<double, 3> result = solveMassSpring<ExplicitEuler>(step_n);
        std::array<double, 3> resultHalf = solveMassSpring<ExplicitEuler>(step_n * 2);
        results.push_back(result);
        double err = std::hypot(result[0] - expectedSolution[0], result[1] - expectedSolution[1]);
        double errHalf = std::hypot(resultHalf[0] - expectedSolution[0], resultHalf[1] - expectedSolution[1]);
        double order = std::log2(err / errHalf);
        INFO("N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder("explicitEuler", orders);
}

TEST_CASE("convergenceSpring improvedEuler", "[improvedEuler]") {
    double expectedOrder = 2;
    std::array<double, 2> expectedSolution = {1, 0};
    std::vector<int> steps = {16, 32, 64, 128, 256, 512, 1024, 2048, 4096};
    std::vector<std::array<double, 3>> results;
    std::vector<double> orders;
    for (int step_n: steps) {
        std::array<double, 3> result = solveMassSpring<ImprovedEuler>(step_n);
        std::array<double, 3> resultHalf = solveMassSpring<ImprovedEuler>(step_n * 2);
        results.push_back(result);
        double err = std::hypot(result[0] - expectedSolution[0], result[1] - expectedSolution[1]);
        double errHalf = std::hypot(resultHalf[0] - expectedSolution[0], resultHalf[1] - expectedSolution[1]);
        double order = std::log2(err / errHalf);
        INFO("N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder("improvedEuler", orders);
}

TEST_CASE("convergenceSpring implicitEuler", "[implicitEuler]") {
    double expectedOrder = 1;
    std::array<double, 2> expectedSolution = {1, 0};
    std::vector<int> steps = {128, 256, 512, 1024, 2048, 4096};
    std::vector<std::array<double, 3>> results;
    std::vector<double> orders;
    for (int step_n: steps) {
        std::array<double, 3> result = solveMassSpring<ImplicitEuler>(step_n);
        std::array<double, 3> resultHalf = solveMassSpring<ImplicitEuler>(step_n * 2);
        results.push_back(result);
        double err = std::hypot(result[0] - expectedSolution[0], result[1] - expectedSolution[1]);
        double errHalf = std::hypot(resultHalf[0] - expectedSolution[0], resultHalf[1] - expectedSolution[1]);
        double order = std::log2(err / errHalf);
        INFO("N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder("implicitEuler", orders);
}

TEST_CASE("convergenceSpring crankNicolson", "[crankNicolson]") {
    double expectedOrder = 2;
    std::array<double, 2> expectedSolution = {1, 0};
    std::vector<int> steps = {16, 32, 64, 128, 256, 512, 1024, 2048, 4096};
    std::vector<std::array<double, 3>> results;
    std::vector<double> orders;
    for (int step_n: steps) {
        std::array<double, 3> result = solveMassSpring<CrankNicolson>(step_n);
        std::array<double, 3> resultHalf = solveMassSpring<CrankNicolson>(step_n * 2);
        results.push_back(result);
        double err = std::hypot(result[0] - expectedSolution[0], result[1] - expectedSolution[1]);
        double errHalf = std::hypot(resultHalf[0] - expectedSolution[0], resultHalf[1] - expectedSolution[1]);
        double order = std::log2(err / errHalf);
        INFO("N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder("crankNicolson", orders);
}

TEST_CASE("convergenceSpring explicitRK4", "[explicitRK4]") {
    double expectedOrder = 4;
    std::array<double, 2> expectedSolution = {1, 0};
    // avoid N >= 1024: the error (< 1e-10) gets close to rounding errors
    std::vector<int> steps = {16, 32, 64, 128, 256, 512};
    std::vector<double> orders;
    auto makeRK4 = [](auto rhs) { return ExplicitRungeKutta(rhs, RK4a, RK4b, RK4c); };
    for (int step_n: steps) {
        std::array<double, 3> result = solveMassSpringWith(step_n, makeRK4);
        std::array<double, 3> resultHalf = solveMassSpringWith(step_n * 2, makeRK4);
        double err = std::hypot(result[0] - expectedSolution[0], result[1] - expectedSolution[1]);
        double errHalf = std::hypot(resultHalf[0] - expectedSolution[0], resultHalf[1] - expectedSolution[1]);
        double order = std::log2(err / errHalf);
        INFO("N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder("explicitRK4", orders);
}

//Exercise 19.5: Gauss-Legendre and radau IIA

Vector<> gaussNodes(int s) { Vector<> c(s), w(s); GaussLegendre(c, w); return c; }
Vector<> radauNodes(int s) { Vector<> c(s), w(s); GaussRadau(c, w); return c; }

// measures the order of the implicit RK method with nodes c, a and b from computeABfromC
void checkOrderRK(const std::string &name, const Vector<> &c,
                  const std::vector<int> &steps, double expectedOrder)
{
    auto [a, b] = computeABfromC(c);
    Matrix<> A = a;   // named copies: structured bindings cannot be captured
    Vector<> B = b;   // by a lambda with every compiler
    auto makeRK = [&A, &B, &c](auto rhs) { return ImplicitRungeKutta(rhs, A, B, c); };

    std::vector<double> orders;
    for (int step_n : steps) {
        auto result = solveMassSpringWith(step_n, makeRK);
        auto resultHalf = solveMassSpringWith(step_n * 2, makeRK);
        double err = std::hypot(result[0] - 1.0, result[1]);
        double errHalf = std::hypot(resultHalf[0] - 1.0, resultHalf[1]);
        double order = std::log2(err / errHalf);
        INFO(name << ": N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder(name.c_str(), orders);
}

// choose step counts in asymptotic range but before rounding errors (~1e-14) dominate
TEST_CASE("convergenceSpring Gauss-Legendre", "[gaussLegendre]") {
    checkOrderRK("Gauss-Legendre s=1", gaussNodes(1), {32, 64, 128, 256, 512}, 2);
    checkOrderRK("Gauss-Legendre s=2", gaussNodes(2), {16, 32, 64, 128, 256}, 4);
    checkOrderRK("Gauss-Legendre s=3", gaussNodes(3), {8, 16, 32, 64}, 6);
}

TEST_CASE("convergenceSpring Radau IIA", "[radau]") {
    checkOrderRK("Radau IIA s=1", radauNodes(1), {256, 512, 1024, 2048}, 1);
    checkOrderRK("Radau IIA s=2", radauNodes(2), {16, 32, 64, 128, 256, 512}, 3);
    checkOrderRK("Radau IIA s=3", radauNodes(3), {8, 16, 32, 64, 128}, 5);
}

TEST_CASE("convergenceSpring stoermerVerlet", "[stoermerVerlet]") {
    double expectedOrder = 2;
    std::vector<int> steps = {16, 32, 64, 128, 256, 512, 1024};
    std::vector<double> orders;
    for (int step_n : steps) {
        auto result = solveMassSpring<StoermerVerlet>(step_n);
        auto resultHalf = solveMassSpring<StoermerVerlet>(step_n * 2);
        double err = std::hypot(result[0] - 1.0, result[1]);
        double errHalf = std::hypot(resultHalf[0] - 1.0, resultHalf[1]);
        double order = std::log2(err / errHalf);
        INFO("N = " << step_n << ", measured order = " << order);
        orders.push_back(order);
        REQUIRE((std::abs(order - expectedOrder) < 0.1));
    }
    printMedianOrder("stoermerVerlet", orders);
}