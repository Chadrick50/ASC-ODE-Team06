#include <iostream>
#include <memory>
#include <cmath>

#include "../src/adaptive.hpp"
#include "../src/explicitRK.hpp"

using namespace ASC_ode;

// Define the ODE y' = -y
class TestODE : public NonlinearFunction
{
public:
    size_t dimX() const override { return 1; }
    size_t dimF() const override { return 1; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        f(0) = -y(0);
    }

    void evaluateDeriv(VectorView<double> y,
                       MatrixView<double> df) const override
    {
        df(0,0) = -1.0;
    }
};

int main()
{
    auto rhs = std::make_shared<TestODE>();

    // Bogacki-Shampine Butcher matrix
    Matrix<> a {
        { 0.0, 0.0, 0.0, 0.0 },
        { 0.5, 0.0, 0.0, 0.0 },
        { 0.0, 0.75, 0.0, 0.0 },
        { 2.0/9, 1.0/3, 4.0/9, 0.0 }
    };

    // Second-order weights
    Vector<> b2 {
        7.0/24, 1.0/4, 1.0/3, 1.0/8
    };

    // Third-order weights
    Vector<> b3 {
        2.0/9, 1.0/3, 4.0/9, 0.0
    };

    Vector<> c {
        0.0, 0.5, 0.75, 1.0
    };

    // Construct the two Runge-Kutta methods
    std::shared_ptr<TimeStepper> method2 =
        std::make_shared<ExplicitRungeKutta>(rhs, a, b2, c);

    std::shared_ptr<TimeStepper> method3 =
        std::make_shared<ExplicitRungeKutta>(rhs, a, b3, c);

    // Combine them into an embedded pair.
    // The error estimate is based on the difference
    // between the second- and third-order solutions.
    EmbeddedTimeStepperPair stepper(rhs, method2, method3, 3);

    // Initial condition
    Vector<> y(1);
    y(0) = 1.0;

    // Solve from t=0 to t=1
    SolveODE_Adaptive(stepper, 1.0, 0.1, 1e-5, y);

    double exact = std::exp(-1.0);
    double error = std::abs(y(0) - exact);

    std::cout << "Numerical solution: " << y(0) << std::endl;
    std::cout << "Exact solution:     " << exact << std::endl;
    std::cout << "Absolute error:     " << error << std::endl;

    return 0;
}
