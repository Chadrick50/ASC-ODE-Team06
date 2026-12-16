
#include <iostream>
#include <iomanip>
#include <cmath>
#include <memory>

#include "../../src/explicitRK.hpp"

using namespace ASC_ode;

// Test equation: y' = -y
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
        { 0.0,     0.0,  0.0, 0.0 },
        { 0.5,     0.0,  0.0, 0.0 },
        { 0.0,     0.75, 0.0, 0.0 },
        { 2.0/9,   1.0/3, 4.0/9, 0.0 }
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

    ExplicitRungeKutta rk2(rhs, a, b2, c);
    ExplicitRungeKutta rk3(rhs, a, b3, c);

    const double exact = std::exp(-1.0);

    // Number of time steps
    const int N_values[] = {10, 20, 40, 80, 160, 320};

    double previous_error2 = 0.0;
    double previous_error3 = 0.0;

    std::cout << std::scientific << std::setprecision(6);

    std::cout << "Convergence test for Bogacki-Shampine\n\n";

    std::cout << std::setw(8) << "N"
              << std::setw(15) << "Error RK2"
              << std::setw(15) << "Order RK2"
              << std::setw(15) << "Error RK3"
              << std::setw(15) << "Order RK3"
              << '\n';

    for (int N : N_values)
    {
        double tau = 1.0 / N;

        Vector<> y2(1);
        Vector<> y3(1);

        y2(0) = 1.0;
        y3(0) = 1.0;

        // Integrate from t=0 to t=1
        for (int i = 0; i < N; i++)
        {
            rk2.doStep(tau, y2);
            rk3.doStep(tau, y3);
        }

        double error2 = std::abs(y2(0) - exact);
        double error3 = std::abs(y3(0) - exact);

        double order2 = 0.0;
        double order3 = 0.0;

        if (previous_error2 > 0.0)
            order2 = std::log2(previous_error2 / error2);

        if (previous_error3 > 0.0)
            order3 = std::log2(previous_error3 / error3);

        std::cout << std::setw(8) << N
                  << std::setw(15) << error2
                  << std::setw(15) << order2
                  << std::setw(15) << error3
                  << std::setw(15) << order3
                  << '\n';

        previous_error2 = error2;
        previous_error3 = error3;
    }

    return 0;
}
