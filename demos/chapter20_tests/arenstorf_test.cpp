
#include <iostream>
#include <fstream>
#include <memory>
#include <cmath>

#include "../../src/adaptive.hpp"
#include "../../src/explicitRK.hpp"

using namespace ASC_ode;
using namespace nanoblas;

class ArenstorfOrbit : public NonlinearFunction
{
    const double mu = 0.012277471;
    const double mu_hat = 1.0 - mu;

public:
    size_t dimX() const override { return 4; }
    size_t dimF() const override { return 4; }

    void evaluate(VectorView<double> y,
                  VectorView<double> f) const override
    {
        double x = y(0);
        double z = y(1);
        double vx = y(2);
        double vy = y(3);

        double q1 = x + mu;
        double q2 = x - mu_hat;

        double r1 = std::sqrt(q1*q1 + z*z);
        double r2 = std::sqrt(q2*q2 + z*z);

        double N1 = r1*r1*r1;
        double N2 = r2*r2*r2;

        f(0) = vx;
        f(1) = vy;

        f(2) = x + 2.0*vy
             - mu_hat*q1/N1
             - mu*q2/N2;

        f(3) = z - 2.0*vx
             - mu_hat*z/N1
             - mu*z/N2;
    }

    void evaluateDeriv(VectorView<double> y,
                       MatrixView<double> df) const override
    {
        double x = y(0);
        double z = y(1);

        double q1 = x + mu;
        double q2 = x - mu_hat;

        double r1 = std::sqrt(q1*q1 + z*z);
        double r2 = std::sqrt(q2*q2 + z*z);

        double r1_3 = r1*r1*r1;
        double r2_3 = r2*r2*r2;
        double r1_5 = r1_3*r1*r1;
        double r2_5 = r2_3*r2*r2;

        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                df(i,j) = 0.0;

        df(0,2) = 1.0;
        df(1,3) = 1.0;

        df(2,0) =
            1.0
            - mu_hat*(1.0/r1_3 - 3.0*q1*q1/r1_5)
            - mu*(1.0/r2_3 - 3.0*q2*q2/r2_5);

        df(2,1) =
            3.0*mu_hat*q1*z/r1_5
            + 3.0*mu*q2*z/r2_5;

        df(2,3) = 2.0;

        df(3,0) =
            3.0*mu_hat*z*q1/r1_5
            + 3.0*mu*z*q2/r2_5;

        df(3,1) =
            1.0
            - mu_hat*(1.0/r1_3 - 3.0*z*z/r1_5)
            - mu*(1.0/r2_3 - 3.0*z*z/r2_5);

        df(3,2) = -2.0;
    }
};


int main()
{
    const double T = 17.0652166;
    const double tol = 1e-6;
    const double position_tolerance = 1.0 / 384000.0;

    auto rhs = std::make_shared<ArenstorfOrbit>();

    // Bogacki-Shampine 3(2) coefficients
    Matrix<> A {
        {0.0,     0.0, 0.0, 0.0},
        {0.5,     0.0, 0.0, 0.0},
        {0.0,    0.75, 0.0, 0.0},
        {2.0/9.0, 1.0/3.0, 4.0/9.0, 0.0}
    };

    Vector<> b2 {7.0/24.0, 1.0/4.0, 1.0/3.0, 1.0/8.0};
    Vector<> b3 {2.0/9.0, 1.0/3.0, 4.0/9.0, 0.0};
    Vector<> c  {0.0, 0.5, 0.75, 1.0};

    auto method2 = std::make_shared<ExplicitRungeKutta>(rhs, A, b2, c);
    auto method3 = std::make_shared<ExplicitRungeKutta>(rhs, A, b3, c);

    EmbeddedTimeStepperPair adaptive_stepper(rhs, method2, method3, 2);

    // Initial state: x, y, vx, vy
    Vector<> y(4);
    y(0) = 0.994;
    y(1) = 0.0;
    y(2) = 0.0;
    y(3) = -2.0015851063790825;

    // Adaptive integration and CSV output
    std::ofstream adaptive_file("demos/chapter20_tests/arenstorf_adaptive.csv");
    adaptive_file << "t,dt,x,y\n";

    double previous_t = 0.0;

    int adaptive_steps = 0;

    auto callback = [&](double t, VectorView<double> state)
    {
        adaptive_steps++;

        double dt = t - previous_t;

        adaptive_file << t << "," << dt << ","
                    << state(0) << "," << state(1) << "\n";

        previous_t = t;
    };
    std::cout << "Running adaptive Bogacki-Shampine method...\n";

    SolveODE_Adaptive(adaptive_stepper, T, 0.01, tol, y, callback);
    std::cout << "Number of adaptive steps = "
          << adaptive_steps << "\n";

    adaptive_file.close();

    double adaptive_error =
        std::sqrt((y(0) - 0.994)*(y(0) - 0.994)
                + y(1)*y(1));

    std::cout << "\nAdaptive result:\n";
    std::cout << "x(T) = " << y(0) << "\n";
    std::cout << "y(T) = " << y(1) << "\n";
    std::cout << "Position error = " << adaptive_error << "\n";
    std::cout << "Position error in km = "
              << adaptive_error * 384000.0 << "\n";

    // Constant-step classical RK4 comparison
    Matrix<> A4 {
        {0.0, 0.0, 0.0, 0.0},
        {0.5, 0.0, 0.0, 0.0},
        {0.0, 0.5, 0.0, 0.0},
        {0.0, 0.0, 1.0, 0.0}
    };

    Vector<> b4 {1.0/6.0, 1.0/3.0, 1.0/3.0, 1.0/6.0};
    Vector<> c4 {0.0, 0.5, 0.5, 1.0};

    ExplicitRungeKutta rk4(rhs, A4, b4, c4);

    std::cout << "\nRunning constant-step RK4...\n";

    int N = 10;
    double rk4_error = 0.0;

    do
    {
        N *= 2;

        Vector<> y_rk4(4);
        y_rk4(0) = 0.994;
        y_rk4(1) = 0.0;
        y_rk4(2) = 0.0;
        y_rk4(3) = -2.0015851063790825;

        double h = T / N;

        for (int i = 0; i < N; i++)
            rk4.doStep(h, y_rk4);

        rk4_error =
            std::sqrt((y_rk4(0) - 0.994)*(y_rk4(0) - 0.994)
                    + y_rk4(1)*y_rk4(1));

    } while (rk4_error > position_tolerance);

    std::cout << "\nConstant-step RK4 result:\n";
    std::cout << "Number of steps = " << N << "\n";
    std::cout << "Step size = " << T/N << "\n";
    std::cout << "Position error = " << rk4_error << "\n";
    std::cout << "Position error in km = "
              << rk4_error * 384000.0 << "\n";

    return 0;
}
