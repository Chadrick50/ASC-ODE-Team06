
#include <iostream>
#include <fstream>
#include <memory>
#include <iomanip>
#include <stdexcept>
#include <chrono>

#include "../../src/nonlinfunc.hpp"
#include "../../src/explicitRK.hpp"
#include "../../src/adaptive.hpp"

using namespace ASC_ode;


class Oregonator : public NonlinearFunction
{
private:

    const double k1 = 1.34;
    const double k2 = 1.6e9;
    const double k3 = 8.0e3;
    const double k4 = 4.0e7;
    const double k5 = 1.0;

public:

    size_t dimX() const override { return 5; }
    size_t dimF() const override { return 5; }

    void evaluate(
        VectorView<double> c,
        VectorView<double> f) const override
    {
        double c1 = c(0);
        double c2 = c(1);
        double c3 = c(2);
        double c5 = c(4);

        f(0) = -k1*c1*c2 - k3*c1*c3 + k4*c3*c3;

        f(1) = -k1*c1*c2 - k2*c2*c3 + k5*c5;

        f(2) = k1*c1*c2 - k2*c2*c3
               + k3*c1*c3 - 2.0*k4*c3*c3;

        f(3) = k1*c1*c2 + 2.0*k2*c2*c3
               + k4*c3*c3;

        f(4) = k3*c1*c3 - k5*c5;
    }

    void evaluateDeriv(
        VectorView<double> c,
        MatrixView<double> df) const override
    {
        double c1 = c(0);
        double c2 = c(1);
        double c3 = c(2);

        // Initialize the Jacobian to zero
        for (size_t i = 0; i < 5; i++)
            for (size_t j = 0; j < 5; j++)
                df(i,j) = 0.0;

        // First equation
        df(0,0) = -k1*c2 - k3*c3;
        df(0,1) = -k1*c1;
        df(0,2) = -k3*c1 + 2.0*k4*c3;

        // Second equation
        df(1,0) = -k1*c2;
        df(1,1) = -k1*c1 - k2*c3;
        df(1,2) = -k2*c2;
        df(1,4) = k5;

        // Third equation
        df(2,0) = k1*c2 + k3*c3;
        df(2,1) = k1*c1 - k2*c3;
        df(2,2) = -k2*c2 + k3*c1 - 4.0*k4*c3;

        // Fourth equation
        df(3,0) = k1*c2;
        df(3,1) = k1*c1 + 2.0*k2*c3;
        df(3,2) = 2.0*k2*c2 + 2.0*k4*c3;

        // Fifth equation
        df(4,0) = k3*c3;
        df(4,2) = k3*c1;
        df(4,4) = -k5;
    }
};


int main()
{
    try
    {
        // --------------------------------------------------
        // Parameters
        // --------------------------------------------------

        const double tend = 300.0;
        const double tau_initial = 1e-6;

        const double atol = 1e-12;
        const double rtol = 1e-6;

        // --------------------------------------------------
        // Create the Oregonator model
        // --------------------------------------------------

        auto rhs = std::make_shared<Oregonator>();

        // --------------------------------------------------
        // Bogacki-Shampine 3(2) coefficients
        // --------------------------------------------------

        Matrix<> A(4,4);
        Vector<> b2(4), b3(4), c(4);

        // Initialize A
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                A(i,j) = 0.0;

        // Runge-Kutta matrix
        A(1,0) = 1.0/2.0;

        A(2,1) = 3.0/4.0;

        A(3,0) = 2.0/9.0;
        A(3,1) = 1.0/3.0;
        A(3,2) = 4.0/9.0;

        // Second-order weights
        b2(0) = 7.0/24.0;
        b2(1) = 1.0/4.0;
        b2(2) = 1.0/3.0;
        b2(3) = 1.0/8.0;

        // Third-order weights
        b3(0) = 2.0/9.0;
        b3(1) = 1.0/3.0;
        b3(2) = 4.0/9.0;
        b3(3) = 0.0;

        // Nodes
        c(0) = 0.0;
        c(1) = 1.0/2.0;
        c(2) = 3.0/4.0;
        c(3) = 1.0;

        // --------------------------------------------------
        // Construct the two Runge-Kutta methods
        // --------------------------------------------------

        auto method2 = std::make_shared<ExplicitRungeKutta>(
            rhs, A, b2, c);

        auto method3 = std::make_shared<ExplicitRungeKutta>(
            rhs, A, b3, c);

        // --------------------------------------------------
        // Construct embedded pair with scaled error
        // --------------------------------------------------

        EmbeddedTimeStepperPair stepper(
            rhs, method2, method3, 2, atol, rtol);

        // --------------------------------------------------
        // Initial conditions
        // --------------------------------------------------

        Vector<> y(5);

        y(0) = 0.05;
        y(1) = 1e-4;
        y(2) = 1e-10;
        y(3) = 0.1;
        y(4) = 1e-4;

        // --------------------------------------------------
        // CSV output
        // --------------------------------------------------

        std::ofstream file("demos/chapter20_tests/oregonator_adaptive.csv");

        if (!file.is_open())
            throw std::runtime_error(
                "Could not open oregonator_adaptive.csv");

        file << std::setprecision(16);

        file << "t,c1,c2,c3,c4,c5\n";

        // Write initial condition
        file << 0.0 << ","
             << y(0) << ","
             << y(1) << ","
             << y(2) << ","
             << y(3) << ","
             << y(4) << "\n";

        // --------------------------------------------------
        // Count accepted steps
        // --------------------------------------------------

        size_t accepted_steps = 0;

        auto callback =
            [&](double t, VectorView<double> solution)
        {
            accepted_steps++;

            file << t << ","
                 << solution(0) << ","
                 << solution(1) << ","
                 << solution(2) << ","
                 << solution(3) << ","
                 << solution(4) << "\n";
        };

        // --------------------------------------------------
        // Solve the ODE
        // --------------------------------------------------

        std::cout << "Running adaptive Oregonator simulation...\n";

        auto start = std::chrono::steady_clock::now();

        SolveODE_Adaptive_Scaled(
            stepper,
            tend,
            tau_initial,
            y,
            callback);

        auto end = std::chrono::steady_clock::now();

        double elapsed =
            std::chrono::duration<double>(end - start).count();

        std::cout << "Elapsed time = " << elapsed << " seconds\n";

        file.close();

        // --------------------------------------------------
        // Output results
        // --------------------------------------------------

        std::cout << "\nAdaptive result:\n";

        std::cout << "c1(T) = " << y(0) << "\n";
        std::cout << "c2(T) = " << y(1) << "\n";
        std::cout << "c3(T) = " << y(2) << "\n";
        std::cout << "c4(T) = " << y(3) << "\n";
        std::cout << "c5(T) = " << y(4) << "\n";

        std::cout << "\nAccepted steps = "
                  << accepted_steps << "\n";

        std::cout << "CSV written to demos/chapter20_tests/oregonator_adaptive.csv\n";
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    return 0;
}
