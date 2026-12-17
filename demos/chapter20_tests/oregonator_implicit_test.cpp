
#include <iostream>
#include <fstream>
#include <memory>
#include <chrono>
#include <exception>

#include "../../src/adaptive.hpp"
#include "../../src/radauIIA.hpp"

namespace ASC_ode
{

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

} // namespace ASC_ode


int main()
{
    using namespace ASC_ode;

    auto rhs = std::make_shared<Oregonator>();

    // Same tolerances as the explicit simulation
    const double atol = 1e-12;
    const double rtol = 1e-6;
    const double tend = 300.0;

    // Initial concentrations
    Vector<> y(5);
    y(0) = 0.05;
    y(1) = 1e-4;
    y(2) = 1e-10;
    y(3) = 0.1;
    y(4) = 1e-4;

    // Construct the embedded pair:
    // Method 1 = implicit Euler (order 1)
    // Method 2 = Radau IIA (order 3)
    auto implicit_euler =
        std::make_shared<ImplicitEuler>(rhs);

    auto radau =
        std::make_shared<RadauIIA>(rhs);

    EmbeddedTimeStepperPair stepper(
        rhs,
        implicit_euler,
        radau,
        1,
        atol,
        rtol
    );

    // Open CSV file
    std::ofstream file(
        "demos/chapter20_tests/oregonator_implicit.csv"
    );

    if (!file)
    {
        std::cerr << "Could not open CSV file!\n";
        return 1;
    }

    file << "t,c1,c2,c3,c4,c5\n";

    size_t accepted_steps = 0;

    auto callback =
        [&](double t, VectorView<double> y)
    {
        accepted_steps++;

        file << t;

        for (size_t i = 0; i < 5; i++)
            file << "," << y(i);

        file << "\n";
    };

    std::cout << "Running adaptive implicit Oregonator simulation...\n";

    auto start = std::chrono::steady_clock::now();

    try
    {
        SolveODE_Adaptive_Scaled(
            stepper,
            tend,
            1e-6,
            y,
            callback
        );
    }
    catch (const std::exception& e)
    {
        std::cerr << "Error: " << e.what() << "\n";
        return 1;
    }

    auto end = std::chrono::steady_clock::now();

    double elapsed =
        std::chrono::duration<double>(end - start).count();

    file.close();

    std::cout << "\nImplicit adaptive result:\n";

    for (size_t i = 0; i < 5; i++)
        std::cout << "c" << i+1 << "(T) = " << y(i) << "\n";

    std::cout << "\nAccepted steps = " << accepted_steps << "\n";
    std::cout << "Elapsed time = " << elapsed << " seconds\n";
    std::cout << "CSV written to demos/chapter20_tests/oregonator_implicit.csv\n";

    return 0;
}
