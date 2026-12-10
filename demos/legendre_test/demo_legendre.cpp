
#include "../../src/autodiff.hpp"

#include <iostream>
#include <fstream>
#include <vector>

using namespace ASC_ode;

// Calculate Legendre polynomials recursively
template <typename T>
void LegendrePolynomials(int n, T x, std::vector<T>& P)
{
    P.resize(n + 1);

    P[0] = T(1);

    if (n == 0)
        return;

    P[1] = x;

    for (int k = 2; k <= n; ++k)
    {
        P[k] = (T(2*k - 1) * x * P[k-1]
                - T(k - 1) * P[k-2]) / T(k);
    }
}


int main()
{
    const int max_order = 5;
    const double x_min = -1.0;
    const double x_max = 1.0;
    const double dx = 0.01;

    std::ofstream file("demos/legendre_test/legendre.csv");

    if (!file.is_open())
    {
        std::cerr << "Could not open output file!" << std::endl;
        return 1;
    }

    // CSV header
    file << "x";

    for (int n = 0; n <= max_order; ++n)
    {
        file << ",P" << n << ",dP" << n;
    }

    file << "\n";

    // Evaluate polynomials and derivatives
    for (double x_value = x_min;
         x_value <= x_max + 1e-9;
         x_value += dx)
    {
        // Create independent variable for AutoDiff
        AutoDiff<1> x{Variable<0, double>(x_value)};

        std::vector<AutoDiff<1>> P;

        LegendrePolynomials(max_order, x, P);

        file << x_value;

        for (int n = 0; n <= max_order; ++n)
        {
            file << "," << P[n].value()
                 << "," << P[n].deriv()[0];
        }

        file << "\n";
    }

    file.close();

    std::cout << "Legendre polynomials evaluated successfully."
              << std::endl;

    std::cout << "Results saved to legendre.csv" << std::endl;

    return 0;
}
