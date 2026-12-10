
#include "../../src/autodiff.hpp"
#include "../../src/nonlinfunc.hpp"
#include <vector.hpp>
#include <matrix.hpp>


using namespace ASC_ode;

class PendulumAD : public NonlinearFunction
{
private:
    double m_length;
    double m_gravity;

public:
    PendulumAD(double length, double gravity = 9.81)
        : m_length(length), m_gravity(gravity)
    {}

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    // Evaluate the right-hand side using double
    void evaluate(VectorView<double> x,
                  VectorView<double> f) const override
    {
        T_evaluate<double>(x, f);
    }

    // Calculate the Jacobian using AutoDiff
    void evaluateDeriv(VectorView<double> x,
                       MatrixView<double> df) const override
    {
        Vector<AutoDiff<2>> x_ad(2);
        Vector<AutoDiff<2>> f_ad(2);

        // Define the two independent variables
        x_ad(0) = Variable<0>(x(0));
        x_ad(1) = Variable<1>(x(1));

        // Evaluate using automatic differentiation
        T_evaluate<AutoDiff<2>>(x_ad, f_ad);

        // Extract the derivatives
        for (size_t i = 0; i < 2; i++)
        {
            for (size_t j = 0; j < 2; j++)
            {
                df(i,j) = f_ad(i).deriv()[j];
            }
        }
    }

    // Generic implementation of the right-hand side
    template <typename T>
    void T_evaluate(VectorView<T> x,
                    VectorView<T> f) const
    {
        f(0) = x(1);
        f(1) = T(-m_gravity / m_length) * sin(x(0));    }
};


int main()
{
    // Create pendulum with length L = 2 and gravity g = 9.81
    PendulumAD pendulum(2.0, 9.81);

    // Define test state x = (theta, theta_dot)
    Vector<> x(2);
    x(0) = 0.5;
    x(1) = 1.0;

    // Evaluate the pendulum function
    Vector<> f(2);
    pendulum.evaluate(x, f);

    // Evaluate the Jacobian using automatic differentiation
    Matrix<> df(2, 2);
    pendulum.evaluateDeriv(x, df);

    // Expected results
    Vector<> f_expected(2);
    f_expected(0) = 1.0;
    f_expected(1) = -9.81 / 2.0 * std::sin(0.5);

    Matrix<> df_expected(2, 2);
    df_expected(0, 0) = 0.0;
    df_expected(0, 1) = 1.0;
    df_expected(1, 0) = -9.81 / 2.0 * std::cos(0.5);
    df_expected(1, 1) = 0.0;

    // Print function values
    std::cout << "Function evaluation:\n";
    for (int i = 0; i < 2; i++)
        std::cout << "f(" << i << ") = " << f(i)
                  << " (expected: " << f_expected(i) << ")\n";

    // Print Jacobian
    std::cout << "\nJacobian:\n";
    for (int i = 0; i < 2; i++)
    {
        for (int j = 0; j < 2; j++)
            std::cout << df(i, j) << " ";
        std::cout << "\n";
    }

    // Check results
    const double tol = 1e-10;
    bool test_passed = true;

    for (int i = 0; i < 2; i++)
        if (std::abs(f(i) - f_expected(i)) > tol)
            test_passed = false;

    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++)
            if (std::abs(df(i, j) - df_expected(i, j)) > tol)
                test_passed = false;

    std::cout << "\nTest result: "
              << (test_passed ? "PASSED" : "FAILED") << "\n";

    return test_passed ? 0 : 1;
}
