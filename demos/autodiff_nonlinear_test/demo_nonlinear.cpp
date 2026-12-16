#include "../../src/nonlinfunc_ad.hpp"

using namespace ASC_ode;

class MyFuncAD : public NonlinearFunctionAutoDiff<MyFuncAD>
{
public:
    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    template <typename T>
    void T_evaluate(VectorView<T> x, VectorView<T> f) const
    {
        f(0) = x(0) * x(1);
        f(1) = x(0) * x(0) + sin(x(1));
    }
};

class MyFuncNumDiff : public NonlinearFunctionNumDiff
{
public:
    using NonlinearFunctionNumDiff::NonlinearFunctionNumDiff;

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    void evaluate(VectorView<double> x,
                  VectorView<double> f) const override
    {
        f(0) = x(0) * x(1);
        f(1) = x(0) * x(0) + std::sin(x(1));
    }
};

int main()
{
    MyFuncAD func_ad;
    MyFuncNumDiff func_num;

    Vector<> x(2);
    x(0) = 2.0;
    x(1) = 1.0;

    Matrix<> J_ad(2, 2);
    Matrix<> J_num(2, 2);

    func_ad.evaluateDeriv(x, J_ad);
    func_num.evaluateDeriv(x, J_num);

    std::cout << "Analytical Jacobian:\n";
    std::cout << "2  1\n";
    std::cout << "4  " << std::cos(1.0) << "\n\n";

    std::cout << "Automatic differentiation:\n";
    for (int i = 0; i < 2; i++)
    {
        for (int j = 0; j < 2; j++)
            std::cout << J_ad(i,j) << " ";
        std::cout << "\n";
    }

    std::cout << "\nNumerical differentiation:\n";
    for (int i = 0; i < 2; i++)
    {
        for (int j = 0; j < 2; j++)
            std::cout << J_num(i,j) << " ";
        std::cout << "\n";
    }

    return 0;
}