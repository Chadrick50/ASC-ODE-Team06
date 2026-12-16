
#ifndef NONLINFUNC_AD_HPP
#define NONLINFUNC_AD_HPP

#include "nonlinfunc.hpp"
#include "autodiff.hpp"

namespace ASC_ode
{

  // Numerical differentiation using central differences
  class NonlinearFunctionNumDiff : public NonlinearFunction
  {
    double m_eps;

  public:
    NonlinearFunctionNumDiff(double eps = 1e-6)
      : m_eps(eps)
    {}

    void evaluateDeriv(
        VectorView<double> x,
        MatrixView<double> df) const override
    {
      Vector<> xl(dimX()), xr(dimX());
      Vector<> fl(dimF()), fr(dimF());

      for (size_t i = 0; i < dimX(); i++)
      {
        xl = x;
        xr = x;

        xl(i) -= m_eps;
        xr(i) += m_eps;

        evaluate(xl, fl);
        evaluate(xr, fr);

        df.col(i) = 1.0 / (2.0 * m_eps) * (fr - fl);
      }
    }
  };


  // Automatic differentiation using the AutoDiff class
  template <typename NLF>
  class NonlinearFunctionAutoDiff : public NonlinearFunction
  {
  public:

    void evaluate(
        VectorView<double> x,
        VectorView<double> f) const override
    {
      static_cast<const NLF*>(this)->T_evaluate(x, f);
    }

    void evaluateDeriv(
        VectorView<double> x,
        MatrixView<double> df) const override
    {
      Vector<AutoDiff<1>> adx(dimX());
      Vector<AutoDiff<1>> adf(dimF());

      for (size_t i = 0; i < dimX(); i++)
      {
        // Initialize all variables with their current values
        for (size_t j = 0; j < dimX(); j++)
          adx(j) = x(j);

        // Differentiate with respect to variable i
        adx(i) = Variable<0>(x(i));

        // Evaluate function using automatic differentiation
        static_cast<const NLF*>(this)->T_evaluate(adx, adf);

        // Store the derivatives in the Jacobian
        for (size_t j = 0; j < dimF(); j++)
          df(j, i) = adf(j).deriv()[0];
      }
    }
  };

}

#endif
