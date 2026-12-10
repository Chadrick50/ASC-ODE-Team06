#ifndef EXPLICITRK_HPP
#define EXPLICITRK_HPP

#include <stdexcept>
#include "timestepper.hpp"

namespace ASC_ode {
  using namespace nanoblas;

  // explicit RK method with according butcher tableau (a, b, c),
  // a can only be strictly lower triangular
  // we need no newton solver since stages can be computed explicitly
  class ExplicitRungeKutta : public TimeStepper
  {
    Matrix<> m_a;
    Vector<> m_b, m_c;
    int m_stages;
    int m_n;
    Vector<> m_k;      // all stages k_i
    Vector<> m_ytmp;   // argument for evaluation of f
  public:
    ExplicitRungeKutta(std::shared_ptr<NonlinearFunction> rhs,
      const Matrix<> &a, const Vector<> &b, const Vector<> &c)
    : TimeStepper(rhs), m_a(a), m_b(b), m_c(c),
      m_stages(c.size()), m_n(rhs->dimX()), m_k(m_stages*m_n), m_ytmp(m_n)
    {
      for (int j = 0; j < m_stages; j++)
        for (int l = j; l < m_stages; l++)
          if (m_a(j,l) != 0.0)
            throw std::invalid_argument("ExplicitRungeKutta: a must be strictly lower triangular");
    }

    void doStep(double tau, VectorView<double> y) override
    {
      for (int j = 0; j < m_stages; j++)
      {
        // compute argument of stage j:
        m_ytmp.range(0, m_n) = y;
        for (int l = 0; l < j; l++)
          m_ytmp.range(0, m_n) += tau * m_a(j,l) * m_k.range(l*m_n, (l+1)*m_n);

        m_rhs->evaluate(m_ytmp, m_k.range(j*m_n, (j+1)*m_n));
      }

      for (int j = 0; j < m_stages; j++)
        y += tau * m_b(j) * m_k.range(j*m_n, (j+1)*m_n);
    }
  };


  // Butcher tableau of the classical RK method RK4 with order 4
  // special case for demo purposes
  inline Matrix<double> RK4a { { 0.0, 0.0, 0.0, 0.0 },
                               { 0.5, 0.0, 0.0, 0.0 },
                               { 0.0, 0.5, 0.0, 0.0 },
                               { 0.0, 0.0, 1.0, 0.0 } };
  inline Vector<> RK4b { 1.0/6, 1.0/3, 1.0/3, 1.0/6 };
  inline Vector<> RK4c { 0.0, 0.5, 0.5, 1.0 };
}

#endif // EXPLICITRK_HPP