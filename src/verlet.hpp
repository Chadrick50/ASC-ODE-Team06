#ifndef VERLET_HPP
#define VERLET_HPP

#include "timestepper.hpp"

namespace ASC_ode {
  using namespace nanoblas;

  // Stoermer-Verlet (velocity Verlet) for second order systems q'' = a(q),
  // written as first order system y = (q, v), y' = rhs(y) = (v, a(q)).
  // second half of rhs must not depend on v
  class StoermerVerlet : public TimeStepper
  {
    Vector<> m_f;
    size_t m_n;
  public:
    StoermerVerlet(std::shared_ptr<NonlinearFunction> rhs)
      : TimeStepper(rhs), m_f(rhs->dimF()), m_n(rhs->dimX()/2) { }

    void doStep(double tau, VectorView<double> y) override
    {
      auto q = y.range(0, m_n);
      auto v = y.range(m_n, 2*m_n);

      m_rhs->evaluate(y, m_f);                   
      v += 0.5*tau * m_f.range(m_n, 2*m_n);     
      q += tau * v;                               
      m_rhs->evaluate(y, m_f);                   
      v += 0.5*tau * m_f.range(m_n, 2*m_n);       
    }
  };

   // turns the second order system q'' = acc(q) into the first order system
  // y = (q, v), y' = (v, acc(q)) need this for stoermerverlet
  class SecondOrderAsFirstOrder : public NonlinearFunction
  {
    std::shared_ptr<NonlinearFunction> m_acc;
    size_t m_n;
  public:
    SecondOrderAsFirstOrder(std::shared_ptr<NonlinearFunction> acc)
      : m_acc(acc), m_n(acc->dimX()) { }

    size_t dimX() const override { return 2*m_n; }
    size_t dimF() const override { return 2*m_n; }

    void evaluate(VectorView<double> x, VectorView<double> f) const override
    {
      f.range(0, m_n) = x.range(m_n, 2*m_n);                  // q' = v
      m_acc->evaluate(x.range(0, m_n), f.range(m_n, 2*m_n));  // v' = acc(q)
    }

    void evaluateDeriv(VectorView<double> x, MatrixView<double> df) const override
    {
      df = 0.0;
      for (size_t i = 0; i < m_n; i++)
        df(i, m_n+i) = 1.0;
      Matrix<> dacc(m_n, m_n);
      m_acc->evaluateDeriv(x.range(0, m_n), dacc);
      for (size_t i = 0; i < m_n; i++)
        for (size_t j = 0; j < m_n; j++)
          df(m_n+i, j) = dacc(i,j);
    }
  };
}

#endif // VERLET_HPP