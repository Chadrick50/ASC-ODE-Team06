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
}

#endif // VERLET_HPP