#ifndef ADAPTIVE_HPP
#define ADAPTIVE_HPP

#include "timestepper.hpp"
#include "Newton.hpp"

namespace ASC_ode
{

  class EmbeddedTimeStepper : public TimeStepper
  {
  protected:
    std::shared_ptr<NonlinearFunction> m_rhs;
  public:
    using TimeStepper::TimeStepper;
    // advances y by tau, returns the estimated local error
    virtual double doStepWithError (double tau, VectorView<double> y) = 0;
    // order p of the method used for the error estimate
    virtual int order() const = 0;
  };

  class EmbeddedTimeStepperPair : public EmbeddedTimeStepper
  {
  private:
      std::shared_ptr<TimeStepper> m_method1;
      std::shared_ptr<TimeStepper> m_method2;
      Vector<> m_y1;
      Vector<> m_y2;
      int m_order;

  public:
      EmbeddedTimeStepperPair(
          std::shared_ptr<NonlinearFunction> rhs,
          std::shared_ptr<TimeStepper> method1,
          std::shared_ptr<TimeStepper> method2,
          int order)
          : EmbeddedTimeStepper(rhs),
            m_method1(method1),
            m_method2(method2),
            m_y1(rhs->dimX()),
            m_y2(rhs->dimX()),
            m_order(order)
      {}

      int order() const override
      {
          return m_order;
      }

      double doStepWithError(
          double tau, VectorView<double> y) override
      {
          // Copy initial solution
          m_y1 = y;
          m_y2 = y;

          // Perform one step with each method
          m_method1->doStep(tau, m_y1);
          m_method2->doStep(tau, m_y2);

          // Calculate error estimate
          double error = 0.0;

          for (size_t i = 0; i < m_y1.Size(); i++)
          {
              double diff = m_y2(i) - m_y1(i);
              error += diff * diff;
          }

          error = std::sqrt(error);

          // Keep the more accurate solution
          y = m_y2;

          return error;
      }

      void doStep(double tau, VectorView<double> y) override
      {
          doStepWithError(tau, y);
      }
  };


}

#endif