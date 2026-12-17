
#ifndef RADAU_IIA_HPP
#define RADAU_IIA_HPP

#include <memory>
#include <stdexcept>
#include <cmath>

#include "timestepper.hpp"

namespace ASC_ode
{

    // Nonlinear system for the two stages of the
    // two-stage Radau IIA method.
    class RadauStageEquation : public NonlinearFunction
    {
    private:
        std::shared_ptr<NonlinearFunction> m_rhs;

        size_t m_n;

        Vector<> m_yold;
        Vector<> m_y1;
        Vector<> m_y2;

        mutable Matrix<> m_j1;
        mutable Matrix<> m_j2;

        double m_tau = 0.0;

        const double a11 = 5.0 / 12.0;
        const double a12 = -1.0 / 12.0;
        const double a21 = 3.0 / 4.0;
        const double a22 = 1.0 / 4.0;

    public:

        RadauStageEquation(
            std::shared_ptr<NonlinearFunction> rhs)
            : m_rhs(rhs),
              m_n(rhs->dimX()),
              m_yold(m_n),
              m_y1(m_n),
              m_y2(m_n),
              m_j1(m_n, m_n),
              m_j2(m_n, m_n)
        {
        }

        size_t dimX() const override
        {
            return 2 * m_n;
        }

        size_t dimF() const override
        {
            return 2 * m_n;
        }

        void setStep(double tau, VectorView<double> y)
        {
            m_tau = tau;

            for (size_t i = 0; i < m_n; i++)
                m_yold(i) = y(i);
        }

        void evaluate(
            VectorView<double> k,
            VectorView<double> f) const override
        {
            // Stage states:
            // Y1 = y_n + tau*(a11*k1 + a12*k2)
            // Y2 = y_n + tau*(a21*k1 + a22*k2)

            Vector<> y1(m_n);
            Vector<> y2(m_n);

            for (size_t i = 0; i < m_n; i++)
            {
                double k1 = k(i);
                double k2 = k(m_n + i);

                y1(i) = m_yold(i) +
                    m_tau * (a11*k1 + a12*k2);

                y2(i) = m_yold(i) +
                    m_tau * (a21*k1 + a22*k2);
            }

            Vector<> f1(m_n);
            Vector<> f2(m_n);

            m_rhs->evaluate(y1, f1);
            m_rhs->evaluate(y2, f2);

            // Equations: k1 = rhs(Y1), k2 = rhs(Y2)
            for (size_t i = 0; i < m_n; i++)
            {
                f(i) = k(i) - f1(i);
                f(m_n + i) = k(m_n + i) - f2(i);
            }
        }

        void evaluateDeriv(
            VectorView<double> k,
            MatrixView<double> df) const override
        {
            Vector<> y1(m_n);
            Vector<> y2(m_n);

            for (size_t i = 0; i < m_n; i++)
            {
                double k1 = k(i);
                double k2 = k(m_n + i);

                y1(i) = m_yold(i) +
                    m_tau * (a11*k1 + a12*k2);

                y2(i) = m_yold(i) +
                    m_tau * (a21*k1 + a22*k2);
            }

            m_rhs->evaluateDeriv(y1, m_j1);
            m_rhs->evaluateDeriv(y2, m_j2);

            // Jacobian of the coupled stage equations
            for (size_t i = 0; i < m_n; i++)
            {
                for (size_t j = 0; j < m_n; j++)
                {
                    double identity = (i == j) ? 1.0 : 0.0;

                    df(i, j) =
                        identity - m_tau*a11*m_j1(i,j);

                    df(i, m_n+j) =
                        -m_tau*a12*m_j1(i,j);

                    df(m_n+i, j) =
                        -m_tau*a21*m_j2(i,j);

                    df(m_n+i, m_n+j) =
                        identity - m_tau*a22*m_j2(i,j);
                }
            }
        }
    };


    class RadauIIA : public TimeStepper
    {
    private:
        std::shared_ptr<RadauStageEquation> m_equ;
        Vector<> m_k;
        Vector<> m_f;

    public:

        RadauIIA(
            std::shared_ptr<NonlinearFunction> rhs)
            : TimeStepper(rhs),
              m_equ(std::make_shared<RadauStageEquation>(rhs)),
              m_k(2 * rhs->dimX()),
              m_f(rhs->dimX())
        {
        }

        void doStep(
            double tau,
            VectorView<double> y) override
        {
            const size_t n = m_rhs->dimX();

            // Initial guess: both stages equal f(y_n)
            m_rhs->evaluate(y, m_f);

            for (size_t i = 0; i < n; i++)
            {
                m_k(i) = m_f(i);
                m_k(n+i) = m_f(i);
            }

            m_equ->setStep(tau, y);

            // Solve the coupled nonlinear stage equations
            NewtonSolver(m_equ, m_k, 1e-10, 20);

            // Radau IIA update:
            // y_{n+1} = y_n + tau*(3/4*k1 + 1/4*k2)
            for (size_t i = 0; i < n; i++)
            {
                y(i) += tau *
                    (0.75*m_k(i) + 0.25*m_k(n+i));
            }
        }
    };

}

#endif
