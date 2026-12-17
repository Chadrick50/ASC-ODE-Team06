
#ifndef ADAPTIVE_HPP
#define ADAPTIVE_HPP

#include <cmath>
#include <memory>
#include <functional>
#include <stdexcept>
#include <algorithm>
#include <limits>
#include <iostream>

#include "timestepper.hpp"

namespace ASC_ode
{

    // ============================================================
    // Base class for time-stepping methods with error estimation
    // ============================================================

    class EmbeddedTimeStepper : public TimeStepper
    {
    public:

        using TimeStepper::TimeStepper;

        size_t dimX() const
        {
            return m_rhs->dimX();
        }

        virtual double doStepWithError(
            double tau, VectorView<double> y) = 0;

        virtual int order() const = 0;
    };


    // ============================================================
    // Combines two time-stepping methods to estimate local error
    // ============================================================

    class EmbeddedTimeStepperPair : public EmbeddedTimeStepper
    {
    private:

        std::shared_ptr<TimeStepper> m_method1;
        std::shared_ptr<TimeStepper> m_method2;

        Vector<> m_y0;
        Vector<> m_y1;
        Vector<> m_y2;

        int m_order;

        double m_atol;
        double m_rtol;
        bool m_use_scaled_error;

    public:

        EmbeddedTimeStepperPair(
            std::shared_ptr<NonlinearFunction> rhs,
            std::shared_ptr<TimeStepper> method1,
            std::shared_ptr<TimeStepper> method2,
            int order,
            double atol = 0.0,
            double rtol = 0.0)

            : EmbeddedTimeStepper(rhs),
              m_method1(method1),
              m_method2(method2),
              m_y0(rhs->dimX()),
              m_y1(rhs->dimX()),
              m_y2(rhs->dimX()),
              m_order(order),
              m_atol(atol),
              m_rtol(rtol),
              m_use_scaled_error(atol > 0.0 && rtol > 0.0)
        {
            if (!m_method1 || !m_method2)
                throw std::invalid_argument(
                    "EmbeddedTimeStepperPair: null method");

            if (m_order < 1)
                throw std::invalid_argument(
                    "EmbeddedTimeStepperPair: invalid order");

            if (atol < 0.0 || rtol < 0.0 ||
                ((atol == 0.0) != (rtol == 0.0)))
                throw std::invalid_argument(
                    "EmbeddedTimeStepperPair: invalid tolerances");
        }


        int order() const override
        {
            return m_order;
        }


        double doStepWithError(
            double tau, VectorView<double> y) override
        {
            // Store the initial solution
            for (size_t i = 0; i < dimX(); i++)
            {
                m_y0(i) = y(i);
                m_y1(i) = y(i);
                m_y2(i) = y(i);
            }

            // Perform one step with each method
            m_method1->doStep(tau, m_y1);
            m_method2->doStep(tau, m_y2);

            // Calculate the error
            double error_squared = 0.0;

            for (size_t i = 0; i < dimX(); i++)
            {
                double diff = m_y2(i) - m_y1(i);

                if (m_use_scaled_error)
                {
                    double scale =
                        m_atol + m_rtol * std::abs(m_y0(i));

                    diff /= scale;
                }

                error_squared += diff * diff;
            }

            // Euclidean norm or scaled RMS norm
            double error;

            if (m_use_scaled_error)
            {
                error = std::sqrt(
                    error_squared / static_cast<double>(dimX()));
            }
            else
            {
                error = std::sqrt(error_squared);
            }

            // Keep the solution from the second method
            for (size_t i = 0; i < dimX(); i++)
                y(i) = m_y2(i);

            return error;
        }


        void doStep(double tau, VectorView<double> y) override
        {
            doStepWithError(tau, y);
        }
    };


    // ============================================================
    // Original adaptive ODE solver
    // ============================================================

    void SolveODE_Adaptive(
        EmbeddedTimeStepper& stepper,
        double tend,
        double tau,
        double tol,
        VectorView<double> y,
        std::function<void(double, VectorView<double>)> callback = nullptr)
    {
        if (tau <= 0.0 || tol <= 0.0 || tend < 0.0)
            throw std::invalid_argument(
                "SolveODE_Adaptive: invalid time or tolerance");

        const int p = stepper.order();

        if (p < 1)
            throw std::invalid_argument(
                "SolveODE_Adaptive: invalid method order");

        double t = 0.0;

        Vector<> y_old(stepper.dimX());

        const double safety = 0.9;
        const double min_factor = 0.2;
        const double max_factor = 5.0;

        const size_t max_steps = 10000000;
        size_t steps = 0;

        while (t < tend)
        {
            if (++steps > max_steps)
                throw std::runtime_error(
                    "SolveODE_Adaptive: maximum number of steps exceeded");

            tau = std::min(tau, tend - t);

            // Store the current solution
            for (size_t i = 0; i < stepper.dimX(); i++)
                y_old(i) = y(i);

            double error = 0.0;
            bool converged = true;

            // Attempt the step
            try
            {
                error = stepper.doStepWithError(tau, y);
            }
            catch (const std::exception&)
            {
                converged = false;
            }

            // Handle failed Newton iterations
            if (!converged)
            {
                for (size_t i = 0; i < stepper.dimX(); i++)
                    y(i) = y_old(i);

                tau *= 0.5;

                if (tau <= std::numeric_limits<double>::epsilon()
                            * std::max(1.0, std::abs(t)))
                    throw std::runtime_error(
                        "SolveODE_Adaptive: step size too small "
                        "after Newton failure");

                continue;
            }

            // Reject invalid error estimates
            if (!std::isfinite(error))
            {
                for (size_t i = 0; i < stepper.dimX(); i++)
                    y(i) = y_old(i);

                tau *= 0.5;
                continue;
            }

            // Accept the step if the error is sufficiently small
            if (error <= tau * tol)
            {
                t += tau;

                if (callback)
                    callback(t, y);

                double factor;

                if (error == 0.0)
                    factor = max_factor;
                else
                    factor = safety *
                        std::pow(0.5 * tau * tol / error, 1.0 / p);

                factor = std::clamp(
                    factor, min_factor, max_factor);

                tau *= factor;
            }
            else
            {
                // Reject the step and restore the old solution
                for (size_t i = 0; i < stepper.dimX(); i++)
                    y(i) = y_old(i);

                double factor = safety *
                    std::pow(0.5 * tau * tol / error, 1.0 / p);

                factor = std::clamp(
                    factor, min_factor, 1.0);

                tau *= factor;
            }

            if (tau <= std::numeric_limits<double>::epsilon()
                        * std::max(1.0, std::abs(t)))
                throw std::runtime_error(
                    "SolveODE_Adaptive: step size too small");
        }
    }


    // ============================================================
    // Adaptive ODE solver with scaled error norm
    // ============================================================

    void SolveODE_Adaptive_Scaled(
        EmbeddedTimeStepper& stepper,
        double tend,
        double tau,
        VectorView<double> y,
        std::function<void(double, VectorView<double>)> callback = nullptr)
    {
        if (tau <= 0.0 || tend < 0.0)
            throw std::invalid_argument(
                "SolveODE_Adaptive_Scaled: invalid time or step size");

        const int p = stepper.order();

        if (p < 1)
            throw std::invalid_argument(
                "SolveODE_Adaptive_Scaled: invalid method order");

        double t = 0.0;

        Vector<> y_old(stepper.dimX());

        const double safety = 0.9;
        const double min_factor = 0.2;
        const double max_factor = 5.0;

        const size_t max_steps = 100000000;
        size_t steps = 0;

        while (t < tend)
        {
            if (++steps > max_steps)
                throw std::runtime_error(
                    "SolveODE_Adaptive_Scaled: maximum steps exceeded");

            tau = std::min(tau, tend - t);

            // Store the solution before attempting the step
            for (size_t i = 0; i < stepper.dimX(); i++)
                y_old(i) = y(i);

            double error = 0.0;
            bool converged = true;

            try
            {
                error = stepper.doStepWithError(tau, y);
            }
            catch (const std::exception&)
            {
                converged = false;
            }

            // Handle failed iterations or invalid error estimates
            if (!converged || !std::isfinite(error))
            {
                for (size_t i = 0; i < stepper.dimX(); i++)
                    y(i) = y_old(i);

                tau *= 0.5;
            }
            else if (error <= 1.0)
            {
                // Accept the step
                t += tau;

                if (callback)
                    callback(t, y);

                // Update step size
                double factor;

                if (error == 0.0)
                    factor = max_factor;
                else
                    factor = safety *
                        std::pow(1.0 / error, 1.0 / (p + 1));

                factor = std::clamp(
                    factor, min_factor, max_factor);

                tau *= factor;
            }
            else
            {
                // Reject the step and restore the old solution
                for (size_t i = 0; i < stepper.dimX(); i++)
                    y(i) = y_old(i);

                double factor = safety *
                    std::pow(1.0 / error, 1.0 / (p + 1));

                factor = std::clamp(
                    factor, min_factor, 1.0);

                tau *= factor;
            }

            if (tau <= std::numeric_limits<double>::epsilon()
                        * std::max(1.0, std::abs(t)))
                throw std::runtime_error(
                    "SolveODE_Adaptive_Scaled: step size too small");
        }
    }

}

#endif
