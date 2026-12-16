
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

    // Base class for time-stepping methods with error estimation
    class EmbeddedTimeStepper : public TimeStepper
    {
    public:

        using TimeStepper::TimeStepper;

        // Dimension of the solution
        size_t dimX() const
        {
            return m_rhs->dimX();
        }

        // Advances y by tau and returns the estimated local error
        virtual double doStepWithError(
            double tau, VectorView<double> y) = 0;

        // Order of the method used for error estimation
        virtual int order() const = 0;
    };


    // Combines two time-stepping methods to estimate the local error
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
        {
            if (!m_method1 || !m_method2)
                throw std::invalid_argument(
                    "EmbeddedTimeStepperPair: null method");

            if (m_order < 1)
                throw std::invalid_argument(
                    "EmbeddedTimeStepperPair: invalid order");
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
                m_y1(i) = y(i);
                m_y2(i) = y(i);
            }

            // Perform one step with each method
            m_method1->doStep(tau, m_y1);
            m_method2->doStep(tau, m_y2);

            // Calculate the Euclidean error norm
            double error_squared = 0.0;

            for (size_t i = 0; i < dimX(); i++)
            {
                double diff = m_y2(i) - m_y1(i);
                error_squared += diff * diff;
            }

            double error = std::sqrt(error_squared);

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


    // Adaptive ODE solver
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

        // Backup of the solution before every attempted step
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

            // Do not step beyond the final time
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
                // For example, Newton's method did not converge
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
                    std::cerr << "Adaptive solver diagnostic:\n"
                        << "t = " << t << "\n"
                        << "tau = " << tau << "\n"
                        << "error = " << error << "\n"
                        << "allowed error = " << tau * tol << "\n";
                    throw std::runtime_error(
                        "SolveODE_Adaptive: step size too small "
                        "after Newton failure");

                continue;
            }

            // Accept the step if the error is sufficiently small
            if (error <= tau * tol)
            {
                t += tau;

                if (callback)
                    callback(t, y);

                // Calculate the next step size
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

                if (tau <= std::numeric_limits<double>::epsilon()
                            * std::max(1.0, std::abs(t)))
                    throw std::runtime_error(
                        "SolveODE_Adaptive: step size too small");
            }
        }
    }

}

#endif
