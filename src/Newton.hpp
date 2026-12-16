#ifndef Newton_h
#define Newton_h

#include <functional>
#include <stdexcept>

#include "nonlinfunc.hpp"
#include <inverse.hpp>
#include <iostream>

namespace ASC_ode
{
  // Newton's method for func(x) = 0: x is the initial guess, and returns the solution.
  // Throws if not converged within maxsteps.
  // inline: a non-template function defined in a header, included by several .cpp files
  inline void NewtonSolver (std::shared_ptr<NonlinearFunction> func, VectorView<double> x,
                            double tol = 1e-10, int maxsteps = 10,
                            std::function<void(int,double,VectorView<double>)> callback = nullptr)
  {    Vector<double> res(func->dimF());
    Vector<double> dx(func->dimX());
    Matrix<double> fprime(func->dimF(), func->dimX());

    for (int i = 0; i < maxsteps; i++)
      {
        func->evaluate(x, res);
        double err= norm(res);
        if (err < tol) return;

        func->evaluateDeriv(x, fprime);

        calcInverse(fprime);
        dx = fprime*res;
        x -= dx;
        
        if (callback)
          callback(i, err, x);

        // For stiff problems (e.g. stiff springs) the residual can stagnate at the
        // level of rounding errors above tol. Then we stop when the Newton update
        // is negligible compared to x.
        if (norm(dx) < 1e-8 * (1 + norm(x))) return;
      }

    throw std::domain_error("Newton did not converge");
  }

}

#endif
