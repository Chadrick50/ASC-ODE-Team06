# Autodiff

Chapter 18 introduces differentiation to the class of non-linear functions. Two separate methods are implmented, numerical differentiation via the central difference quotient and automatic differentiation. Differentiation is especially useful for methods where the Jacobian matrix is required, such as Newton's method, which in turn can be utilized in implicit ODE solvers. 

## Numerical differentiation
The derivative at a point $x$ can be approximated by the central difference quotient. It combines the two-sided difference quotient of every direction. For each partial derivative, the approximation is given by:
$$
\frac{\partial f}{\partial x_i}(x) \approx \frac{f(x + \varepsilon e_i) - f(x - \varepsilon e_i)}{2 \varepsilon}.
$$
The vectors $e_i$ represent the $i^{th}$ unit vector of the vector space basis and $\varepsilon$ represents the used step size. Due to the origin of this formula, it can easily be verified that the approximation error is $O(\varepsilon^2)$.
It is important to note, that the value for $\varepsilon$ has to be chosen carefully, as small values increase the accuracy of the approximation, but can also cause issues due to cancellation.
The implementation is provided in `src/nonlinfunc_ad.hpp`.

## Automatic differentiation
Automatic differentiation uses basic rules of calculus to find the derivative of combinations functions at point $x$. This means that the differentiation rules for elementary operations are implemented. This is especially useful for functions of our `nonlinfunc` class as exactly the same operators are used to build these functions and they can therefore be differentiated with autodiff. The big disadvantage of this method is that access to the implementation of the functions is necessary.
For the implementation, the function values and the values of their derivative at point $x$ are stored combined in a vector. For a detailed description of the implementation see ory see [Lecture notebook](https://jschoeberl.github.io/IntroSC/ODEs/implementation_ad.html).

## Excercises

### Additional operators
To fully be able to differentiate functions of the `nonlinfunc` class, three more elementary operators were added to `AutoDiff`:
* Subtraction of two functions:
$$
\frac{\partial (f - g)}{\partial x_i}(x) = \frac{\partial f}{\partial x_i}(x) - \frac{\partial g}{\partial x_i}(x)
$$

* Quotient of two functions for $g(x) \ineq 0$:
$$
\frac{\partial }{\partial x_i} \frac{f}{g}(x) = \frac{\frac{\partial f}{\partial x_i} g - f \frac{\partial g}{\partial x_i}}{g^2} (x)
$$
* Additive inverse of a function:
$$
\frac{\partial -f}{\partial x_i} = -\frac{\partial f}{\partial x_i}
$$ 

### Additional elementary functions
To increase the range of use, additional building blocks were implemented. In the same fashion as the `sin` function and its derivative, also `cos`, `exp` and `log` are added to `autodiff.hpp`.

A small test is conducted on the function $f(x, y):=cos(x) * sin(y)$ at $(x, y) = (1, 2)$:

| Function | Analytic expression | Expected value | Value provided by 'autodiff.hpp' |
| --- | --- | --- | --- |
| $f(x, y)$ | $cos(x) * sin(y)$ | $0.4913$ | $0.4913$ |
| $\nabla f(x, y)$ | $(-sin(x) * sin(y), cos(x) * cos(y))^{\rm T}$ | $(-0.7651, 0.2248)^{\rm T}$ | $(-0.7651, 0.2248)^{\rm T}$ |

### Test on Legendre-polynomials
Another interesting test case for the `nonlinear-function` and `AutoDiff` classes are the Legendre-polynomials. They are recursively defined as follows:
$$
\begin{eqnarray*}
  P_0(x) & = & 1 \\
  P_1(x) & = & x \\
  P_n(x) & = & \frac{2n-1}{n} x P_{n-1}(x) - \frac{n-1}{n} P_{n-2}(x) \qquad n \geq 2
  \end{eqnarray*}
$$
We test the classes for polynomials up to order 5 in the intervall $x \in [-1, 1]$. For this test the Legendre-polynomials are initialized as members of the `AutoDiff` class. They are then evaluated on the intervall $x \in [-1, 1]$ using a step size of $1e-9$. The derivative is calculated using automatic differentation and both the function values and the values of the derivative are stored in a `.csv` file in `/demos/legendre_test/`. Afterwards a Python script, using `matplotlib.pyplot` creates a plot for the Legendre-polynomials and their derivatives. 
The values for the Legendre-polynomials themselves can be seen in the following plot:
'''{figure} pictures/legendre_polynomials.png
:width: 80 %
:align: center

Legendre-polynomials of max. degree 5 evaluated on $[-1, 1]$.
'''
For the derivative of the polynomials we expect a similar looking plot. However, the degree of the polynomials should be each reduced by one.
'''{figure} pictures/legendre_derivatives.png
:width: 80 %
:align: center

Derivative of Legendre-polynomials of max. degree 5 evaluated on $[-1, 1]$.
'''

### Pendulum test


#### Mathematical model

The pendulum is described by the following system of ordinary differential equations:

\[
\begin{aligned}
\dot{x}_1 &= x_2,\\
\dot{x}_2 &= -\frac{g}{L}\sin(x_1),
\end{aligned}
\]

where \(x_1\) represents the angular displacement, \(x_2\) the angular velocity, \(L\) the pendulum length, and \(g\) the gravitational acceleration.

The corresponding nonlinear function is

\[
f(x)=
\begin{pmatrix}
x_2\\
-\frac{g}{L}\sin(x_1)
\end{pmatrix}.
\]

Its Jacobian matrix is

\[
J(x)=
\begin{pmatrix}
0 & 1\\
-\frac{g}{L}\cos(x_1) & 0
\end{pmatrix}.
\]

#### C++ implementation

The class `PendulumAD` inherits from `NonlinearFunctionAutoDiff`. This base class provides the implementation of `evaluate()` and `evaluateDeriv()` using automatic differentiation.

```cpp
#include <iostream>
#include "../../src/nonlinfunc_ad.hpp"

using namespace ASC_ode;

class PendulumAD : public NonlinearFunctionAutoDiff<PendulumAD>
{
    double m_length;
    double m_gravity;

public:
    PendulumAD(double length, double gravity = 9.81)
        : m_length(length), m_gravity(gravity)
    {}

    size_t dimX() const override { return 2; }
    size_t dimF() const override { return 2; }

    template <typename T>
    void T_evaluate(VectorView<T> x, VectorView<T> f) const
    {
        f(0) = x(1);
        f(1) = T(-m_gravity / m_length) * sin(x(0));
    }
};

int main()
{
    // Create pendulum with length 2 and gravity 9.81
    PendulumAD pendulum(2.0, 9.81);

    // Define evaluation point
    Vector<> x(2);
    x(0) = 0.5;
    x(1) = 1.0;

    // Storage for function values and Jacobian
    Vector<> f(2);
    Matrix<> J(2, 2);

    // Evaluate nonlinear function and its Jacobian
    pendulum.evaluate(x, f);
    pendulum.evaluateDeriv(x, J);

    std::cout << "Function values:\n" << f << std::endl;
    std::cout << "Jacobian matrix:\n" << J << std::endl;

    return 0;
}
```

#### Expected results

For the selected parameters

\[
L=2,\qquad g=9.81,\qquad
x=
\begin{pmatrix}
0.5\\
1.0
\end{pmatrix},
\]

the function values are approximately

\[
f(x)=
\begin{pmatrix}
1.0\\
-2.354
\end{pmatrix}.
\]

The expected Jacobian is

\[
J(x)=
\begin{pmatrix}
0 & 1\\
-4.3045 & 0
\end{pmatrix}.
\]

The automatically calculated Jacobian can be compared with this analytical result to verify the correctness of the `AutoDiff` implementation.

#### Conclusion

The pendulum example demonstrates how automatic differentiation can be applied to a nonlinear system of ordinary differential equations. By using the templated function `T_evaluate()`, the same implementation can be evaluated with both ordinary floating-point values and automatic differentiation objects. Consequently, the Jacobian matrix can be calculated without explicitly implementing its analytical derivatives.
