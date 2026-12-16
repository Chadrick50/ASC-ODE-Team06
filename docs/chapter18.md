# Automatic Differentiation

Chapter 18 introduces differentiation to the class of nonlinear functions. Two different methods are implemented: numerical differentiation using the central difference quotient and automatic differentiation. Differentiation is particularly useful for methods that require the Jacobian matrix, such as Newton's method, which can in turn be used in implicit ODE solvers.

## Numerical Differentiation

The derivative at a point $x$ can be approximated using the central difference quotient. It combines the two-sided difference quotient in each coordinate direction. For each partial derivative, the approximation is given by:

$$
\frac{\partial f}{\partial x_i}(x)
\approx
\frac{f(x+\varepsilon e_i)-f(x-\varepsilon e_i)}{2\varepsilon}.
$$

The vectors $e_i$ represent the $i$-th unit vector of the vector space basis, and $\varepsilon$ represents the chosen step size. Due to the symmetry of this formula, the approximation error is of order $O(\varepsilon^2)$.

It is important to note that the value of $\varepsilon$ has to be chosen carefully. Smaller values can increase the accuracy of the approximation, but can also cause numerical issues due to cancellation.

The implementation is provided in `src/nonlinfunc_ad.hpp`.

## Automatic Differentiation

Automatic differentiation uses the basic rules of calculus to calculate the derivatives of combinations of functions at a point $x$. This means that the differentiation rules for elementary operations are implemented. This is particularly useful for functions of our `NonlinearFunction` class, as exactly the same operators are used to construct these functions. They can therefore be differentiated using automatic differentiation. The main disadvantage of this method is that access to the implementation of the functions is necessary.

For the implementation, the function values and the values of their derivatives at a point $x$ are stored together in a vector. For a detailed description of the implementation, see the [lecture notebook](https://jschoeberl.github.io/IntroSC/ODEs/implementation_ad.html).

## Exercises

### Additional Operators

To fully support the differentiation of functions of the `NonlinearFunction` class, three additional elementary operators were implemented in `AutoDiff`:

* **Subtraction of two functions:**

$$
\frac{\partial (f-g)}{\partial x_i}(x)
=
\frac{\partial f}{\partial x_i}(x)
-
\frac{\partial g}{\partial x_i}(x)
$$

* **Quotient of two functions**, for $g(x)\neq 0$:

$$
\frac{\partial}{\partial x_i}
\left(\frac{f}{g}\right)(x)
=
\frac{
\frac{\partial f}{\partial x_i}(x)g(x)
-
f(x)\frac{\partial g}{\partial x_i}(x)
}{
g(x)^2
}
$$

* **Additive inverse of a function:**

$$
\frac{\partial (-f)}{\partial x_i}(x)
=
-\frac{\partial f}{\partial x_i}(x)
$$

### Additional Elementary Functions

To increase the range of applications, additional elementary functions were implemented. Following the implementation of the `sin` function and its derivative, `cos`, `exp`, and `log` were also added to `autodiff.hpp`.

A small test is conducted using the function

$$
f(x,y)=\cos(x)\sin(y)
$$

at the point $(x,y)=(1,2)$:

| Function | Analytic expression | Expected value | Value provided by `autodiff.hpp` |
|---|---|---|---|
| $f(x,y)$ | $\cos(x)\sin(y)$ | $0.4913$ | $0.4913$ |
| $\nabla f(x,y)$ | $(-\sin(x)\sin(y),\cos(x)\cos(y))^{\mathrm T}$ | $(-0.7651,0.2248)^{\mathrm T}$ | $(-0.7651,0.2248)^{\mathrm T}$ |

### Test on Legendre Polynomials

Another interesting test case for the `NonlinearFunction` and `AutoDiff` classes is provided by the Legendre polynomials. They are defined recursively as follows:

$$
\begin{aligned}
P_0(x) &= 1,\\
P_1(x) &= x,\\
P_n(x) &= \frac{2n-1}{n}xP_{n-1}(x)
-\frac{n-1}{n}P_{n-2}(x),
\qquad n\geq 2.
\end{aligned}
$$

We test the classes for polynomials up to degree 5 in the interval $x\in[-1,1]$. For this test, the Legendre polynomials are initialized using the `AutoDiff` class. They are then evaluated over the interval $x\in[-1,1]$ using a step size of $10^{-9}$. The derivatives are calculated using automatic differentiation, and both the function values and their derivatives are stored in a `.csv` file in `demos/legendre_test/`.

Afterwards, a Python script using `matplotlib.pyplot` creates plots of the Legendre polynomials and their derivatives.

The values of the Legendre polynomials themselves can be seen in the following plot:

![Legendre polynomials of maximum degree 5 evaluated on [-1, 1]](pictures/legendre_polynomials.png)

*Figure 1: Legendre polynomials of maximum degree 5 evaluated on $[-1,1]$.*

For the derivatives of the polynomials, we expect a similar-looking plot. However, the degree of each polynomial should be reduced by one.

![Derivatives of Legendre polynomials of maximum degree 5 evaluated on [-1, 1]](pictures/legendre_derivatives.png)

*Figure 2: Derivatives of Legendre polynomials of maximum degree 5 evaluated on $[-1,1]$.*

### Pendulum Test

#### Mathematical Model

The pendulum is described by the following system of ordinary differential equations:

$$
\begin{aligned}
\dot{x}_1 &= x_2,\\
\dot{x}_2 &= -\frac{g}{L}\sin(x_1),
\end{aligned}
$$

where $x_1$ represents the angular displacement, $x_2$ the angular velocity, $L$ the pendulum length, and $g$ the gravitational acceleration.

The corresponding nonlinear function is

$$
f(x)=
\begin{pmatrix}
x_2\\
-\frac{g}{L}\sin(x_1)
\end{pmatrix}.
$$

Its Jacobian matrix is

$$
J(x)=
\begin{pmatrix}
0 & 1\\
-\frac{g}{L}\cos(x_1) & 0
\end{pmatrix}.
$$

#### C++ Implementation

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

#### Expected Results

For the selected parameters

$$
L=2,\qquad g=9.81,\qquad
x=
\begin{pmatrix}
0.5\\
1.0
\end{pmatrix},
$$

the function values are approximately

$$
f(x)=
\begin{pmatrix}
1.0\\
-2.354
\end{pmatrix}.
$$

The expected Jacobian is

$$
J(x)=
\begin{pmatrix}
0 & 1\\
-4.3045 & 0
\end{pmatrix}.
$$

The automatically calculated Jacobian can be compared with this analytical result to verify the correctness of the `AutoDiff` implementation.

#### Conclusion

The pendulum example demonstrates how automatic differentiation can be applied to a nonlinear system of ordinary differential equations. By using the templated function `T_evaluate()`, the same implementation can be evaluated with both ordinary floating-point values and automatic differentiation objects. Consequently, the Jacobian matrix can be calculated without explicitly implementing its analytical derivatives.