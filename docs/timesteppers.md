
# Time-Stepper Functions

We are presented with a system, and are tasked with generating a discreet simulation of said system, with a certain time resolution $\tau = t_{k+1} - t_k$. Our system can be expressed via an array of points $y_1 ... y_n \in \mathbb{R}^n$, representing the list of n-dimensional simulated system values at time steps 1 to n.

Our goal is then to "step time forward"; to evolve said system by acquiring some "next point" $y_{n+1}$, representing the next simulated value of the system, using our list. To this end, we have developed the following time-stepping classes, which consume a system state and use various approximation methods to calculate the next point.

Each class implements a function ```doStep()```, which evolves a vector $y$, updating the system state.

In the following text, the following values will be used:

 - $y_{n+1}$: The next system state, at time $(n+1) \tau$
 - $y_n$: The current system state, at time $n \tau$
 - $f(y_k):$ The derivative of the system, calculated at point $y_k, k \in \{ 1 ... n+1 \})$

## Available Time-Stepping Methods
### 1: Explicit Euler Method

This class implements the following function:

$$y_{n+1} = y_n + \tau f(y_n)$$

The next system state is approximated using the current state $y_n$, and derivative at current state $f(y_n)$.

```C++
void doStep(double tau, VectorView<double> y) override
{
    this->m_rhs->evaluate(y, m_vecf);
    y += tau * m_vecf;
}
```

In this code, ```y``` represents $y_n$. ```doStep()``` calculates $f(y)$ using a call to ```evaluate()```, a ```NonLinearFunction``` class function which performs a custom evaluation of the state change vector for any given system. In the following line, ```y``` is updated via the formula listed above.

### 2: Improved Euler Method

This class implements the following function:

$$y_{n+1} = y_n + \tau f(\tilde{y})$$
$$\tilde{y} = y_n + \frac{\tau}{2} f(y_n)$$

The state update process is split into two steps:
1. Use Explicit Euler method to approximate $\tilde{y}$, the midpoint between $y_n$ and $y_{n+1}$.
2. Use the derivative at $\tilde{y}$ to approximate $y_{n+1}$.
By using the derivative at a point ahead of $y_n$, the Improved Euler method responds faster to large changes in slope, at the cost of doubling the calculation time.

```C++
void doStep(double tau, VectorView<double> y) override
{
    this->m_rhs->evaluate(y, m_vecf);
    Vector<> y_tilde = tau/2 *m_vecf + y;
    this->m_rhs->evaluate(y_tilde, m_vecf_tilde);
    y += tau * m_vecf_tilde;
}
```

The cost of this approach is apparent. ```doStep()``` performs two Euler evaluations, first to calculate ```y_tilde```, then to update ```y```.

#### TODO: RESULT COMPARISON

### 3: Implicit Euler

In prior methods, we discussed finding a point $y_{n+1}$ using a point $y_n$. In the Implicit Euler method, we will increase accuracy by using the derivative at point $y_{n+1}$, rather than $y_n$.

$$y_{n+1} = y_n + \tau f(y_{n+1})$$

Rearranging the formula, this can be reframed as a homogenous ODE of $y$, where $y$ represents the state at $y_{n+1}$ and $y_{old}$ represents the state at $y_n$.

$$y - \tau f(y) + y_{old} = 0$$

By employing our Newton Solver, we aim to solve this ODE for $y$.

```C++
ImplicitEuler(std::shared_ptr<NonlinearFunction> rhs) 
: TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)) 
{
    m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
    auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
    m_equ = ynew - m_yold - m_tau * m_rhs;
}

void doStep(double tau, VectorView<double> y) override
{
    m_yold->set(y);
    m_tau->set(tau);
    NewtonSolver(m_equ, y);
}
```
```m_equ``` is of type ```NonLinearFunction```, and overloaded operators for function operations are used to instantiate it as an ODE. The state vector ```y``` and timestep ```tau``` are then loaded into said ODE, which is solved via a call to our Newton Solver.

### 4: Crank-Nicholson Method

This Class implements the following formula:

$$y = y_{old} + \tau \frac{1}{2} (f(y_{old}) + f(y))$$

Rather than solely using the derivative at either points $y_{old}$, $y$, or their corresponding midpoint, the Crank-Nicholson method uses the average of the derivatives at $y_{old}$ and $y$. As $y$ is unknown, this is once again formulated as an ODE and solved via the Newton Solver.

```C++
CrankNicolson(std::shared_ptr<NonlinearFunction> rhs) 
: TimeStepper(rhs), m_tau(std::make_shared<Parameter>(0.0)), m_vecf(rhs->dimX()) 
{
    m_yold = std::make_shared<ConstantFunction>(rhs->dimX());
    m_rhs_old = std::make_shared<ConstantFunction>(rhs->dimX());
    auto ynew = std::make_shared<IdentityFunction>(rhs->dimX());
    m_equ = ynew - m_yold - m_tau * (m_rhs_old + m_rhs);
}

void doStep(double tau, VectorView<double> y) override
{
    m_yold->set(y);
    this->m_rhs->evaluate(y, m_vecf);
    m_rhs_old->set(m_vecf);
    m_tau->set(tau / 2);
    NewtonSolver(m_equ, y);
}
```

$f(y)$ is evalulated. Following this, the function is implemented in a similar manner to the prior Implicit Euler method. ```m_equ``` is set up as an ODE of ```ynew```, and evaluated with the Newton Solver.

## Time-Stepping Convergence: Mass Spring Example

![image](./pictures/convergence_massspring.png)

The above image is a logarithmic error-convergence diagram, relating the approximation error of the above time-steppers with the time step $\tau$, for a mass-spring system.

```C++
void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0) = x(1);
    f(1) = -stiffness / mass * x(0);
}
```

The system state is represented with $f(x) = $