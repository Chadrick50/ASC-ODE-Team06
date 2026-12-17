
# Chapter 17: Implementing time-stepping methods
## Time-Stepper Functions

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

## Demonstrations of Time-steppers and Solvers

## Time-Stepper Convergence Analysis: Mass Spring Example

![image](./pictures/convergence_massspring.png)

The above image is a logarithmic error-convergence diagram, relating the approximation error of the above time-steppers with the time step $\tau$, for a mass-spring system.

```C++
void evaluate(VectorView<double> x, VectorView<double> f) const override {
    f(0) = x(1);
    f(1) = -stiffness / mass * x(0);
}
```

The system state change, in this case, is represented with $f(x) = [x_1, -\frac{k}{m} x_0] = [v, a]$, where $v$ and $a$ represent the attached mass' velocity and acceperation, respectively. The mass-spring ODE itself is a ```NonLinearFunction```. Vector $x$ is the equivalent of $y$ in the above time-steppers.

### Reasoning for the Displayed Relationships

We were asked to explain the convergence behaviour of the explicit and improved Euler methods.

The mass-spring system is defined by the following ODE:

$$d`` = -\frac{k}{m} d$$

Where $d$ is the displacement of the mass. State vector ```y```, input into the mass-spring class as ```x```, contains displacement $d = y_0$ and velocity $d` = y_1$, and as a result the state change vector ```f = y'``` contains velocity $d` = f_0$ and acceleration $d'' = f_1$. From this, we can represent the ODE as follows:

$$f_0 = y_1$$
$$f_1 = -\frac{k}{m} y_0$$
$$f =  Ay,
A = \begin{bmatrix} 0 & 1 \\ -\frac{k}{m} & 0 \end{bmatrix}$$

The exact solution to this ODE can be expressed as such:

$$y_{n+1} = e^{\tau A} y_n$$

We perform a Taylor expansion, sufficient in degree to demonstrate our error convergence:

$$T = y_n + \tau Ay_n + \frac{1}{2} \tau^2 A^2y_n + \frac{1}{6} \tau^3 A^3y_n + \frac{1}{24}\tau^4A^4y_n + ...$$

From here on, we substitute the state change vector equation $f(y) = Ay$ into our time steppers, finding the degree of their errors:

#### Explicit Euler
$$y_{n+1} = y_n + \tau f(y_n) \\
= y_n + \tau Ay_n$$
**$$||T - y_{n+1}|| = \frac{1}{2} \tau^2 A^2y_n + \frac{1}{6} \tau^3 A^3y_n + \frac{1}{24}\tau^4A^4y_n + ...$$**

#### Improved Euler
$$y_{n+1} = y_n + \tau f(y_n + \frac{\tau}{2} f(y_n)) \\
= y_n + \tau A(y_n + \frac{\tau}{2} Ay_n) \\
= y_n + \tau Ay_n + \frac{1}{2}\tau^2A^2y_n$$
**$$||T - y_{n+1}|| = \frac{1}{6} \tau^3 A^3y_n + \frac{1}{24}\tau^4A^4y_n + ...$$**

We can see that the Explicit Euler method generates a 2nd order error convergence, whereas the Improved Euler method generates a 3rd order convergence, inversely related to timestep $\tau$.

#### Implicit Euler
$$y_{n+1} = y_n + f(y_{n+1}) = y_n + Ay_{n+1}$$
$$\therefore y_{n+1} = \frac{y_n}{1-\tau A} \\
= y_n + \tau Ay_n + \tau^2A^2y_n + \tau^3A^3y_n + ...$$

**$$||T - y_{n+1}|| = 0 + 0 + \frac{1}{2}\tau^2A^2y_n + \frac{5}{6}\tau^3A^3y_n + ...$$**

#### Crank-Nicholson Method

$$y_{n+1} = y_n + \tau \frac{1}{2} (f(y_n) + f(y_{n+1})) = y_n + \frac{1}{2}\tau Ay_n + \frac{1}{2}\tau Ay_{n+1}$$

$$(1-\frac{1}{2}\tau A)y_{n+1} = (1+\frac{1}{2}\tau A)y_n$$

$$\therefore y_{n+1} = \frac{1+\frac{1}{2}\tau A}{1-\frac{1}{2}\tau A}y_n \\
= (1+\frac{1}{2}\tau A)y_n(I + \frac{1}{2}\tau A + \frac{1}{4}\tau^2A^2 + \frac{1}{8}\tau^3A^3 + ...)$$

$$y_{n+1} = y_n + \tau Ay_n + \frac{1}{2}\tau^2A^2y_n + \frac{1}{4}\tau^3A^3y_n + \frac{1}{8}\tau^4A^4y_n + ...$$

**$$||T - y_{n+1}|| = 0 + 0 + 0 + \frac{1}{12}\tau^3A^3y_n + \frac{1}{12}\tau^4A^4y_n + ...$$**

With brief employment of the geometric series, we see that the Implicit Euler method has a 2nd degree error convergence, whereas the Crank-Nicholson Method has a 3rd degree error convergence. This is visible on the convergence graph, where those two methods coincide with Explicit and Improved Euler, respectively.

## RC-Circuit Stability Analysis
![image](./pictures/rc_study_set1.png)

![image](./pictures/rc_study_set2.png)

The above images show a simulation of the voltage measured across the capacitor in an RC circuit, using the Explicit Euler, Explicit Euler, and Crank-Nicholson Methods. The bottom simulation uses deliberately small capacitance C. It is immediately noticeable that with a small capacitance, the Explicit Euler Method oscillates around the expected function value, requiring a small time step to accurately simulatie of the circuit.

The Voltage transient of an RC circuit is defined via the following inhomogenous ODE:

$$U_C(t) + RCU'_C(t) = U_0(t)$$
$$U_C(t) = -RCU'_C(t) + U_0(t)$$

$U_0(t)$ Is a driver, its function is, according to the exercise, $U_0(t)=\cos(100\pi t)$. Stability will be decided by the left component of the right hand side, $-RCU'_C(t)$.

Equations (7), (12), and (16), used in deducing the error convergence of our methods, are the stability functions $g(.)$ of said methods:

> Explicit Euler: $g(x) = 1 + \tau \lambda$

> Implicit Euler: $g(x) = \frac{1}{1 - \tau \lambda}$

> Crank-Nicholson: $g(x) = \frac{2 + \tau \lambda}{2 - \tau \lambda}$

Stability is achieved when $|g(x)| \leq 1$. As such, we aim to find time steps where this condition is satisfied. For each method, the following conditions lead to stability:

### Stability Conditions for Simulation Methods:
#### Explicit Euler:

**$$|1 + \tau \lambda| \leq 1$$**

#### Implicit Euler:
$$|\frac{1}{1 - \tau \lambda}| \leq 1$$
**$$|\tau \lambda -1| \geq 1$$**

#### Crank-Nicholson
$$|\frac{2 + \tau \lambda}{2 - \tau \lambda}| \leq 1$$
$$(2 + \tau \lambda)^2 \leq (2 + \tau \lambda)^2$$
$$\tau \lambda \leq 0$$
**$$\lambda \leq 0$$**

The chapter notes discuss that the real part $Re(z)$ must be negative. This is consistent - as time step $\tau$ is always positive real, eigenvalue $\lambda$ dictates this condition.

## Are the Stability Conditions Satisfied at Provided Values of $\tau \lambda$?

The eigenvalue of the voltage ODE is $\lambda = -\frac{1}{RC}$. As such, we can find stability limits for all values of $\tau$ and $RC$.

### 1. $RC = 1 \rightarrow \lambda = -1$
#### Explicit Euler:
$$-1 \leq 1 - \tau \leq 1$$
$$0 \leq \tau \leq 2$$
#### Implicit Euler:
$$|-\tau - 1| \geq 1$$
$$0 \tau \geq 0, \tau \leq -2$$
$$\tau \geq 0$$
#### Crank-Nicholson: 
$\lambda \leq 0$: Satisfied for all $\tau$

### 2. $RC = 0.0001 \rightarrow \lambda = -10000$
#### Explicit Euler:
$$-1 \leq 1 - 10000\tau \leq 1$$
$$0 \leq \tau \leq 0.0002$$
#### Implicit Euler:
$$|-10000\tau - 1| \geq 1$$
$$\tau \geq 0, \tau \leq -0.0002$$
$$\tau \geq 0$$
#### Crank-Nicholson:
$\lambda \leq 0$: Satisfied for all $\tau$

The Implicit Euler and Crank-Nicholson Methods are stable for all timesteps under both circuit conditions. The former is satisfied when the time step, which cannot be negative, is greater or equal to 0, and the latter is satisfied for all $\tau$.

The Explicit Euler method, however, is dependent on the time step. We can see that the stability threshold for $\tau$ is directly proportional to the value of $RC$.

## Newton Solver

This solver iteratively converges towards a local solution of the equation $f(x) = 0$, via the following formula:

$$x_{k+1} = x_k - f'(x_k)^{-1} f(x_k)$$

In a Cartesian context, the right hand side of this formula calculates the x-intercept $x_{k+1}$ of a line with slope $f'(x_k),$ which intersects point $x_k$. It returns the x-coordinate of said intercept. In our situation, the function returns the vector $x$ that solves:

$$f(x) = 0, x \in \mathbb{R}^n$$

The function accepts the following inputs:

- ```func```: A ```NonLinearFunction```, representing the function that is to be solved.

- ```x```: A vector, representing the result of the above equation. This will contain the result after execution.

- ```tol```: Solution error tolerance, indicating the threshold at which the answer is considered sufficiently accurate, and calculation is stopped.

- ```maxsteps```: The maximum number of iteration steps. Should this be exceeded, the solution is considered to not converge, and calculation is stopped.
