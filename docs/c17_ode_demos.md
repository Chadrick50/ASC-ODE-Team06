# Demonstrations of Time-steppers and Solvers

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