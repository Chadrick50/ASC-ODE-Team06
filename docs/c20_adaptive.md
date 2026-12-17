
# Chapter 20: Adaptive Step Size Control Methods
An ODE solver with automatic step size control is implemented in ```adaptive.hpp```. The file contains three classes, described below:

## EmbeddedTimeStepper
A TimeStepper template. Contains two pure virtual functions:

```C++
virtual double doStepWithError(double tau, VectorView<double> y) = 0
```
Inherits TimeStepper. Accepts a time step $\tau$ and state vector $y$, performing a single step by $\tau$. Intended to be used to calculate the error between two time stepping methods. Must be implemented by caller to return the error between two time stepping methods..

```C++
virtual int order() const = 0;
```
Returns the order of the method used for error estimation. Must be implemented by caller.

## EmbeddedTimeStepperPair
A class that enables combination of two time stepping methods of order ```m_order```, calculating the error between them by defining ```doStepWithError()```.  **This class defines the following functions:**

```C++
int order() const override
```
Returns ```m_order```, the order of either time stepping method, initialized in the constructor.

```C++
double doStepWithError(double tau, VectorView<double> y) override
```
Performs the error calculation task outlined above.
- Performs one step with each time stepper.
- Calculates and returns the Euclidean norm of the error of the  resuling state vectors ```m_y1```, ```m_y2```; $\epsilon = ||m\_y1 - m\_y2||$

```C++
void doStep(double tau, VectorView<double> y) override
```
Inherited from ```TimeStepper```. Evolves the two system states by one time step $\tau$ and calculates the resulting error. In this case, calls ```doStepWithError()```.

## SolveODE_Adaptive
```C++
void SolveODE_Adaptive(
        EmbeddedTimeStepper& stepper,
        double tend,
        double tau,
        double tol,
        VectorView<double> y,
        std::function<void(double, VectorView<double>)> callback = nullptr)
```
A function. Solves a given ODE by adaptively distributing time steps, accounting for function roughness by estimating step error. Algorithmically, its process can be described as such:
1. Acquire the degree of the Time Stepper method ```p```.
2. While time ```t``` is within set limits:
    1. Perform a step of ```tau``` and extract the error (performed with ```doStepWithError()```)
    2. If the error is lower than tolerance ```tol```, accept the current state vector ```y``` and scale the next time step by the factor $f$.
    3. If the error is higher than tolerance ```tol```,  reject the current state vector, restore the previous state vector and scale the current time step by factor $f$.

The scaling factor $f$ is determined by the formula $f = (\frac{0.5 \tau tol}{error})^\frac{1}{p}$. Scaling of $\tau$ is achieved by clamping this scaling factor. If the error is larger than the tolerance, the factor is clamped lower than 1.0, and $\tau$ is prevented from growing:
```C++
if (error <= tau * tol) {
    ...
    factor = std::clamp(factor, min_factor, max_factor);
    ...
} else {
    ...
    factor = std::clamp(factor, min_factor, 1.0);
    ...
}
```
In effect, this function finds areas of the ODE solution that are coarse, and adjusts $\tau$ until it is sufficiently small to represent the coarse region with sufficient accuracy.

# Arenstorf Orbit

```{figure} pictures/arenstorf_orbit.png
:width: 100%
:align: center
```
```{figure} pictures/arenstorf_timestep.png
:width: 100%
:align: center
```


The top image shows one of the solutions to a three-body problem, consisting of a light orbiting probe, the Earth, and the Moon. It is an Arenstorf orbit: a periodic orbit that repeatedly approaches both celestial bodies at a set distance. In this case, the light object conducts a low orbital pass of the Moon, followed by three high-eccentricity orbits of the Earth. Since the reference frame rotates such that the two celestial bodies appear stationary, the Arenstorf orbit does not visually resemble a conical section, but rather acquires this lobed shape.

As the sattelite experiences higher acceleration at specific points in its orbit, the resulting time step must be finer in order to account for rapid changes in the probe's position. The three peaks in the Step Size graph correspond to each of the three lobes of the satellite's orbit, excluding its lunar encounter.

There are points, for example at $t = 2.5$ and $t = 12.5$, where the probe's acceleration relative to the Earth is at its lowest. This is because, as the probe gains altitude, its angular velocity component matches that of the rotating reference frame, leaving only a radial velocity component. As such, we see two peaks for each of the three lobes in the graph, where $\tau$ is largest.

At the beginning and end of the probe's trajectory on the graph, time step $\tau$ is at it's smallest. This is because these points in time correspond to the periapsis of the probe's lunar encounter. At that point, it is at its lowest altitude above the Moon's surface, and experiences the largest acceleration in its orbit, requiring a small $\tau$ to account for its rapid trajectory change.

The classical RK4 method must have a spatial resolution of 1km, with a constant $\tau$. Since Earth-Moon distance is normalized to 1, we need an accuracy of:

$$\epsilon = \frac{1}{384000}$$

The positional error of our equation $x(t)$ at $t = 0, t = T$ can be defined as follows:

$$Err = \begin{bmatrix}x_1(T) \\ x_2(T)\end{bmatrix} - \begin{bmatrix}0.994 \\ 0\end{bmatrix}$$ 

Normalizing this error and converting back to kilometers, we get:

$$||Err|| = 384000 \sqrt{(x_1(T) - 0.994)^2 + x_2(T)^2}$$

Since the classic Runge-Kutta does not have adaptive time spacing, our time step $\tau = \frac{T}{N}$, where $N$ represents the number of timesteps in our simulation. At a specific number $N$, we aim to achieve an error $||Err|| \leq 1$.

# Oregonator Exercise — Adaptive Solution of a Stiff ODE System

## Objective

The objective is to solve the Oregonator model, a simplified model of the Belousov–Zhabotinsky chemical reaction, over the interval $t\in[0,300]$ using two adaptive time-stepping approaches:

1. The explicit Bogacki–Shampine embedded Runge–Kutta pair of orders 3 and 2.
2. An implicit pair consisting of implicit Euler and the two-stage Radau IIA method.

The comparison demonstrates the effect of stiffness on explicit methods and the advantages of an appropriate implicit method.

## Oregonator model

The five state variables represent the concentrations of the following chemical species:

- $c_1$: $\mathrm{BrO_3^-}$
- $c_2$: $\mathrm{Br^-}$
- $c_3$: $\mathrm{HBrO_2}$
- $c_4$: $\mathrm{HOBr}$
- $c_5$: $\mathrm{Ce^{4+}}$

The differential equations are

$$
\begin{aligned}
c_1' &= -k_1c_1c_2-k_3c_1c_3+k_4c_3^2,\\
c_2' &= -k_1c_1c_2-k_2c_2c_3+k_5c_5,\\
c_3' &= k_1c_1c_2-k_2c_2c_3+k_3c_1c_3-2k_4c_3^2,\\
c_4' &= k_1c_1c_2+2k_2c_2c_3+k_4c_3^2,\\
c_5' &= k_3c_1c_3-k_5c_5.
\end{aligned}
$$

The rate constants are

$$
\begin{aligned}
k_1 &= 1.34, & k_2 &= 1.6\cdot10^9,\\
k_3 &= 8.0\cdot10^3, & k_4 &= 4.0\cdot10^7,\\
k_5 &= 1.0.
\end{aligned}
$$

The initial conditions are

$$
\begin{aligned}
c_1(0)&=0.05, & c_2(0)&=10^{-4}, & c_3(0)&=10^{-10},\\
c_4(0)&=0.1, & c_5(0)&=10^{-4}.
\end{aligned}
$$

The model exhibits oscillatory behaviour. Its concentrations have very different magnitudes, and some components change rapidly over short time intervals.

## Stiffness

The Oregonator is a stiff system. Its equations contain rate constants with widely differing magnitudes, particularly $k_2=1.6\cdot10^9$ and $k_4=4.0\cdot10^7$. The Jacobian consequently has eigenvalues associated with widely separated time scales; the exercise description notes eigenvalues reaching approximately $-4\cdot10^5$.

For an explicit method, stability can force very small time steps even when the solution changes relatively slowly. An implicit method with suitable stability properties can often use much larger steps.

## Adaptive error control

Both simulations use the same absolute and relative tolerances:

$$
atol=10^{-12}, \qquad rtol=10^{-6}.
$$

Since the five concentrations have very different magnitudes, the error is scaled componentwise. For two approximations $y_1$ and $y_2$, the scaled error measure is

$$
E =
\left[
\frac{1}{d}\sum_{i=1}^{d}
\left(
\frac{y_{2,i}-y_{1,i}}
{atol+rtol\,|y_i|}
\right)^2
\right]^{1/2},
$$

where $d=5$ and $y_i$ is the reference state used for scaling in the implementation. A step is accepted when

$$
E\leq 1.
$$

The adaptive controller changes the next step size based on the estimated error.

## Explicit method: Bogacki–Shampine 3(2)

The explicit simulation uses the Bogacki–Shampine embedded Runge–Kutta pair. It provides two approximations from the same stages:

- a third-order approximation;
- a second-order approximation.

Their difference estimates the local error and controls the step size. The higher-order approximation advances the solution.

The explicit solver is straightforward to evaluate, but its stability restriction is severe for the stiff Oregonator system. Consequently, it requires a very large number of accepted steps.

## Implicit method: implicit Euler and Radau IIA

The implicit simulation uses an embedded pair consisting of:

- implicit Euler, an order-one method;
- the two-stage Radau IIA method, an order-three method.

Both approximations are computed over the same time interval. Their difference estimates the error, and the Radau IIA result advances the solution.

### Radau IIA method

The two-stage Radau IIA method has coefficient matrix $A$, weights $b$, and nodes $c$:

$$
A =
\begin{pmatrix}
5/12 & -1/12\\
3/4 & 1/4
\end{pmatrix},
\qquad
b =
\begin{pmatrix}
3/4\\
1/4
\end{pmatrix},
\qquad
c =
\begin{pmatrix}
1/3\\
1
\end{pmatrix}.
$$

For a step of length $h$, the two stage derivatives $K_1$ and $K_2$ satisfy

$$
\begin{aligned}
K_1 &= f\left(y_n+h\left(\frac{5}{12}K_1-\frac{1}{12}K_2\right)\right),\\
K_2 &= f\left(y_n+h\left(\frac{3}{4}K_1+\frac{1}{4}K_2\right)\right).
\end{aligned}
$$

These coupled nonlinear equations are solved using Newton's method. The new solution is

$$
y_{n+1}=y_n+h\left(\frac34K_1+\frac14K_2\right).
$$

Radau IIA is L-stable and is therefore suitable for stiff differential equations. Each implicit step is more expensive than an explicit step because it requires nonlinear solves and Jacobian evaluations. However, the method can take far fewer steps on a stiff problem.

## Numerical results

Both methods were run over $t\in[0,300]$, with $atol=10^{-12}$ and $rtol=10^{-6}$.

### Computational performance

| Quantity | Explicit Bogacki–Shampine 3(2) | Implicit Euler + Radau IIA |
|:--|--:|--:|
| Accepted steps | 12,640,435 | 63,482 |
| Measured runtime | 25.2146 s | 0.220846 s |

The ratio of accepted steps is

$$
\frac{12\,640\,435}{63\,482}\approx199.1.
$$

The implicit solver therefore uses approximately 199 times fewer accepted steps.

The measured runtime ratio is

$$
\frac{25.2146}{0.220846}\approx114.2.
$$

For these runs, the implicit implementation is approximately 114 times faster. Runtime depends on the machine, compiler, build configuration, and system load. The step-count comparison is a more direct indication of the difference in work required by the adaptive methods.

### Final concentrations

The following table gives the concentrations at the final time $T=300$. Scientific notation is written as ordinary text to keep the table compatible with GitHub Markdown rendering.

| Concentration | Explicit method | Implicit method |
|:--|--:|--:|
| `c1(300)` | 0.0468065 | 0.0468065 |
| `c2(300)` | 7.32558e-5 | 7.32535e-5 |
| `c3(300)` | 3.82911e-11 | 3.93261e-11 |
| `c4(300)` | 0.10645 | 0.10645 |
| `c5(300)` | 1.4788e-8 | 1.4788e-8 |

The final values agree closely. The absolute difference in $c_3$ is approximately $1.04\cdot10^{-12}$. Since this concentration is itself very small, relative differences should be interpreted together with absolute differences and the chosen error scaling.

## Comparison of concentration plots

The two solutions were plotted together for all five concentrations. A logarithmic vertical axis was used because the concentrations span several orders of magnitude.

```{figure} pictures/oregonator_comparison.png
:width: 100%
:align: center
```

The plot shows that both methods reproduce the characteristic behaviour over the full integration interval:

- $c_1$ decreases gradually, with changes associated with the reaction cycle.
- $c_2$ exhibits repeated rapid rises followed by decay.
- $c_3$ has sharp peaks separated by very small concentration values.
- $c_4$ increases over the simulated interval.
- $c_5$ exhibits repeated peaks followed by rapid decay.

The explicit and implicit curves nearly overlap. Small differences are most visible near sharp transitions and peaks, where the adaptive methods use different time-step sequences. Agreement across the full interval complements the close agreement of the final concentrations.

The explicit CSV contains more than 12 million accepted solution points. For plotting, the explicit data were downsampled by selecting every 1000th row, while all rows of the much smaller implicit output were retained. This reduces plotting memory and rendering time. Downsampling is only used for visualization; it does not change either numerical simulation.

## Discussion

The results demonstrate the effect of stiffness on adaptive time integration. The explicit Bogacki–Shampine method requires more than 12.6 million accepted steps to integrate the system over the chosen interval. The implicit Euler–Radau IIA pair requires only about 63,500 accepted steps.

Although each implicit step involves solving nonlinear equations with Newton's method, the reduction in the number of steps more than compensates for this additional cost in the present implementation. The measured runtime decreases from approximately 25.21 seconds to 0.22 seconds.

The two methods produce very similar final concentrations and nearly overlapping concentration curves. This indicates that the performance improvement is not simply due to the implicit solver producing a visibly different trajectory. Instead, the implicit method handles the stability constraints associated with the stiff system much more efficiently.

The comparison illustrates why implicit, L-stable methods such as Radau IIA are often preferred for stiff ordinary differential equations, whereas explicit Runge–Kutta methods are often more effective for non-stiff problems.

## Reproducing the simulations

The tests are located in `demos/chapter20_tests/`:

- `oregonator_test.cpp`: explicit Bogacki–Shampine simulation;
- `oregonator_implicit_test.cpp`: implicit Euler–Radau IIA simulation;
- `oregonator_adaptive.csv`: explicit solution output;
- `oregonator_implicit.csv`: implicit solution output;
- `plot_oregonator_comparison.py`: script used to generate the comparison plot.

The Radau IIA implementation is in `src/radauIIA.hpp`.

From the project root, build both targets with:

```bash
cmake --build build --target oregonator_test oregonator_implicit_test -j$(nproc)
```

Run the explicit and implicit tests with:

```bash
./build/oregonator_test
./build/oregonator_implicit_test
```

Generate the comparison plot with:

```bash
python3 demos/chapter20_tests/plot_oregonator_comparison.py
```

The large CSV output files are generated simulation data and should generally be kept out of version control. They can be excluded using `.gitignore`.

## Conclusion

The Oregonator system was successfully integrated with both explicit and implicit adaptive methods. Both methods produced closely agreeing solutions and reproduced the characteristic oscillations of the model.

The explicit Bogacki–Shampine method required 12,640,435 accepted steps and approximately 25.21 seconds. The implicit Euler–Radau IIA pair required 63,482 accepted steps and approximately 0.22 seconds. The implicit method therefore used about 199 times fewer accepted steps and was about 114 times faster in the measured runs.

These results demonstrate the substantial computational advantage that an appropriate implicit method can provide for stiff ODE systems.
