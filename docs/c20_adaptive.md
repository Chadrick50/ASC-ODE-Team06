
# Adaptive Step Size Control Methods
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

![image](./pictures/arenstorf_orbit.png)
![image](./pictures/arenstorf_timestep.png)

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