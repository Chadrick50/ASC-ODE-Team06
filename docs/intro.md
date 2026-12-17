# Welcome to Team 6 ASC-ODE's documentation!


ASC-ODE is a C++ library for solving ordinary differential equations (ODEs).
The equation is defined by the right hand side function.
ASC-ODE provides various time-steppers which may be used for odes with right hand sides
given by a function object.

A small demo for solving a mass-spring model as first order ODE
$$
\begin{aligned}
y_0^\prime & = y_1 \\
y_1^\prime & = -\frac{k}{m} y_0
\end{aligned}
$$
is here:

```cpp
double tend = 4*std::numbers::pi;
int steps = 100;
double tau = tend/steps;

Vector<> y = { 1, 0 };  // initial conditions
std::shared_ptr<NonlinearFunction> rhs = std::make_shared<MassSpring>(mass, stiffness);
  
ExplicitEuler stepper(rhs);

std::cout << 0.0 << "  " << y(0) << " " << y(1) << std::endl;
for (int i = 0; i < steps; i++)
  {
     stepper.doStep(tau, y);
     std::cout << (i+1) * tau << "  " << y(0) << " " << y(1) << std::endl;
  }
```    

The result of this simulation in phase space is shown here:

```{image} pictures/massspring_phase.png
:width: 50%
:align: center
```

## Forking the original library

We, that is Team 06 (Matthew Lysenko, Eric Ettlinger, Piotr Kluba and Tom Necker), forked the original [ASC-ODE repository](https://github.com/TUWien-ASC/ASC-ODE) from github and added some extensions for more methods, examples, tests and exercises. We will also heavily reference the [lecture notes](https://jschoeberl.github.io/IntroSC/ODEs/ODEs.html) of schöberls lecture, especially part 14 to 21.

## Contents

We supply code and documentation extensions for the following chapters: 

- [Chapter 17](chapter17.md): explicit and implicit Euler, improved Euler, Crank-Nicolson, convergence tests, RC circuit
- [Chapter 18](chapter18.md): automatic differentiation
- [Chapter 19](chapter19.md): explicit and implicit Runge-Kutta methods
- [Chapter 20](chapter20.md): automatic step-size control
- [Chapter 21](chapter21.md): mechanical systems, distance constraints, energy conservation

## Installation

Clone the repository including the submodule `nanoblas`:

```bash
git clone --recurse-submodules https://github.com/Chadrick50/ASC-ODE-Team06.git
cd ASC-ODE-Team06
```

Build the library, demos and tests, and run the tests:

```bash
mkdir build
cd build
cmake ..
make
ctest --output-on-failure
```

### Requirements

- CMake and a C++20 compiler
- Python 3 with `pybind11` (needed to build `nanoblas` and the Python module `mass_spring`)
- for the plots: `numpy`, `matplotlib`
- for the notebooks in `mechsystem/`: `jupyter`, `ipykernel`, `ipywidgets`, `pythreejs`
- for building the documentation locally: Node.js and `mystmd` (`myst start` in `docs/`)

```bash
pip install pybind11 numpy matplotlib jupyter ipykernel ipywidgets pythreejs mystmd
```

## Available time-stepping methods

we provide the following time-stepping methods in our fork:

| Method | Type | Order | File | Chapter |
|---|---|---|---|---|
| `ExplicitEuler` | explicit | 1 | `src/timestepper.hpp` | 17 |
| `ImprovedEuler` | explicit | 2 | `src/timestepper.hpp` | 17 |
| `ImplicitEuler` | implicit | 1 | `src/timestepper.hpp` | 17 |
| `CrankNicolson` | implicit | 2 | `src/timestepper.hpp` | 17 |
| `ExplicitRungeKutta` (e.g. RK4) | explicit | depends on the tableau | `src/explicitRK.hpp` | 19 |
| `ImplicitRungeKutta` (e.g. Gauss-Legendre, Radau IIA) | implicit | $2s$ / $2s-1$ | `src/implicitRK.hpp` | 19 |
| `RadauIIA` (2 stages) | implicit, L-stable | 3 | `src/radauIIA.hpp` | 20 |
| Bogacki-Shampine 3(2) | explicit, embedded | 3 (error estimate of order 2) | `ExplicitRungeKutta` with the tableau from `demos/chapter20_tests/` | 20 |
| `EmbeddedTimeStepper`, `EmbeddedTimeStepperPair`, `SolveODE_Adaptive` | adaptive step size control for a pair of time-steppers | – | `src/adaptive.hpp` | 20 |
| `StoermerVerlet` | explicit, symplectic | 2 | `src/verlet.hpp` | 21 |
| `SolveODE_Newmark`, `SolveODE_Alpha` | implicit, for $M\ddot x = F(x)$ | 2 | `mechsystem/Newmark.hpp` | 21 |

For adaptive step size control, two time-steppers are combined by `EmbeddedTimeStepperPair`, and `SolveODE_Adaptive` chooses the step size from the difference of their results (see Chapter 20). The Oregonator is solved with Bogacki-Shampine 3(2) (explicit) and with the pair implicit Euler / `RadauIIA` (implicit).

   
