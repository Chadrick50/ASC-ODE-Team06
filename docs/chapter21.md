# Chapter 21: Mechanical systems

This chapter gives an introduction on how to simulate mecahnical systems of the form $M \ddot x=F(x)$. This can be i.e. mass-spring systems or pendulums. The theoretic groundwork is described in the [lecture notes](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html), the Newmark and generalized $\alpha$-methods are derived as well as how to adjust to model systems with constraints. 

Similar to chapter 19, we were provided with some substantial code as basis. For this, the branch `Newmark` was merged from the upstream ASC-ODE repository. It provides code for mass-spring systems and the Newmark method.
Code and tests for systems with distance constraints using Lagrange multipliers is provided by us.

## general setup

### Code from the `Newmark` branch

All files are located in the directory `mechsystem/`, we used the following: 

| File | Content |
|---|---|
| `mass_spring.hpp` | data structures `Mass`, `Fix`, `Connector`, `Spring`, `MassSpringSystem<D>`, and `MSS_Function<D>` evaluating the right-hand side |
| `Newmark.hpp` | `SolveODE_Newmark`, `SolveODE_Alpha` for $M \ddot x = F(x)$ |
| `mass_spring.cpp` | small C++ test of a mass-spring system |
| `bind_mass_spring.cpp` | Python bindings (pybind11), module `mass_spring` |
| `test_mass_spring.py` | Python test of the bindings |
| `mass_spring.ipynb` | Jupyter notebook with a 3D visualization (`pythreejs`) |

### Additions by us

- `DistanceConstraint` and `MassSpringSystem::addDistanceConstraint` in `mass_spring.hpp`: a rigid connection of fixed length $\ell$ between two masses, or between a mass and a fix.
- `SimulateMSS(mss, tend, steps, rhoinf, callback)` in `mass_spring.hpp`: simulate a system using the generalized $\alpha$-method with Lagrange multipliers for the state.
- `mechsystem/pendulum_constraint.cpp` and `mechsystem/plot_pendulum_constraint.py`: compare a pendulum hanging on a spring with a one hanging on a distance constrained rod.
- `tests/testConstraint.cpp`: provide tests for dinstance constraints.
- `MSS_Function` was extended such that the state also contains one Lagrange multiplier per constraint, see distance constraints below.
- exact derivative `MSS_Function::evaluateDeriv`, the numerical one is kept as `evaluateDerivNumeric`.
- Python bindings for `DistanceConstraint` and for masses with initial velocity in `bind_mass_spring.cpp`.
- `mechsystem/mss_view.py` and `mechsystem/experiments.ipynb`: visualization and experiments.
- an additional stopping criterion for `NewtonSolver` in `src/Newton.hpp`.
- `src/verlet.hpp`: the time-stepper `StoermerVerlet`, and `SecondOrderAsFirstOrder`, which turns $q'' = a(q)$ into a first order system.
- `SimulateMSS_Verlet` in `mass_spring.hpp`: Störmer-Verlet for mass-spring systems without constraints.
- `demos/pendulum_energy.cpp`, `mechsystem/chain_verlet.cpp`, `mechsystem/pendulum_dae.cpp` and the corresponding plot scripts for the exercises on energy and constraints.

### Notes on the build

- The C++ test in `mechsystem/` was originally also called `test_mass_spring`, which clashes with our earlier demo `demos/test_mass_spring.cpp`. Thus we renamed the target in `mechsystem/CMakeLists.txt` to `test_mechsystem`.
- The Python module needs `pybind11`, the notebook additionally needs `jupyter`, `ipywidgets` and `pythreejs`, to install run:

```bash
pip install pybind11 jupyter ipykernel ipywidgets pythreejs
```

## Exercises

### Newmark branch merge

We merged the branch `Newmark` from the upstream repository via:

```bash
git fetch upstream --no-recurse-submodules
git merge upstream/Newmark
```

We only resolved the clash of the build target described above.

### Run the mechsystem examples

All examples in the `mechsystem` directory are built together with the rest of the library:

```bash
cd build
cmake ..
make
```

**C++ test** The program sets up a fix at the origin and two masses at $(1,0)$ and $(2,0)$, connected by two horizontal springs, with gravity pointing in negative $y$-direction:

```bash
./mechsystem/test_mechsystem
```

At the beginning both masses fall freely: at $t = 0.1$ we get $y = -0.04905$ for both masses, which equals $-\tfrac12 g t^2$ with $g = 9.81$. The horizontal springs exert no vertical force at the beginning, only later they are stretched and the $x$-coordinates start to change.

**Python test** The script `test_mass_spring.py` builds a similiar system in 3D via the Python bindings and simulates it. It needs to be run from the `mechsystem` directory, since it looks for the module in `../build/mechsystem`:

```bash
cd mechsystem
python3 test_mass_spring.py
```

**Notebook** `mass_spring.ipynb` visualizes the system in 3D. It can be opened in VS Code, using the Python environment in which the packages above are installed. The last cell animates the system in a long loop and can be stopped with the *Interrupt* button.

### Distance constraints

Instead of a spring, two points can alternatively be connected by a rigid rod of length $\ell$. This is described by the constraint

$$
c(x) = |x_A - x_B|^2 - \ell^2 = 0 .
$$

With one Lagrange multiplier $\lambda_k$ per constraint and the Lagrangian $L(x, \lambda) = -U(x) + \langle \lambda, c(x) \rangle$, the equations of motion become

$$
M \ddot x = F(x) + \sum_k \lambda_k \nabla c_k(x), \qquad 0 = c_k(x) .
$$

As a pyhsical interpretation, one may look at $\lambda_k$ as the force acting in the rod (up to a factor $-2\ell$).

A more detailed derivation is given in [lecture notes](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html#systems-with-constraints).

**Implementation** 
The state vector is extended by the multipliers and has length $D \cdot \#\text{masses} + \#\text{constraints}$. The mass matrix is block-diagonal with $M$ for the positions and $0$ for the multipliers. As suggested in the lecture notes, this is realized by a projector onto the first $D \cdot \#\text{masses}$ components (code in `SimulateMSS`):

```cpp
auto mass = std::make_shared<Projector> (dim, 0, D*mss.masses().size());
```

`MSS_Function` evaluates the forces of the springs and gravity plus $\sum_k \lambda_k \nabla c_k(x)$ for the position components, and $c_k(x)$ for the multiplier components. The Lagrange multipliers are initialized with $0$. Since the multiplier rows have mass $0$, the generalized-$\alpha$ method solves $(1-\alpha_f)\,c(x_{n+1}) + \alpha_f\, c(x_n) = 0$ in every step, so the constraint stays satisfied if it holds initially. The derivative of `MSS_Function` now includes the multipliers, see the next exercise. Without constraints the state has the same size as before, so the original notebook still works.

**Testing** 
We simulate a pendulum: a fix at the origin and a mass $m = 1$ at $(1, 0)$, connected by a distance constrained rod with $\ell = 1$, and gravity $g = 9.81$ in negative $y$-direction. In `tests/testConstraint.cpp` we check that the length stays $1$ up to $10^{-6}$ during the simulation, and that without constraints the state still has dimension $D \cdot \#\text{masses}$.

```bash
./tests "[constraint]"
```

**Results** 
For comparison, `pendulum_constraint` simulates the same pendulum once with a stiff spring ($k = 1000$) and once with the distance constraint, for $t \in [0, 5]$ with $500$ steps:

```bash
cd build/mechsystem
./pendulum_constraint
python3 ../../mechsystem/plot_pendulum_constraint.py
```

```{figure} pictures/pendulum_constraint.png
:width: 100%
:align: center

Left: deviation of the length from $\ell = 1$. Right: force in the spring and in the rod.
```

| | spring ($k = 1000$) | distance constraint |
|---|---|---|
| $\max_t \lvert \ell(t) - 1 \rvert$ | $2,94 \cdot 10^{-2}$ | $3,4 \cdot 10^{-11}$ |
| maximal rod force | $29,41$ | $29,42$ |

**Discussion**
- With the distance constraint the length stays at $1$ up to rounding errors ($\sim 10^{-16}$) most of the time. Shortly before the upper turning points the deviation jumps to about $3 \cdot 10^{-11}$, most probably because Newton's method stops with a residual of the size of its tolerance. Afterwards the deviation decreases geometrically: the multiplier rows of the generalized-$\alpha$ method read $(1-\alpha_f)\,c(x_{n+1}) + \alpha_f\,c(x_n) = 0$, so $c(x_{n+1}) = -\tfrac{\alpha_f}{1-\alpha_f}\,c(x_n) = -\rho_\infty\, c(x_n)$. With $\rho_\infty = 0.8$ the deviation is reduced by the factor $0.8$ per step, which is the straight line in the logarithmic plot. With the spring the length oscillates with amplitude $\sim 3 \cdot 10^{-2}$.
- The force on the mass is $2\lambda\,(p_{\text{mass}} - p_{\text{fix}})$, so a pulling rod has $\lambda < 0$ and the rod force is $-2\lambda\ell$. For a pendulum released horizontally, energy conservation gives $v^2 = 2g\ell$ at the lowest point, so the rod force there is $mg + mv^2/\ell = 3mg = 29,43$. We measure $29,42$; the small difference is most probably caused by the numerical damping of the generalized-$\alpha$ method with $\rho_\infty = 0.8$.
- The same force explains the spring result: at the lowest point the spring is stretched by $3mg/k = 0.0294$, which matches the measured maximal deviation of the length and also the maximla spring force $29,41$.
- The spring pendulum slowly falls behind the rigid one: since the spring is stretched, the pendulum is effectively slightly longer and has a longer period. Near the upper turning points the spring force even becomes slightly negative (compression).


### Exact derivative of `MSS_Function`

Originally the Jacobian of `MSS_Function` was computed simply by taking the central differences, which needs $2 \cdot \dim$ evaluations and is only accurate up to about $10^{-8}$. It is replaced by the exact derivative in `MSS_Function::evaluateDeriv`. The numerical version from earlier is kept as `evaluateDerivNumeric` for testing.

The Jacobian consists of three parts:

- **Springs** With $r = p_2 - p_1$ and $n = r/|r|$ the force on the first point is $F_1 = k(|r| - L)\,n$ and $F_2 = -F_1$. Differentiating gives the $D \times D$ block
$$
K = \frac{\partial F_1}{\partial p_2} = k\Big(n n^T + \frac{|r| - L}{|r|}\,(I - n n^T)\Big),
$$
and $\partial F_1/\partial p_1 = -K$, $\partial F_2/\partial p_1 = K$, $\partial F_2/\partial p_2 = -K$.
- **Distance constraints** With $d = p_1 - p_2$ the forces are $\pm 2\lambda d$ and the equation is $c = |d|^2 - \ell^2$. This gives the blocks $\pm 2\lambda I$ with respect to the positions, $\pm 2d$ with respect to $\lambda$, and $\pm 2d^T$ in the rows of the constraint.
- **Masses** As in `evaluate`, the rows of mass $i$ are divided by $m_i$. Gravity is constant and does not contribute.

Blocks belonging to a `Fix` are omitted.

**Testing** In `tests/testConstraint.cpp` we compare the exact and the numerical Jacobian for an irregular system in 2D (three masses with different masses, two springs, two constraints, one of them to a fix) and in 3D, with non-zero multipliers. The entries agree up to $10^{-5}$, the remaining difference is the error of the numerical differentiation. Comparing to the pendulum from the exercise before, we note that we get the same results.

```bash
./tests "[derivative]"
```

### Experiments with mechanical structures

For the experiments we extended the Python bindings and wrote a small visualization class:

- `DistanceConstraint(length, (c1, c2))` can be added with `mss.add(...)`, and `mss.constraints` returns the constraints with their multipliers `lam`.
- `Mass(m, pos, vel)` creates a mass with an initial velocity.
- `mss.simulate(tend, steps)` now uses `SimulateMSS`. The multipliers and their derivatives are stored in the constraints, so that repeated calls of `simulate` (as in the animation) continue correctly.
- `mechsystem/mss_view.py`: the class `MSSView` draws masses (red), fixes (blue), springs (cyan) and rods (orange) with `pythreejs`, and `animate(...)` simulates and updates the view. With `record` data can be stored during the animation.

All experiments are in the notebook `mechsystem/experiments.ipynb`. The figures are saved directly to `docs/pictures`.

#### Chain

We extended the double pendulum to a chain of $N = 8$ masses with $m = 1$, connected by springs of length $0.5$ and stiffness $k = 20000$. The chain starts horizontally and swings down like a rope.

#### Crane

We built a three-dimensional truss: a tower with square cross-section of height $4$, and a jib of length $4$ with triangular cross-section. Every beam is a spring, its rest length is the initial distance of its end points. To obtain a stiff structure, every face of the truss contains a diagonal. A load of mass $5$ hangs below the tip of the jib. At $t = 0$ gravity starts to act on the unloaded structure, so the crane sags and vibrates. We record the vertical displacement of the tip of the jib and the position of the load.

```{figure} pictures/crane.png
:width: 100%
:align: center

Crane with $k = 10^6$: vertical displacement of the jib tip (left) and $y$-position of the load (right).
```

- With $k = 10^4$ the structure is very (even too) soft: the tip of the jib sagged by more than $2$, which is no longer a vibration but a collapse of the structure.
- With $k = 10^6$ the tip oscillates between $0$ and about $-0.04$, we can observe a deflection with an amplitude of about $0.02$. Since $\omega\,\Delta t \approx 0.04$ is small, the generalized-$\alpha$ method hardly damps this vibration. The load is attached off-centre, so the jib is slightly twisted and the load moves by about $\pm 0.007$ in $y$-direction.
- Note that with $k = 10^5$ and $10^6$ the originally provided Newton's method did not converge at first: the residual stagnated at the level of rounding errors, which are amplified by the stiffness $k$, slightly above the absolute tolerance $10^{-10}$. We therefore added a second stopping criterion to `NewtonSolver` in `src/Newton.hpp`: Newton's method also stops if the update is negligible, $\|\Delta x\| < 10^{-8}(1 + \|x\|)$. Due to the quadratic convergence the error after such a step is of the order of $10^{-16}$. All other tests still pass.

#### Double pendulum with distance constraints

We replaced the two springs of the double pendulum by distance constraints and simulated both versions side by side, the spring version with $k = 1000$. The second mass starts slightly lifted, so that the motion is chaotic.

```{figure} pictures/double_pendulum_lengths.png
:width: 80%
:align: center

Deviation of the link lengths of the double pendulum, springs vs. distance constraints.
```

With springs the link lengths deviate by up to about $10^{-1}$. With distance constraints they stay constant up to rounding errors ($\sim 10^{-16}$). The motion of both versions looks similar, since a stiff spring behaves almost like a rigid rod.

#### Spinning top

Three masses $m = 1$ form an equilateral triangle with radius $r = 0.5$ at distance $h = 1$ from a fix at the origin. All three masses are connected to each other and to the fix by six distance constraints, so the four points form a rigid body which can only rotate around the fix. The axis of the top is tilted by $30^\circ$ from the vertical. Each mass starts with the velocity $v_i = \omega\,(a \times p_i)$ of a rotation around the axis $a$ with $\omega = 30$. We record the azimuth $\varphi$ and the tilt $\vartheta$ of the axis.

```{figure} pictures/spinning_top.png
:width: 100%
:align: center

Spinning top: precession (left) and nutation (right).
```

- Due to gravity the axis precesses around the vertical. From literature we know that for a fast top the precession rate is approximately $\Omega \approx Mgh/(I_3\,\omega)$ with $M = 3m$ and $I_3 = 3mr^2$, which gives $1.31$. We measure $1.56$.
- The tilt oscillates between $30^\circ$ and $52^\circ$ (nutation). Since the top is released with spin only and no precession velocity, it first falls down and only then starts to precess. At the upper turning points of the nutation the precession almost stops, which gives the waves in $\varphi$.
- The deviation from the formula is expected: it only holds for a fast top. Here the moment of inertia about a transverse axis through the fix, $I_1 = 3m(h^2 + r^2/2) = 3.375$, is $4.5$ times larger than $I_3 = 0.75$, and $\omega = 30$ is only at the border of the fast-top regime.


### Energy of the pendulum

We simulated the pendulum $\alpha'' = -\tfrac{g}{\ell}\sin\alpha$ with $g = 9.81$, $\ell = 1$, written as first order system $y = (\alpha, \alpha')$, released at $\alpha_0 = 1$ (about $57^\circ$) with zero velocity. The energy

$$
E = \tfrac12 \ell^2 \alpha'^2 + g\ell\,(1 - \cos\alpha)
$$

is constant for the exact solution. We simulated about $1000$ periods ($T = 2006$) with $200\,000$ steps ($\tau \approx 0.01$) using explicit Euler, implicit Euler, Crank-Nicolson and Störmer-Verlet.

**Störmer-Verlet** For second order systems $q'' = a(q)$, written as $y = (q, v)$, one step reads

$$
v_{n+1/2} = v_n + \tfrac{\tau}{2}\,a(q_n), \qquad
q_{n+1} = q_n + \tau\, v_{n+1/2}, \qquad
v_{n+1} = v_{n+1/2} + \tfrac{\tau}{2}\,a(q_{n+1}) .
$$

The method is explicit, of order 2 and symplectic. It is implemented as `StoermerVerlet` in `src/verlet.hpp`. The test `convergenceSpring stoermerVerlet` measures a median order of $2.00$.

The programs are run with:

```bash
./tests "[stoermerVerlet]"
./pendulum_energy
python3 ../demos/plotPendulumEnergy.py
```

```{figure} pictures/pendulum_energy.png
:width: 100%
:align: center

Left: energy over time. Right: maximal energy error over 5 periods for Crank-Nicolson and Störmer-Verlet.
```

| Method | $E(T)/E(0)$ |
|---|---|
| explicit Euler | $213.9$ |
| implicit Euler | $1.0 \cdot 10^{-17}$ |
| Crank-Nicolson | $0.99996$ |
| Störmer-Verlet | $0.99984$ |

**Discussion**
- Explicit Euler increases the energy. As soon as $E > 2g\ell$ the pendulum no longer swings but rotates, and the energy keeps growing more slowly.
- Implicit Euler damps the energy exponentially, the pendulum comes to rest. From $t \approx 400$ on the energy stays at about $10^{-17}$: the angle is then only about $10^{-9}$, so the residual of the implicit equation at the old solution is already below the absolute Newton tolerance $10^{-10}$, Newton's method makes no step and the solution freezes. This is an effect of the tolerance, not of the method.
- Crank-Nicolson and Störmer-Verlet are indistinguishable in the left plot. The right plot shows that their energy error oscillates within each period, but does not grow over $1000$ periods: about $3.7 \cdot 10^{-5}$ for Crank-Nicolson and $2.2 \cdot 10^{-4}$ for Störmer-Verlet. Crank-Nicolson is more accurate, but implicit, i.e. it needs Newton's method in every step, while Störmer-Verlet is explicit.

### Störmer-Verlet for mass-spring systems and stability

`SimulateMSS_Verlet(mss, tend, steps, callback)` in `mass_spring.hpp` simulates a `MassSpringSystem` without constraints with Störmer-Verlet. Since `MSS_Function` only provides the accelerations $a(q)$, the class `SecondOrderAsFirstOrder` in `src/verlet.hpp` turns it into the first order system $y' = (v, a(q))$.

**Stability limit** Linearized at an equilibrium, the system reads $\ddot q = J q$, where $J$ is the Jacobian of `MSS_Function`. The eigenvalues of $-J$ are the squared eigenfrequencies $\omega_j^2$. For a single oscillation with frequency $\omega$, Störmer-Verlet is stable if and only if $\tau\omega \le 2$, so for the whole system

$$
\tau_{\max} = \frac{2}{\omega_{\max}} .
$$

**Chain** We used a chain of $N = 10$ masses $m = 1$ between two fixes, connected by springs with $k = 100$ and rest length $1$, without gravity. The masses have distance $1.1$, so the springs are pre-stretched and the chain is also stiff in transverse direction. The straight chain is an equilibrium. The highest frequency belongs to a longitudinal oscillation, for which

$$
\omega_{\max} = 2\sqrt{k/m}\,\sin\Big(\frac{N\pi}{2(N+1)}\Big).
$$

`mechsystem/chain_verlet.cpp` computes the largest eigenvalue of $-J$ with the power method, and finds the largest stable time step by bisection: starting from a random perturbation of size $10^{-3}$, a time step is considered unstable if the deviation from the equilibrium exceeds $1$ within $5000$ steps.

```bash
cd build/mechsystem
./chain_verlet
python3 ../../mechsystem/plot_chain_verlet.py
```

| | value |
|---|---|
| $\omega_{\max}$, formula | $19.796429$ |
| $\omega_{\max}$, power method | $19.796429$ |
| $\tau_{\max} = 2/\omega_{\max}$ | $0.10102832$ |
| $\tau_{\max}$, simulation | $0.10102838$ |

```{figure} pictures/chain_verlet.png
:width: 80%
:align: center

Maximal deviation from the equilibrium within 5000 steps, for time steps around $2/\omega_{\max}$. Values of $10^{10}$ mean that the simulation blew up.
```

**Discussion**
- The largest eigenvalue from the power method agrees with the formula to all digits shown, which also confirms the exact Jacobian of `MSS_Function`.
- The largest stable time step found in the simulation agrees with $2/\omega_{\max}$ up to a relative difference of about $6 \cdot 10^{-7}$. It is slightly larger, since exactly at $\tau\omega_{\max} = 2$ the deviation grows only linearly, and slightly above only slowly, so it does not reach the threshold within $5000$ steps.
- Below the limit the deviation stays at about $2 \cdot 10^{-3}$, just above the limit it explodes. The time step of an explicit method is thus limited by the highest frequency of the system, here the fast longitudinal oscillation of neighbouring masses, even if one is only interested in slow motions.

### Pendulum as DAE

We simulated the pendulum with a distance constraint, as in the exercise on distance constraints, with the generalized-$\alpha$ method for $\rho_\infty = 1$ and $\rho_\infty = 0.8$, $\tau = 0.01$ and $t \in [0, 10]$. In every step we recorded the constraint $c(x) = |x|^2 - \ell^2$ and the Lagrange parameter $\lambda$.

```bash
cd build/mechsystem
./pendulum_dae
python3 ../../mechsystem/plot_pendulum_dae.py
```

```{figure} pictures/pendulum_dae.png
:width: 100%
:align: center

Constraint $|c(x)|$, Lagrange parameter $\lambda$ and a zoom of $\lambda$ for $t \in [4.0, 4.3]$.
```

| | $\rho_\infty = 1$ | $\rho_\infty = 0.8$ |
|---|---|---|
| simulation | stopped at $t = 5.54$ (Newton did not converge) | finished |
| $\max \lvert c(x) \rvert$ | $5.0 \cdot 10^{-9}$ (until the stop) | $6.9 \cdot 10^{-11}$ |

**Discussion**
- The multiplier rows of the generalized-$\alpha$ method give $c(x_{n+1}) = -\rho_\infty\, c(x_n)$. For $\rho_\infty = 0.8$ errors in the constraint are reduced by the factor $0.8$ per step. For $\rho_\infty = 1$ they are never reduced, they only change their sign. Thus $|c(x)|$ increases stepwise, since every small remaining error of Newton's method is kept.
- For $\rho_\infty = 1$, $\lambda$ starts to oscillate from step to step at about $t \approx 4$. The oscillation grows exponentially up to about $\pm 8000$, until Newton's method does not converge any more at $t = 5.54$. For $\rho_\infty = 0.8$, $\lambda$ stays smooth.
- Without numerical damping, high-frequency errors in the Lagrange parameter are not damped for such a differential-algebraic equation. This is why $\rho_\infty < 1$ is used for systems with constraints.

## How to reproduce

run the mechsystem examples:

```bash
cd build
cmake ..
make
./mechsystem/test_mechsystem
cd ../mechsystem
python3 test_mass_spring.py
```

compare spring and pendulum:

```bash
cd ../build
./tests "[constraint]"
cd ../build/mechsystem
./pendulum_constraint
python3 ../../mechsystem/plot_pendulum_constraint.py
```

for the exact derivative:

```bash
cd build
./tests "[derivative]"
```

for the mechanical system experiments:

open `mechsystem/experiments.ipynb` in VS Code (Python environment with the packages above is required) and run the cells in order. After rebuilding the module, the kernel has to be restarted.

Energy and constraints:

```bash
cd build
./tests "[stoermerVerlet]"
./pendulum_energy
python3 ../demos/plotPendulumEnergy.py
cd mechsystem
./chain_verlet
python3 ../../mechsystem/plot_chain_verlet.py
./pendulum_dae
python3 ../../mechsystem/plot_pendulum_dae.py
```