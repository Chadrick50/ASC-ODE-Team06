# Chapter 21: Mechanical systems

This chapter gives an introduction on how to simulate mecahnical systems of the form $M \ddot x=F(x)$. This can be i.e. mass-spring systems or pendulums. The theoretic groundwork is described in the [lecture notes](https://jschoeberl.github.io/IntroSC/ODEs/mechanical.html), the Newmark and generalized $\alpha$-methods are derived as well as how to adjust to model systems with constraints. 

Similar to chapter 19, we were provided with some substantial code as basis. For this, the branch `Newmark` was merged from the upstream ASC-ODE repository. It provides code for mass-spring systems and the Newmark method.
Code and tests for systems with distance constraints using Lagrange multipliers is provided by us.

## Numerical tools

### From the `Newmark` branch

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

**C++ test.** The program sets up a fix at the origin and two masses at $(1,0)$ and $(2,0)$, connected by two horizontal springs, with gravity pointing in negative $y$-direction:

```bash
./mechsystem/test_mechsystem
```

At the beginning both masses fall freely: at $t = 0.1$ we get $y = -0.04905$ for both masses, which equals $-\tfrac12 g t^2$ with $g = 9.81$. The horizontal springs exert no vertical force at the beginning, only later they are stretched and the $x$-coordinates start to change.

**Python test.** The script `test_mass_spring.py` builds a similiar system in 3D via the Python bindings and simulates it. It needs to be run from the `mechsystem` directory, since it looks for the module in `../build/mechsystem`:

```bash
cd mechsystem
python3 test_mass_spring.py
```

**Notebook.** `mass_spring.ipynb` visualizes the system in 3D. It can be opened in VS Code, using the Python environment in which the packages above are installed. The last cell animates the system in a long loop and can be stopped with the *Interrupt* button.

<!-- TODO: optional screenshot of the notebook, e.g.
```{figure} pictures/mass_spring_notebook.png
:width: 60%
:align: center

3D visualization of the mass-spring system in the notebook.
```
-->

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

`MSS_Function` evaluates the forces of the springs and gravity plus $\sum_k \lambda_k \nabla c_k(x)$ for the position components, and $c_k(x)$ for the multiplier components. The Lagrange multipliers are initialized with $0$. Since the multiplier rows have mass $0$, the generalized-$\alpha$ method solves $(1-\alpha_f)\,c(x_{n+1}) + \alpha_f\, c(x_n) = 0$ in every step, so the constraint stays satisfied if it holds initially. The derivative of `MSS_Function` is still computed numerically and automatically includes the multipliers. Without constraints the state has the same size as before, so the Python bindings and the notebook are unchanged.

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

**Discussion.**
- With the distance constraint the length stays at $1$ up to rounding errors ($\sim 10^{-16}$) most of the time. Shortly before the upper turning points the deviation jumps to about $3 \cdot 10^{-11}$, most probably because Newton's method stops with a residual of the size of its tolerance. Afterwards the deviation decreases geometrically: the multiplier rows of the generalized-$\alpha$ method read $(1-\alpha_f)\,c(x_{n+1}) + \alpha_f\,c(x_n) = 0$, so $c(x_{n+1}) = -\tfrac{\alpha_f}{1-\alpha_f}\,c(x_n) = -\rho_\infty\, c(x_n)$. With $\rho_\infty = 0.8$ the deviation is reduced by the factor $0.8$ per step, which is the straight line in the logarithmic plot. With the spring the length oscillates with amplitude $\sim 3 \cdot 10^{-2}$.
- The force on the mass is $2\lambda\,(p_{\text{mass}} - p_{\text{fix}})$, so a pulling rod has $\lambda < 0$ and the rod force is $-2\lambda\ell$. For a pendulum released horizontally, energy conservation gives $v^2 = 2g\ell$ at the lowest point, so the rod force there is $mg + mv^2/\ell = 3mg = 29.43$. We measure $29.42$; the small difference is caused by the numerical damping of the generalized-$\alpha$ method with $\rho_\infty = 0.8$.
- The same force explains the spring result: at the lowest point the spring is stretched by $3mg/k = 0.0294$, which matches the measured maximal deviation of the length and also the maximla spring force $29,41$.
- The spring pendulum slowly falls behind the rigid one: since the spring is stretched, the pendulum is effectively slightly longer and has a longer period. Near the upper turning points the spring force even becomes slightly negative (compression).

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