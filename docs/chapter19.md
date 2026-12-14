# Chapter 19: Runge-Kutta methods

In this chapter we extend ASC-ODE by Runge-Kutta-methods (RK). For a more detailed derivation and theory see [Lecture notebook](https://jschoeberl.github.io/IntroSC/ODEs/RungeKutta.html).
An $s$-stage RK-method is fully provided by its Butcher tableau $(a,b,c)$:

$$
k_j = f\Big(y_n + \tau \sum_{l=0}^{s-1} a_{jl}\, k_l\Big), \quad j = 0,\dots,s-1, \qquad
y_{n+1} = y_n + \tau \sum_{j=0}^{s-1} b_j\, k_j .
$$

Implicit RK methods were already provided by the branch `RungeKutta` and merged from the upstream ASC-ODE repository.
Explicit RK methods are provided by us.

For all convergence testing we used the mass-spring system with $m=k=1$, $y(0)=(1,0)$ on $[0,T]$ with $T=2\pi$, where the exact solution is given by $y(T)=(1,0)$.
As described in [Lecture notebook](https://jschoeberl.github.io/IntroSC/ODEs/firstmethods.html#measuring-the-order), the measured order is then:

$$
p \approx \log_2 \frac{e(\tau)}{e(\tau/2)}, \qquad e(\tau) = \| y_N - y(T) \|, \quad \tau = T/N .
$$

A convergence test was considered successful if $|p-p_{\text{expected}}|<0.1$.

## Numerical tools

### Implicit RK methods

From `RungeKutta` the following methods were used: 
from `src/implicitRK.hpp`, `ImplicitRungeKutta`, `computeABfromC`, `GaussLegendre` and `GaussRadau`.

No additional implicit RK methods are provided.

Additionally from `src/nonlinfunc.hpp`: `MultipleFunc` and `MatVecFunc`.

### Explicit RK methods

Explicit Runge-Kutta methods are provided by us under `src/explicitRK.hpp`.

A time-stepper for an explicit RK method with arbitrary Butcher tableau is provided in `ExplicitRungeKutta(rhs, a, b, c)`.

As $a$ is strictly lower triangular, we compute the stages $k_j$ one after another without a Newton Solver.

The same constructor signature as `ImplicitRungeKutta` is used. When a non strictly lower triangular $a$ is passed, an exeption is thrown.

With `RK4a`, `RK4b`, `RK4c` we further provide the Butcher tableau of the classic Runge-Kutta method of order 4.

### Gauss-Legendre nodes

To evaluate the Legendre Polynomials $P_s$, we used the function `LegendrePolynomials(n, x, P)` from `src/legendre.hpp`. The function was written in **chapter 18** and works for both `double` and `AutoDiff`.

A function `GaussPointsNewton(s)` is added to compute the Gauss-Legendre nodes on $[0,1]$ as roots of $P_s$ via Newtons method. It returns nodes and the number of Newton iterations per computed node.

### Testing functions

For easier testing, the following functions are provided in `tests/testConvergence.cpp`:

- `solveMassSpringWith(N, makeStepper)`: solves mass-spring problem with a stepper. The stepper can be created by a function, we need this for stepper whose constructor takes more than just `rhs`.

- `gaussNodes(s)` and `radauNodes(s)`: return the nodes $c$ of Gauss-Legendre and Radau IIA solvers with $s$ stages, only for convenience

- `checkOrderRK(name, c, steps, p)`: build `ImplicitRungeKutta` from nodes $c$, together with `computeABfromC`, then checks if the resulting order corresponds to the expected order $p$ for a given number of steps

### Demos and scripts for plotting

All programs can be run from the `build` directory.

The following programs are provided:

| Program | Output | Plot script | Figure |
|---|---|---|---|
| `rk_comparison` | `cmp_ms_*.txt`, `cmp_rc_N*_*.txt` | `plotRKcomparison.py` | `rk_comparison_energy.png`, `rk_comparison_rc.png` |
| `rk_convergence_study` | `rk_convergence.txt` | `plotRKconvergence.py` | `rk_convergence.png` |
| `gauss_points` | table on the console | – | – |

Note that we only list these programs here as a the results of the corresponding exercises will be discussed in the **Exercises** part.

## Exercises

### Comparing Runge-Kutta methods

We compare RK4 (explicit, order 4), Gauss–Legendre $s=2$ (order 4) and Radau IIA $s=3$ (order 5) on two problems. For the test equation $y' = \lambda y$ one step gives $y_{n+1} = R(z)\, y_n$ with $z = \tau\lambda$ and the stability function

$$
R_{\text{RK4}}(z) = 1 + z + \frac{z^2}{2} + \frac{z^3}{6} + \frac{z^4}{24}, \qquad
R_{\text{GL2}}(z) = \frac{1 + z/2 + z^2/12}{1 - z/2 + z^2/12}, \qquad
R_{\text{Radau3}}(z) = \frac{1 + 2z/5 + z^2/20}{1 - 3z/5 + 3z^2/20 - z^3/60} .
$$

The programs are run with:

```bash
./rk_comparison
python3 ../demos/plotRKcomparison.py
```

#### Mass-spring system

The mass-spring system has analytical eigenvalues $\lambda =\pm i$, so we have $z=\pm i\tau$. The total energy of the system $E(t)/E(0)$ with $E = \tfrac12 (y_0^2 + y_1^2)$ should change with the factor $|R(i\tau)|^2$ per step.

We simulate 50 periods of the system with $\tau=0,5$, so $628$ steps:

```{figure} pictures/rk_comparison_energy.png
:width: 80%
:align: center

Energy $E(t)/E(0)$ for 50 periods with $\tau = 0.5$.
```

| Method | $\lvert R(i\tau)\rvert^2$ | $E(T)/E(0)$ |
|---|---|---|
| RK4 | $1 - \frac{\tau^6}{72} + \frac{\tau^8}{576} < 1$ | 0.8760 |
| Gauss–Legendre $s=2$ | $= 1$ | 1.0000 |
| Radau IIA $s=3$ | $< 1$ | 0.9973 |

We make an interesting observation: although RK4 and Gauss–Legendre have the same order $p=4$ (for check of the order see the following exercises), only Gauss–Legendre conserves the energy. For the purely imaginary eigenvalues $\pm i$ of this problem the stability function of Gauss–Legendre satisfies $|R(i\tau)| = 1$, while for RK4 $|R(i\tau)|^2 = 1 - \tau^6/72 + \tau^8/576 < 1$. This predicts $E(T)/E(0) \approx 0,876$ after 628 steps, which matches the measured value $0,8760$. Radau IIA also damps the energy, noticeably less than RK4.

We therefore note that some numerical solver might be more appropriate to simulating different real-life systems, simply because of their construction. If one uses an inappropriate solver for a problem, one has to expect false numerical results.

#### Stiff RC circuit

We want to check, whether an explicit solver with higher order such as RK4 might be able to solve a stiff problem better than one with lower order, as in chapter 17. For comparison we also solve with two implicit methods.
We use the stiff parameters from Chapter 17, $R=100$, $C=10^{-6}$ which gives $\lambda=-1/(RC)=-10^{4}$ and two periods with $N=50, 100, 200$ steps.

```{figure} pictures/rk_comparison_rc.png
:width: 100%
:align: center

Top: solution, zoomed in (time in ms). Bottom: error over the whole interval.
```

| $N$ | $z = \tau\lambda$ | $R_{\text{RK4}}(z)$ | $R_{\text{GL2}}(z)$ | $R_{\text{Radau3}}(z)$ |
|---|---|---|---|---|
| 50 | $-8$ | $110$ | $0.23$ | $0.04$ |
| 100 | $-4$ | $5$  | $0.08$ | $0.03$ |
| 200 | $-2$ | $0.33$ | $0.14$| $0.14$ |

- RK4 is stable only for $z\geq -2,79$ on the negative real axis. We can observe it being unstable for $N=50$ and $N=100$. Even though RK4 has higher order than the explicit Euler ($z\geq -2$), both solvers have bounded stability regions and have great drawbacks when using them for stiff problems. In the plot above we can see the RK4-solver in blue leaving the image completely for $N=50$ and getting closer with smaller step size $\tau$.
For $N=200$ however, RK4 is stable, the step-size is small enough.

- Both implicit methods are A-stable and stable for all $N$. For bigger step size, Gauss-Legendre is slightly worse than Radau IIA, $R_{\text{GL2}}(z) \approx 0,23$ vs. $R_{\text{Radau3}}(z) \approx 0,04$. This can be explained by the L-stability of Radau IIA, which gives $R(-\infty)=0$. Meanwhile Gauss-Legendre is not L-stable, $|R(-\infty)|=1$.

### Calculating the Butcher tableau from nodes

Given the nodes $c$, we can solve the following system of equations to get $a$ and $b$ for the corresponding Butcher tableau:

$$
\sum_{l} b_l\, c_l^{\,i} = \int_0^1 t^i\,dt = \frac{1}{i+1}, \qquad
\sum_{l} a_{jl}\, c_l^{\,i} = \int_0^{c_j} t^i\,dt = \frac{c_j^{\,i+1}}{i+1}, \qquad i = 0, \dots, s-1 .
$$

The resulting quadrature rules are exact for polynomials up to degree $s-1$, if we choose the $c_j$ as Gauss points, the quadrature is even correct for polynomials of up to degree $2s-1$, which gives order $2s$. For Radau, such nodes give order $2s-1$.

The function `computeABfromC` does exactly that. We ran it for Gauss-Legendre and Radau IIA, each with $s=2$ and $s=3$ and checked if the results match the corresponding Butcher tableaus from the literature.

We ran these test via:

```bash
./tests "[butcher]"
```

in `tests/testButcher.cpp`. The tests confirmed all values up to a tolerance of $\epsilon=10^{-12}$. `GaussRadau` returns the nodes $c = \big(\tfrac{4-\sqrt6}{10}, \tfrac{4+\sqrt6}{10}, 1\big)$.

We used the reference tableaus for $s = 2$ from Section 19.2, for $s = 3$ we compeared to values from Hairer–Wanner. For Radau IIA, the last row of $a$ equals $b$: since $c_s = 1$, the last stage already is the new solution $y_{n+1}$.


### Convergence of Gauss-Legendre and Radau IIA

Similiar to the exercise for the implicit Euler, we measured the order of the Gauss-Legendre and Radau IIA methods, each with $s=1,2,3$ stages. The mass-spring system was simulated and the error at $T=2 \pi$ was stored.

All tests were run with:

```bash
./tests "[gaussLegendre]"
./tests "[radau]"
./rk_convergence_study
python3 ../demos/plotRKconvergence.py
```

The results were plotted on a log-log scale giving the plot below:

```{figure} pictures/rk_convergence.png
:width: 100%
:align: center

Error at $T = 2\pi$ for $N = 2^3, \dots, 2^{12}$. Dashed: reference slopes $\tau^{2s}$ and $\tau^{2s-1}$.
```

| Method | expected | measured |
|---|---|---|
| Gauss–Legendre $s=1$ | 2 | 1.99 |
| Gauss–Legendre $s=2$ | 4 | 3.99 |
| Gauss–Legendre $s=3$ | 6 | 5.99 |
| Radau IIA $s=1$ | 1 | 0.99 |
| Radau IIA $s=2$ | 3 | 2.99 |
| Radau IIA $s=3$ | 5 | 4.99 |

We can comfirm all results from the theory. If we filter over all finest step-sizes (shown in the plots), all measured orders are within $0,01$ of the expected orders $2s$ for the Gauss-Legendre methods and $2s-1$ for the Radau IIA methods. 

For $s=1,2,3$, the results do not match the theoretical orders for all time step-sizes $\tau$. The measured order varies slightly for the Radau IIA method with $s=1$. Since Radau IIA is exactly the implicit Euler, this can be explained by the step size being to large, asymptotic behaviour can only be observed from around $N \approx 256$ on.

The most interesting results can be observed for very small step sizes in both methods with $s=3$: the measured error for Gauss-Legendre reaches about $10^{-14}$ at $N=256$ and then stops instead of further decreasing, as thoery predicts.
This is a clear sign that the error is dominated by rounding errors of `double`. The machine accumulates the rounding errors and the calculated order starts to differ from the theoretical value for even smaller step sizes $\tau$.

Radau IIA with $s=3$ shows the same effect at smaller step size $\tau$.

Note that since the convergence order is an asymptotic statement, we used step-counts $N$ in asymptotic range. For Radau IIA ($s=1$) this was $N\geq 256$.

Similarly, for Gauss-Legendre ($s=3$)we only used step counts up to $N\leq 64$, as for smaller $\tau$ rounding errors dominate.

### Computing Gauss points with AutoDiff

In this exercise we computed the Gauss-Legendre nodes ourselves, using the Legendre polynomials and the `AutoDiff` class from chapter 18. The Gauss points on $[-1,1]$ are the roots of the Legendre polynomial $P_s$, so we apply Newton's method

$$
x_{k+1} = x_k - \frac{P_s(x_k)}{P_s'(x_k)}, \qquad x_0 = \cos\Big(\pi\,\frac{j + 3/4}{s + 1/2}\Big), \quad j = 0, \dots, s-1 .
$$

We evaluate $P_s$ with `LegendrePolynomials` for `AutoDiff<1>`. One evaluation then gives us both $P_s(x_k)$ as `value()` and $P_s'(x_k)$ as `deriv()[0]`, so we do not need a separate formula for the derivative. Finally the roots are mapped to $[0,1]$ by $c = \tfrac12(1-x)$, which also sorts them in ascending order like `GaussLegendre`.

This is implemented in `GaussPointsNewton(s)` in `src/legendre.hpp`. We compared the results with `GaussLegendre` via:

```bash
./gauss_points
./tests "[gaussPoints]"
```

The demo prints the following table (excerpt):

| $s$ | node | Newton + AutoDiff | `GaussLegendre` | iterations |
|---|---|---|---|---|
| 2 | $c_0$ | 0.2113248654051871 | 0.2113248654051871 | 4 |
| 3 | $c_1$ | 0.5 | 0.5 | 1 |
| 5 | $c_0$ | 0.04691007703066802 | 0.04691007703066802 | 4 |

In `tests/testGaussPoints.cpp` we check all nodes for $s = 1, \dots, 10$ up to a tolerance of $\epsilon = 10^{-12}$. The results are exact up to a difference of $10^{-12}$. A second test checks the derivative from `AutoDiff` against the hand-computed formula $P_3'(x) = \tfrac12(15x^2 - 3)$.

We observe that Newton's method needs only four iterations per node to reach full `double` precision. This is what we expect from its quadratic convergence and the good starting values. For odd $s$ the middle node needs only one iteration: the starting value is $\cos(\pi/2) = 0$, which already is the root, since odd Legendre polynomials vanish at $0$.

Note that this comparison is not completely independent: `GaussLegendre` uses the same recursion and the same starting values, only the derivative is computed differently by $P_s'(z) = s\,(z P_s - P_{s-1})/(z^2-1)$. The exact agreement therefore mainly confirms that our `AutoDiff` derivative is correct. As additionally checked by hand that the nodes also agree with the closed forms, e.g. $\tfrac12 \pm \tfrac{\sqrt3}{6}$ for $s = 2$ and $\tfrac12 \pm \tfrac{\sqrt{15}}{10}$ for $s = 3$.

### Explicit Runge-Kutta time-stepper

The last exercise was to implement and test an `ExplicitRungeKutta` time-stepper for arbitrary Butcher tableaus and to verify the order of RK4. The class itself is described in the numerical tools part above, so here we only discuss the test.

We ran the convergence test for RK4 via:

```bash
./tests "[explicitRK4]"
```

The test `convergenceSpring explicitRK4` in `tests/testConvergence.cpp` uses $N = 16, \dots, 512$ and measures a median order of $4.00$, which confirms the theoretical order $p = 4$.

The largest step count is $N=512$, compared with $2N=1024$, where the error is already below $10^{-10}$. As in the convergence exercise for Gauss-Legendre and Radau IIA, the measured order would start to be influenced by rounding errors from then on.

Together with the energy comparison in the first exercise, this shows an important point: RK4 has the same order as Gauss-Legendre with $s = 2$, and both pass the convergence test equally well. Nevertheless RK4 loses energy over long times and becomes unstable for stiff problems. The order alone therefore does not tell us whether a method is suitable for a given problem. Thus we have to always take into consideration the specific use case for any numerical method, otherwise we might be leeft with qualitatively bad results.


## How to reproduce

Build and run all tests:

```bash
cd build
cmake ..
make
ctest --output-on-failure
```

Single groups of tests:

```bash
./tests "[explicitRK4]"
./tests "[gaussLegendre]"
./tests "[radau]"
./tests "[butcher]"
./tests "[gaussPoints]"
```

Convergence study and comparison (from the `build` directory):

```bash
./rk_convergence_study
python3 ../demos/plotRKconvergence.py
./rk_comparison
python3 ../demos/plotRKcomparison.py
./gauss_points
```